# ==============================================================================
# sim_helpers.R
# Shared simulation helpers for the pipeline scripts and index.qmd.
# Sourced by joint_simulation.R, parameter_bootstrap.R, dependence_stress.R,
# common_shock_model.R, tail_sensitivity.R. No random state is set here.
# ==============================================================================

if (!exists("load_params")) source("R/params.R")
if (!exists("params")) params <- load_params()

var_level      <- params$var_level
category_order <- names(params$generator$categories)

standalone_var <- function(x, p = var_level) unname(quantile(x, p, type = 7))

standalone_es <- function(x, p = var_level) {
  v <- standalone_var(x, p)
  mean(x[x >= v])
}

# Named list of marginal parameters, one element per category, from the rows
# of marginal_fits.csv (or from a bootstrap refit with the same columns).
marginal_params_list <- function(marginal_fits) {
  marginal_fits |>
    dplyr::mutate(
      freq_model = if ("freq_model" %in% names(marginal_fits)) freq_model else "Poisson"
    ) |>
    purrr::pmap(function(category, freq_lambda, sev_mu, sev_sigma, freq_model, ...,
                         nb_size = NA_real_, nb_mu = NA_real_) {
      list(lambda_monthly = freq_lambda, sev_mu = sev_mu, sev_sigma = sev_sigma,
           freq_model = freq_model, nb_size = nb_size, nb_mu = nb_mu)
    }) |>
    rlang::set_names(marginal_fits$category)
}

# Annual compound loss draws. Months are treated as independent, so the annual
# count is Poisson(12 * lambda) or, for the negative binomial, NB(12 * size,
# mu = 12 * mu). Chunked so memory stays flat at n_sim = 1e6.
simulate_annual_losses <- function(n_sim, p, chunk_size = params$joint_simulation$chunk_size) {
  one_chunk <- function(m) {
    n_events <- if (identical(p$freq_model, "NegBin")) {
      rnbinom(m, size = 12 * p$nb_size, mu = 12 * p$nb_mu)
    } else {
      rpois(m, 12 * p$lambda_monthly)
    }
    losses <- numeric(m)
    if (sum(n_events) == 0) return(losses)
    sev     <- rlnorm(sum(n_events), meanlog = p$sev_mu, sdlog = p$sev_sigma)
    grouped <- rowsum(sev, group = rep(seq_len(m), times = n_events))
    losses[as.integer(rownames(grouped))] <- grouped[, 1]
    losses
  }
  starts <- seq(1, n_sim, by = chunk_size)
  purrr::map(starts, \(s) one_chunk(min(chunk_size, n_sim - s + 1))) |>
    unlist(use.names = FALSE)
}

# Sum of lognormal severities within groups of sizes n (vectorized cumsum).
grouped_sums <- function(n, meanlog, sdlog, mult = 1) {
  if (sum(n) == 0) return(numeric(length(n)))
  x  <- rlnorm(sum(n), meanlog, sdlog)
  if (length(mult) > 1) x <- x * rep(mult, times = n)
  cs <- c(0, cumsum(x))
  e  <- cumsum(n)
  cs[e + 1] - cs[e - n + 1]
}

simulate_marginals <- function(params_list, n_sim) {
  purrr::map(params_list[category_order], \(p) simulate_annual_losses(n_sim, p))
}

build_copula_object <- function(family_label, param_value) {
  token <- stringr::str_extract(family_label, "^[A-Za-z]+")
  switch(
    token,
    "Gaussian" = copula::normalCopula(param = param_value, dim = 2),
    "t"        = copula::tCopula(param = param_value, dim = 2,
                                 df = as.numeric(stringr::str_extract(family_label, "\\d+")),
                                 df.fixed = TRUE),
    "Clayton"  = copula::claytonCopula(param = param_value, dim = 2),
    "Gumbel"   = copula::gumbelCopula(param = param_value, dim = 2),
    "Frank"    = copula::frankCopula(param = param_value, dim = 2),
    stop("Unknown copula family: ", family_label)
  )
}

# Conditional inverse of the Gumbel copula, v = C^{-1}(w | u), by vectorized
# bisection (copula::cCopula is far too slow for this family at 1e6 draws).
gumbel_cond_inverse <- function(u, w, theta) {
  a  <- -log(u)
  lo <- rep(1e-12, length(u))
  hi <- rep(1 - 1e-12, length(u))
  for (i in 1:45) {
    v  <- (lo + hi) / 2
    S  <- a^theta + (-log(v))^theta
    h  <- exp(-S^(1 / theta)) * a^(theta - 1) / u * S^(1 / theta - 1)
    up <- h < w
    lo <- ifelse(up, v, lo)
    hi <- ifelse(up, hi, v)
  }
  (lo + hi) / 2
}

# Second uniform of a pair, given a first uniform u1 and an independent
# uniform w. Using the same (u1, w) for every family gives common random
# numbers, so differences between families are not Monte Carlo noise.
pair_second_uniform <- function(u1, w, family_label, param_value) {
  token <- stringr::str_extract(family_label, "^[A-Za-z]+")
  if (token == "Independence") return(w)
  if (token == "Gumbel") return(gumbel_cond_inverse(u1, w, param_value))
  if (token == "Frank") {
    th <- param_value
    return(-log(1 + w * expm1(-th) / (w + (1 - w) * exp(-th * u1))) / th)
  }
  cop <- build_copula_object(family_label, param_value)
  copula::cCopula(cbind(u1, w), copula = cop, inverse = TRUE)[, 2]
}

# Map uniforms to the quantiles of a pre-sorted sample, by rank.
quantile_map_sorted <- function(u, sorted) {
  sorted[pmin(pmax(ceiling(u * length(sorted)), 1), length(sorted))]
}

standalone_table <- function(samples) {
  tibble::tibble(
    category = names(samples),
    var_999  = purrr::map_dbl(samples, standalone_var),
    es_999   = purrr::map_dbl(samples, standalone_es)
  )
}

# Joint VaR/ES for each family in `families` (columns: family, aic, param).
# `samples` is the named list returned by simulate_marginals(). With keep =
# <family label>, the draws for that family are returned as well.
evaluate_families <- function(samples, families, u1, w, keep = NULL) {
  sa <- standalone_table(samples)
  additive_var <- sum(sa$var_999)
  additive_es  <- sum(sa$es_999)

  ict_sorted  <- sort(samples[["ICT & Business Disruption"]])
  exec_sorted <- sort(samples[["Execution, Delivery & Process Mgmt"]])
  others <- samples[["Internal Fraud"]] + samples[["External Fraud"]] +
    samples[["Clients & Business Practices"]]

  kept <- NULL
  rows <- purrr::map_dfr(seq_len(nrow(families)), function(i) {
    fam <- families[i, ]
    u2  <- pair_second_uniform(u1, w, fam$family, fam$param)
    ict  <- quantile_map_sorted(u1, ict_sorted)
    exec <- quantile_map_sorted(u2, exec_sorted)
    total <- ict + exec + others
    if (!is.null(keep) && fam$family == keep) {
      kept <<- list(ict = ict, exec = exec, total = total)
    }
    v <- standalone_var(total)
    e <- standalone_es(total)
    tibble::tibble(
      family = fam$family, aic = fam$aic,
      diversified_var = v, diversified_es = e,
      additive_var = additive_var, additive_es = additive_es,
      benefit_var = additive_var - v, benefit_es = additive_es - e,
      benefit_var_pct = (additive_var - v) / additive_var,
      benefit_es_pct  = (additive_es  - e) / additive_es
    )
  })
  list(table = rows, standalone = sa, kept = kept)
}

# The families run through the joint simulation: independence plus the best
# parameterization of each copula family (all t grid points collapse to the
# best-ranked one).
representative_families <- function(copula_aic) {
  copula_aic |>
    dplyr::mutate(family_group = stringr::str_extract(family, "^[A-Za-z]+")) |>
    dplyr::slice_min(aic, n = 1, by = family_group) |>
    dplyr::arrange(aic) |>
    dplyr::transmute(family, aic, param = as.numeric(params))
}
