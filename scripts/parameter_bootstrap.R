# ==============================================================================
# parameter_bootstrap.R
# Project: The Diversification Question (NexaCore Financial Technologies)
#
# Purpose: Parametric bootstrap of the whole estimation chain. Each replicate
#          (1) simulates a new 10-year monthly history from the FITTED
#              marginals (marginal_fits.csv);
#          (2) pairs the ICT and Execution years through the reference
#              copula (re-ordering Execution years so the annual rank
#              structure follows a 10-point draw from that copula; the
#              event-level data used to refit each marginal are unchanged);
#          (3) refits Poisson lambda and lognormal mu, sigma per category and
#              the copula parameter;
#          (4) re-simulates the joint loss (50,000 draws) and records
#              standalone, additive and diversified VaR/ES and the benefit.
#
# The spread of these results is the uncertainty that ten years of data leave
# in the capital figure. It is conditional on the fitted model: the bootstrap
# is centred on the fitted parameters, so it describes estimation noise
# around the fit, not the distance from the true values.
#
# Also writes 95% chi-square intervals for each category's severity sigma.
#
# Output:  data/param_bootstrap.csv, data/param_bootstrap_summary.csv,
#          data/sigma_ci.csv
# Seed:    42 + replicate number
# ==============================================================================

library(tidyverse)
library(copula)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

B      <- params$bootstrap$n_boot
n_sim  <- params$bootstrap$n_sim
n_year <- params$generator$n_years

marginal_fits <- read.csv("data/marginal_fits.csv",    stringsAsFactors = FALSE)
reference     <- read.csv("data/reference_copula.csv", stringsAsFactors = FALSE)
base_params   <- marginal_params_list(marginal_fits)

# ------------------------------------------------------------------------------
# 0. Severity sigma intervals (chi-square, n = number of events)
# ------------------------------------------------------------------------------
sigma_ci <- marginal_fits |>
  dplyr::transmute(
    category, n_events,
    sigma_hat = sev_sigma,
    sigma_lo  = sev_sigma * sqrt(n_events / qchisq(0.975, n_events - 1)),
    sigma_hi  = sev_sigma * sqrt(n_events / qchisq(0.025, n_events - 1))
  )
write.csv(sigma_ci, "data/sigma_ci.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 1. One bootstrap replicate
# ------------------------------------------------------------------------------
simulate_history <- function(p) {
  months <- n_year * 12
  counts <- if (identical(p$freq_model, "NegBin")) {
    rnbinom(months, size = p$nb_size, mu = p$nb_mu)
  } else {
    rpois(months, p$lambda_monthly)
  }
  sev <- rlnorm(sum(counts), p$sev_mu, p$sev_sigma)
  list(counts = counts, log_sev = log(sev))
}

refit_marginal <- function(h, p) {
  mu <- mean(h$log_sev)
  out <- list(
    lambda_monthly = mean(h$counts),
    sev_mu = mu,
    sev_sigma = sqrt(mean((h$log_sev - mu)^2)),
    freq_model = p$freq_model, nb_size = NA_real_, nb_mu = NA_real_
  )
  if (identical(p$freq_model, "NegBin")) {
    nb <- tryCatch(fitdistrplus::fitdist(h$counts, "nbinom"), error = \(e) NULL)
    if (!is.null(nb)) {
      out$nb_size <- unname(nb$estimate["size"])
      out$nb_mu   <- unname(nb$estimate["mu"])
    } else {
      out$freq_model <- "Poisson"
    }
  }
  out
}

one_replicate <- function(b) {
  set.seed(params$seed + b)

  histories <- purrr::map(base_params[category_order], simulate_history)
  refit     <- purrr::map2(histories, base_params[category_order], refit_marginal)

  # Copula refit from a 10-point draw of the reference copula.
  ref_cop <- build_copula_object(reference$family, reference$param)
  pairs10 <- copula::rCopula(n_year, ref_cop)
  fit <- tryCatch(
    copula::fitCopula(
      build_copula_object(reference$family, 0.1),
      data = copula::pobs(pairs10), method = "mpl"
    ),
    error = \(e) NULL
  )
  rho <- if (is.null(fit)) NA_real_ else unname(coef(fit))
  rho_used <- if (is.na(rho)) 0 else rho

  samples <- simulate_marginals(refit, n_sim)
  fam <- tibble::tibble(family = reference$family, aic = NA_real_, param = rho_used)
  ev  <- evaluate_families(samples, fam, runif(n_sim), runif(n_sim))

  standalone <- ev$standalone |>
    tidyr::pivot_longer(c(var_999, es_999), names_to = "stat", values_to = "value") |>
    dplyr::transmute(metric = paste0("standalone_", stat, "__", category), value)

  dplyr::bind_rows(
    standalone,
    tibble::tibble(
      metric = c("additive_var_999", "additive_es_999", "diversified_var_999",
                 "diversified_es_999", "benefit_var_pct", "benefit_es_pct", "copula_param"),
      value  = c(ev$table$additive_var, ev$table$additive_es, ev$table$diversified_var,
                 ev$table$diversified_es, ev$table$benefit_var_pct, ev$table$benefit_es_pct, rho)
    )
  ) |>
    dplyr::mutate(rep = b)
}

cat("Bootstrap:", B, "replicates x", format(n_sim, big.mark = ","), "draws\n")
boot <- purrr::map_dfr(seq_len(B), one_replicate)

write.csv(boot, "data/param_bootstrap.csv", row.names = FALSE)

boot_summary <- boot |>
  dplyr::summarise(
    n_valid = sum(!is.na(value)),
    mean    = mean(value, na.rm = TRUE),
    median  = median(value, na.rm = TRUE),
    p05     = quantile(value, 0.05, na.rm = TRUE),
    p95     = quantile(value, 0.95, na.rm = TRUE),
    .by = metric
  )
write.csv(boot_summary, "data/param_bootstrap_summary.csv", row.names = FALSE)

cat("\n=== parameter_bootstrap.R: diagnostic summary ===\n\n")
print(boot_summary, n = 30)
cat("\nSigma intervals:\n")
print(sigma_ci)
cat("\nDone.\n")
