# ==============================================================================
# fit_copulas.R
# Project: The Diversification Question — Copula-Based Aggregation of
#          Operational Risk Losses (NexaCore Financial Technologies)
#
# Purpose: (1) Fits marginal frequency (Poisson) and severity (lognormal)
#              distributions per category from event-level data.
#          (2) Fits five candidate copula families to the ONE pair with
#              genuine dependence — ICT & Business Disruption <-> Execution,
#              Delivery & Process Mgmt — and selects the best fit by AIC.
#
# DECISION (INSTRUCTIONS.md Sec 12, 2026-06-23): the copula stage is
# restricted to this bivariate pair rather than a 5-dimensional joint fit
# across all categories. The other three categories (Internal Fraud,
# External Fraud, Clients & Business Practices) are independent by
# construction in generate_losses.R. A single-parameter 5-D exchangeable
# copula would average the real ICT-Execution dependence against three
# pairs with no true dependence, diluting the effect this project exists to
# demonstrate, and at n=10 annual observations risks fitting sampling noise
# from the unrelated pairs as if it were structure. The three independent
# categories are simulated directly from their own marginal fits in
# joint_simulation.R and added into the joint annual total.
#
# CHANGES 2026-12-11 (critical-review fix list): independence added as a
# zero-parameter candidate with likelihood-ratio tests; t grid points charged
# k = 2; dispersion index and negative-binomial check on the count marginals;
# BiCopSelect run with indeptest = TRUE; t(df) reference case written to
# data/reference_copula.csv because AIC itself selects independence.
#
# Output:  data/marginal_fits.csv   (frequency-severity params, dispersion, freq_model)
#          data/dependence_test.csv (Kendall / Spearman independence tests)
#          data/reference_copula.csv, data/copula_overlay.csv
#          data/pseudo_obs.csv      (rank-transformed pair data, for plotting)
#          data/copula_aic.csv      (AIC comparison, `copula` package fits)
#          data/vine_check.csv      (VineCopula::BiCopSelect cross-check)
#          models/best_copula_fit.rds (fitted copula object, for joint_simulation.R)
#
# Seed:    42 (project standard)
# ==============================================================================

library(tidyverse)
library(copula)
library(fitdistrplus)
library(VineCopula)

source("R/params.R")
params <- load_params()

set.seed(params$seed)

# ------------------------------------------------------------------------------
# 0. Load pre-computed loss data
# ------------------------------------------------------------------------------
loss_events             <- read.csv("data/loss_events.csv",             stringsAsFactors = FALSE)
monthly_category_losses <- read.csv("data/monthly_category_losses.csv", stringsAsFactors = FALSE)
annual_category_losses  <- read.csv("data/annual_category_losses.csv",  stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 1. Marginal frequency-severity fitting (fitdistrplus)
# ------------------------------------------------------------------------------
# Frequency: Poisson MLE on monthly event counts, per category.
# Severity:  Lognormal MLE on individual event severities, per category.
#
# Note on the Execution/Process category specifically: its pooled monthly
# event-count series includes the contagion-month bursts, so the fitted
# Poisson lambda here reflects the REALIZED (contagion-inflated) marginal
# process, not the "baseline-only" lambda used to generate it. This is the
# correct marginal to fit -- it is what a risk team observing only the
# historical loss series would estimate -- and is noted here so the
# distinction is explicit rather than silently absorbed.

category_names <- unique(annual_category_losses$category)

fit_marginal <- function(cat_name) {

  freq_data <- monthly_category_losses |> dplyr::filter(category == cat_name) |> dplyr::pull(event_count)
  sev_data  <- loss_events             |> dplyr::filter(category == cat_name) |> dplyr::pull(severity)

  freq_fit <- fitdistrplus::fitdist(freq_data, "pois")
  sev_fit  <- fitdistrplus::fitdist(sev_data,  "lnorm")

  # Task 10: dispersion check. A Poisson count has var/mean = 1. Above the threshold in params.yaml (1.2) a
  # negative binomial is also fitted and replaces the Poisson only when its
  # AIC is lower. The Poisson lambda is kept either way for reference.
  dispersion_index <- var(freq_data) / mean(freq_data)
  aic_pois <- freq_fit$aic
  aic_nb <- nb_size <- nb_mu <- NA_real_
  freq_model <- "Poisson"
  if (dispersion_index > params$fitting$dispersion_threshold) {
    nb_fit   <- fitdistrplus::fitdist(freq_data, "nbinom")
    aic_nb   <- nb_fit$aic
    nb_size  <- unname(nb_fit$estimate["size"])
    nb_mu    <- unname(nb_fit$estimate["mu"])
    if (aic_nb < aic_pois) freq_model <- "NegBin"
  }

  tibble::tibble(
    category         = cat_name,
    n_events         = length(sev_data),
    freq_lambda      = unname(freq_fit$estimate["lambda"]),
    freq_lambda_se   = unname(freq_fit$sd["lambda"]),
    sev_mu           = unname(sev_fit$estimate["meanlog"]),
    sev_mu_se        = unname(sev_fit$sd["meanlog"]),
    sev_sigma        = unname(sev_fit$estimate["sdlog"]),
    sev_sigma_se     = unname(sev_fit$sd["sdlog"]),
    dispersion_index = dispersion_index,
    freq_model       = freq_model,
    aic_pois         = aic_pois,
    aic_nb           = aic_nb,
    nb_size          = nb_size,
    nb_mu            = nb_mu
  )
}

marginal_fits <- purrr::map_dfr(category_names, fit_marginal)

write.csv(marginal_fits, "data/marginal_fits.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Dependent pair: pivot to wide annual totals, compute pseudo-observations
# ------------------------------------------------------------------------------
dependent_pair <- c("ICT & Business Disruption", "Execution, Delivery & Process Mgmt")

pair_wide <- annual_category_losses |>
  dplyr::filter(category %in% dependent_pair) |>
  dplyr::select(year, category, total_loss) |>
  tidyr::pivot_wider(names_from = category, values_from = total_loss) |>
  dplyr::arrange(year) |>
  dplyr::rename(
    ict  = `ICT & Business Disruption`,
    exec = `Execution, Delivery & Process Mgmt`
  )

# Empirical dependence measures, descriptive (for document narrative —
# these are reported alongside, not in place of, the copula parameter)
kendall_tau  <- cor(pair_wide$ict, pair_wide$exec, method = "kendall")
spearman_rho <- cor(pair_wide$ict, pair_wide$exec, method = "spearman")

# Task 2: formal independence tests on the annual pair (exact p-values, no ties).
kendall_test  <- cor.test(pair_wide$ict, pair_wide$exec, method = "kendall")
spearman_test <- cor.test(pair_wide$ict, pair_wide$exec, method = "spearman")

dependence_test <- tibble::tibble(
  statistic = c("kendall_tau", "spearman_rho"),
  estimate  = c(unname(kendall_test$estimate), unname(spearman_test$estimate)),
  p_value   = c(kendall_test$p.value, spearman_test$p.value),
  n         = nrow(pair_wide)
)
write.csv(dependence_test, "data/dependence_test.csv", row.names = FALSE)

# Pseudo-observations: rank-based, scaled to (0,1) -- the standard input
# for maximum pseudo-likelihood copula fitting (Genest et al.)
pseudo_obs <- copula::pobs(as.matrix(pair_wide[, c("ict", "exec")]))
colnames(pseudo_obs) <- c("ict", "exec")

pseudo_obs_df <- tibble::tibble(
  year     = pair_wide$year,
  ict_raw  = pair_wide$ict,
  exec_raw = pair_wide$exec,
  ict_u    = pseudo_obs[, "ict"],
  exec_u   = pseudo_obs[, "exec"]
)
write.csv(pseudo_obs_df, "data/pseudo_obs.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Fit candidate copula families via maximum pseudo-likelihood
# ------------------------------------------------------------------------------
# t-copula degrees of freedom: estimating df by MLE jointly with rho at
# n=10 is unstable, so df is chosen from a small fixed grid. Task 11: the
# grid search is itself a fitted quantity, so EVERY t grid point is charged
# k = 2 in its AIC (rho plus the searched df), not only the winner. Charging
# only the winner would let a worse-fitting t grid point outrank it.
#
# Task 2: independence enters as a zero-parameter candidate (loglik = 0,
# AIC = 0). Each candidate is also tested against independence with a
# likelihood-ratio statistic 2 * loglik, referred to chi-square(1) (one free
# dependence parameter; the df search is not credited in the test).

fit_one_copula <- function(cop, label, k_params) {
  result <- tryCatch({
    fit <- copula::fitCopula(cop, data = pseudo_obs, method = "mpl")
    ll  <- fit@loglik
    list(
      family   = label,
      params   = paste(round(coef(fit), 4), collapse = ", "),
      loglik   = ll,
      k_params = k_params,
      aic      = -2 * ll + 2 * k_params,
      converged = TRUE
    )
  }, error = function(e) {
    list(family = label, params = NA_character_, loglik = NA_real_, k_params = k_params,
         aic = NA_real_, converged = FALSE)
  })
  tibble::as_tibble(result)
}

fit_t_copula_grid <- function(df_grid = params$fitting$t_df_grid) {
  purrr::map_dfr(df_grid, function(df_val) {
    cop <- copula::tCopula(dim = 2, df = df_val, df.fixed = TRUE)
    fit_one_copula(cop, paste0("t (df=", df_val, ")"), k_params = 2)
  })
}

independence_row <- tibble::tibble(
  family = "Independence", params = NA_character_, loglik = 0,
  k_params = 0, aic = 0, converged = TRUE
)

candidates <- dplyr::bind_rows(
  independence_row,
  fit_one_copula(copula::normalCopula(dim = 2),  "Gaussian", k_params = 1),
  fit_t_copula_grid(),
  fit_one_copula(copula::claytonCopula(dim = 2), "Clayton",  k_params = 1),
  fit_one_copula(copula::gumbelCopula(dim = 2),  "Gumbel",   k_params = 1),
  fit_one_copula(copula::frankCopula(dim = 2),   "Frank",    k_params = 1)
)

copula_aic <- candidates |>
  dplyr::filter(converged) |>
  dplyr::mutate(
    lr_stat    = dplyr::if_else(family == "Independence", NA_real_, 2 * loglik),
    lr_p_value = dplyr::if_else(family == "Independence", NA_real_,
                                pchisq(pmax(lr_stat, 0), df = 1, lower.tail = FALSE))
  ) |>
  dplyr::arrange(aic) |>
  dplyr::mutate(rank = dplyr::row_number()) |>
  dplyr::select(rank, family, params, loglik, k_params, aic, lr_stat, lr_p_value)

aic_best_family <- copula_aic$family[1]

# Reference case for the capital figures (decision 2026-12-11): the best-ranked
# t copula. AIC itself prefers independence; the t copula is kept as a cautious
# reference because it carries tail dependence, and it keeps the headline
# comparable with earlier versions of this analysis.
reference_prefix <- paste0(params$fitting$reference_family, " \\(")

reference_family <- copula_aic |>
  dplyr::filter(stringr::str_starts(family, reference_prefix)) |>
  dplyr::slice(1) |>
  dplyr::pull(family)

write.csv(copula_aic, "data/copula_aic.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. VineCopula cross-check (independent family-selection diagnostic)
# ------------------------------------------------------------------------------
# BiCopSelect() runs its own AIC-based search across a broader family set
# (including rotated Clayton/Gumbel) as a confirmatory check against the
# `copula` package result above -- a diagnostic, not the primary selection.

# indeptest = TRUE lets BiCopSelect return the independence copula when an
# independence test does not reject (Task 2).
vine_indep_test <- VineCopula::BiCopIndTest(pseudo_obs[, "ict"], pseudo_obs[, "exec"])

vine_check <- VineCopula::BiCopSelect(
  pseudo_obs[, "ict"], pseudo_obs[, "exec"],
  familyset = NA, selectioncrit = "AIC", indeptest = TRUE, level = 0.05
)

# Second call without the independence test: the unconstrained search that
# produced the Tawn finding in earlier versions of this analysis.
vine_check_free <- VineCopula::BiCopSelect(
  pseudo_obs[, "ict"], pseudo_obs[, "exec"],
  familyset = NA, selectioncrit = "AIC", indeptest = FALSE
)

summarise_vine <- function(fit, search_label) {
  tibble::tibble(
    search           = search_label,
    n_families       = length(VineCopula:::allfams),
    vine_family_name = trimws(fit$familyname),
    vine_family_code = fit$family,
    vine_par         = fit$par,
    vine_par2        = fit$par2,
    vine_aic         = fit$AIC,
    indep_test_p     = vine_indep_test$p.value
  )
}

vine_check_summary <- dplyr::bind_rows(
  summarise_vine(vine_check,      "with independence test"),
  summarise_vine(vine_check_free, "unconstrained")
)

write.csv(vine_check_summary, "data/vine_check.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Save best-fit copula object for joint_simulation.R
# ------------------------------------------------------------------------------
dir.create("models", showWarnings = FALSE)

reference_row <- copula_aic |> dplyr::filter(family == reference_family)

reference_cop <- copula::tCopula(
  dim = 2, df = as.numeric(stringr::str_extract(reference_family, "\\d+")), df.fixed = TRUE
)
reference_fit <- copula::fitCopula(reference_cop, data = pseudo_obs, method = "mpl")
saveRDS(reference_fit, "models/best_copula_fit.rds")

write.csv(
  tibble::tibble(
    family           = reference_family,
    param            = as.numeric(reference_row$params),
    df               = as.numeric(stringr::str_extract(reference_family, "\\d+")),
    aic_best_family  = aic_best_family
  ),
  "data/reference_copula.csv", row.names = FALSE
)

# Simulated points from the reference copula, for the pseudo-observation figure.
overlay_cop <- copula::tCopula(
  param = as.numeric(reference_row$params), dim = 2,
  df = as.numeric(stringr::str_extract(reference_family, "\\d+")), df.fixed = TRUE
)
overlay_u <- copula::rCopula(1500, overlay_cop)
write.csv(
  tibble::tibble(ict_u = overlay_u[, 1], exec_u = overlay_u[, 2]),
  "data/copula_overlay.csv", row.names = FALSE
)

# ------------------------------------------------------------------------------
# 6. Console diagnostics
# ------------------------------------------------------------------------------
cat("=== fit_copulas.R: diagnostic summary ===\n\n")

cat("Marginal fits (frequency-severity, all 5 categories):\n")
print(marginal_fits)

cat("\nDependent pair -- annual totals (n =", nrow(pair_wide), "years):\n")
print(pair_wide)

cat("\nEmpirical Kendall's tau:  ", round(kendall_tau, 4), "\n", sep = "")
cat("Empirical Spearman's rho: ", round(spearman_rho, 4), "\n", sep = "")
cat("Kendall independence test p-value: ", round(kendall_test$p.value, 4), "\n\n", sep = "")

cat("Copula AIC comparison (`copula` package, ranked):\n")
print(copula_aic)

cat("\nAIC-best family:", aic_best_family, "| reference case:", reference_family, "\n\n")

cat("VineCopula cross-check (BiCopSelect):\n")
print(vine_check_summary)

cat("\nConverged candidates:", nrow(copula_aic), "of", nrow(candidates), "fitted (incl. independence)\n")

cat("\nDone.\n")
