# ==============================================================================
# tail_sensitivity.R
# Project: The Diversification Question (NexaCore Financial Technologies)
#
# Purpose: One heavier-tail scenario, keeping full extreme value methodology
#          out of scope. Severity sigma for Clients & Business Practices and
#          Internal Fraud is raised to the upper end of its 95% interval
#          (data/sigma_ci.csv, from parameter_bootstrap.R) and the joint
#          simulation is rerun with the reference copula. Both runs use the
#          same seed, so they share random numbers and the change reflects the
#          parameter change only.
#
# Output:  data/tail_sensitivity.csv
# Seed:    42
# ==============================================================================

library(tidyverse)
library(copula)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

n_sim <- params$tail_sensitivity$n_sim

marginal_fits <- read.csv("data/marginal_fits.csv",    stringsAsFactors = FALSE)
reference     <- read.csv("data/reference_copula.csv", stringsAsFactors = FALSE)
sigma_ci      <- read.csv("data/sigma_ci.csv",         stringsAsFactors = FALSE)

heavy_categories <- params$tail_sensitivity$heavy_categories

run_scenario <- function(fits, label) {
  set.seed(params$seed)
  s  <- simulate_marginals(marginal_params_list(fits), n_sim)
  fam <- tibble::tibble(family = reference$family, aic = NA_real_, param = reference$param)
  ev <- evaluate_families(s, fam, runif(n_sim), runif(n_sim))
  dplyr::mutate(ev$table, scenario = label, .before = 1) |>
    dplyr::select(-family, -aic)
}

heavy_fits <- marginal_fits |>
  dplyr::left_join(dplyr::select(sigma_ci, category, sigma_hi), by = "category") |>
  dplyr::mutate(sev_sigma = dplyr::if_else(category %in% heavy_categories, sigma_hi, sev_sigma)) |>
  dplyr::select(-sigma_hi)

tail_sensitivity <- dplyr::bind_rows(
  run_scenario(marginal_fits, "Fitted severity sigma"),
  run_scenario(heavy_fits,    "Upper 95% sigma: Clients & Business Practices, Internal Fraud")
)
write.csv(tail_sensitivity, "data/tail_sensitivity.csv", row.names = FALSE)

cat("=== tail_sensitivity.R: diagnostic summary ===\n\n")
print(dplyr::select(tail_sensitivity, scenario, diversified_var, additive_var, benefit_var_pct, benefit_es_pct))
cat("\nDone.\n")
