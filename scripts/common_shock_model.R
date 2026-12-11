# ==============================================================================
# common_shock_model.R
# Project: The Diversification Question (NexaCore Financial Technologies)
#
# Purpose: A dependence model that matches the mechanism instead of the annual
#          totals. The contagion in generate_losses.R acts monthly: a month
#          with an ICT event raises Execution's event count and severity. This
#          script estimates that structure from the 120 months of history,
#          then simulates annual losses from it:
#            - ICT: compound Poisson at the fitted rate (as in the base case).
#            - Execution: Poisson(lambda_0) events in months with no ICT
#              event, Poisson(lambda_1) in months with one, lognormal
#              severity with a log-scale shift ("uplift") in trigger months.
#          Other categories are independent, as in the base case.
#
#          Caution: this model is built from the known form of the
#          mechanism. Its closeness to the truth shows what is gained by
#          modeling at the right level; it is not evidence that an analyst
#          would have known the form.
#
#          A copula on monthly totals (the optional part of the task) is not
#          fitted: with 120 months and many zero or tied totals it would add
#          modeling choices (ties, two-part models) without adding information.
#
# Adds a "Common-shock (structural)" row to data/var_comparison.csv. Its
# additive VaR/ES are the base case's, so benefit % are comparable across rows.
#
# Output:  data/common_shock_params.csv, data/var_comparison.csv (row added)
# Seed:    42
# ==============================================================================

library(tidyverse)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

set.seed(params$seed)

n_sim <- params$common_shock$n_sim

loss_events   <- read.csv("data/loss_events.csv",   stringsAsFactors = FALSE)
monthly       <- read.csv("data/monthly_category_losses.csv", stringsAsFactors = FALSE)
marginal_fits <- read.csv("data/marginal_fits.csv", stringsAsFactors = FALSE)
var_comparison <- read.csv("data/var_comparison.csv", stringsAsFactors = FALSE)

ict_name  <- "ICT & Business Disruption"
exec_name <- "Execution, Delivery & Process Mgmt"

# ------------------------------------------------------------------------------
# 1. Estimate the structure from the 120 months
# ------------------------------------------------------------------------------
ict_months <- monthly |>
  dplyr::filter(category == ict_name) |>
  dplyr::transmute(month_index, trigger = event_count > 0)

exec_months <- monthly |>
  dplyr::filter(category == exec_name) |>
  dplyr::inner_join(ict_months, by = "month_index")

lambda_0 <- mean(exec_months$event_count[!exec_months$trigger])
lambda_1 <- mean(exec_months$event_count[exec_months$trigger])

exec_sev <- loss_events |>
  dplyr::filter(category == exec_name) |>
  dplyr::inner_join(ict_months, by = "month_index") |>
  dplyr::mutate(log_sev = log(severity))

mu_0   <- mean(exec_sev$log_sev[!exec_sev$trigger])
mu_1   <- mean(exec_sev$log_sev[exec_sev$trigger])
sigma  <- sqrt(mean((exec_sev$log_sev - ifelse(exec_sev$trigger, mu_1, mu_0))^2))

structure_params <- tibble::tibble(
  p_trigger = mean(ict_months$trigger),
  months_total = nrow(ict_months),
  months_trigger = sum(ict_months$trigger),
  lambda_exec_no_trigger = lambda_0,
  lambda_exec_trigger = lambda_1,
  severity_uplift = exp(mu_1 - mu_0),
  sev_mu_no_trigger = mu_0,
  sev_sigma = sigma
)
write.csv(structure_params, "data/common_shock_params.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Simulate annual losses from the structure
# ------------------------------------------------------------------------------
ict_p <- marginal_params_list(marginal_fits)[[ict_name]]

simulate_pair_chunk <- function(years) {
  months  <- years * 12
  year_id <- rep(seq_len(years), each = 12)

  ict_n   <- rpois(months, ict_p$lambda_monthly)
  trigger <- ict_n > 0
  exec_n  <- rpois(months, ifelse(trigger, lambda_1, lambda_0))

  ict_month  <- grouped_sums(ict_n, ict_p$sev_mu, ict_p$sev_sigma)
  exec_month <- grouped_sums(exec_n, mu_0, sigma, mult = ifelse(trigger, exp(mu_1 - mu_0), 1))

  list(
    ict  = as.vector(rowsum(ict_month,  year_id)),
    exec = as.vector(rowsum(exec_month, year_id))
  )
}

chunk_years <- min(params$joint_simulation$chunk_size, n_sim)
pair <- purrr::map(seq_len(n_sim / chunk_years), \(i) simulate_pair_chunk(chunk_years))
ict_loss  <- unlist(purrr::map(pair, "ict"))
exec_loss <- unlist(purrr::map(pair, "exec"))

marg_params <- marginal_params_list(marginal_fits)
others <- purrr::map(marg_params[c("Internal Fraud", "External Fraud", "Clients & Business Practices")],
                     \(p) simulate_annual_losses(n_sim, p))

total <- ict_loss + exec_loss + Reduce(`+`, others)

base_row <- var_comparison |> dplyr::filter(family != "Common-shock (structural)") |> dplyr::slice(1)
v <- standalone_var(total)
e <- standalone_es(total)

structural_row <- tibble::tibble(
  family = "Common-shock (structural)", aic = NA_real_,
  diversified_var = v, diversified_es = e,
  additive_var = base_row$additive_var, additive_es = base_row$additive_es,
  benefit_var = base_row$additive_var - v, benefit_es = base_row$additive_es - e,
  benefit_var_pct = (base_row$additive_var - v) / base_row$additive_var,
  benefit_es_pct  = (base_row$additive_es  - e) / base_row$additive_es
)

var_comparison <- var_comparison |>
  dplyr::filter(family != "Common-shock (structural)") |>
  dplyr::bind_rows(structural_row)
write.csv(var_comparison, "data/var_comparison.csv", row.names = FALSE)

cat("=== common_shock_model.R: diagnostic summary ===\n\n")
print(structure_params)
cat("\nStructural diversified VaR:", format(round(v), big.mark = ","),
    "| benefit", round(100 * structural_row$benefit_var_pct, 1), "%\n")
cat("ICT-Execution annual Kendall tau (first 20,000 years):",
    round(cor(ict_loss[seq_len(min(params$ground_truth$kendall_subsample, n_sim))], exec_loss[seq_len(min(params$ground_truth$kendall_subsample, n_sim))], method = "kendall"), 3), "\n")
cat("Done.\n")
