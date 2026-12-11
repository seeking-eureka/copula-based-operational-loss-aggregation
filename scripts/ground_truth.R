# ==============================================================================
# ground_truth.R
# Project: The Diversification Question (NexaCore Financial Technologies)
#
# Purpose: Simulates the TRUE data-generating process of generate_losses.R
#          (true parameters, monthly contagion) for 2,000,000 years and
#          computes the capital figures the fitted model is trying to
#          estimate. The data are synthetic, so the truth is knowable; the
#          model's estimates are compared with it in index.qmd.
#
# Contagion mechanism (as in generate_losses.R): in a month with at least one
# ICT event, Execution draws Poisson(3) extra events and ALL Execution
# severities that month are multiplied by 1.4.
#
# Output:  data/ground_truth.csv  (metric, category, value, note)
# Seed:    42
# ==============================================================================

library(tidyverse)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

set.seed(params$seed)

n_truth_years <- params$ground_truth$n_years
chunk_years   <- params$ground_truth$chunk_years

truth_params <- generator_categories(params) |>
  dplyr::rename(median = severity_median, sigma = severity_sigma)

contagion_lambda_extra        <- params$generator$contagion$extra_lambda
contagion_severity_multiplier <- params$generator$contagion$severity_multiplier

simulate_chunk <- function(years) {
  p <- truth_params |> tibble::column_to_rownames("category")
  independent <- function(cat) {
    grouped_sums(rpois(years, p[cat, "lambda_annual"]), log(p[cat, "median"]), p[cat, "sigma"])
  }

  months   <- years * 12
  ict_n    <- rpois(months, p["ICT & Business Disruption", "lambda_annual"] / 12)
  trigger  <- ict_n > 0
  exec_n   <- rpois(months, p["Execution, Delivery & Process Mgmt", "lambda_annual"] / 12) +
    ifelse(trigger, rpois(months, contagion_lambda_extra), 0L)
  mult     <- ifelse(trigger, contagion_severity_multiplier, 1)

  ict_month  <- grouped_sums(ict_n,  log(p["ICT & Business Disruption", "median"]), p["ICT & Business Disruption", "sigma"])
  exec_month <- grouped_sums(exec_n, log(p["Execution, Delivery & Process Mgmt", "median"]),
                             p["Execution, Delivery & Process Mgmt", "sigma"], mult)
  year_id <- rep(seq_len(years), each = 12)

  cbind(
    `Internal Fraud`                     = independent("Internal Fraud"),
    `External Fraud`                     = independent("External Fraud"),
    `ICT & Business Disruption`          = as.vector(rowsum(ict_month,  year_id)),
    `Execution, Delivery & Process Mgmt` = as.vector(rowsum(exec_month, year_id)),
    `Clients & Business Practices`       = independent("Clients & Business Practices")
  )
}

annual <- do.call(rbind, purrr::map(seq_len(n_truth_years / chunk_years), \(i) simulate_chunk(chunk_years)))

standalone <- tibble::tibble(
  category = colnames(annual),
  var_999  = apply(annual, 2, standalone_var),
  es_999   = apply(annual, 2, standalone_es)
)

total          <- rowSums(annual)
additive_var   <- sum(standalone$var_999)
additive_es    <- sum(standalone$es_999)
diversified_var <- standalone_var(total)
diversified_es  <- standalone_es(total)

# Dependence removed: shuffle Execution against ICT, years otherwise intact.
permuted <- annual
permuted[, "Execution, Delivery & Process Mgmt"] <- sample(annual[, "Execution, Delivery & Process Mgmt"])
permuted_total <- rowSums(permuted)

# Rank correlations. Kendall is O(n^2) in base R, so it uses the first 20,000 years.
ict  <- annual[, "ICT & Business Disruption"]
exec <- annual[, "Execution, Delivery & Process Mgmt"]
k_idx <- seq_len(min(params$ground_truth$kendall_subsample, n_truth_years))


ground_truth <- dplyr::bind_rows(
  standalone |>
    tidyr::pivot_longer(c(var_999, es_999), names_to = "statistic", values_to = "value") |>
    dplyr::transmute(metric = paste0("standalone_", statistic), category, value, note = ""),
  truth_params |>
    dplyr::transmute(metric = "true_severity_sigma", category, value = sigma, note = "generating value"),
  tibble::tribble(
    ~metric,                         ~category, ~value,                                            ~note,
    "additive_var_999",              NA,        additive_var,                                       "",
    "additive_es_999",               NA,        additive_es,                                        "",
    "diversified_var_999",           NA,        diversified_var,                                    "",
    "diversified_es_999",            NA,        diversified_es,                                     "",
    "benefit_var_pct",               NA,        (additive_var - diversified_var) / additive_var,    "",
    "benefit_es_pct",                NA,        (additive_es  - diversified_es)  / additive_es,     "",
    "kendall_tau_ict_exec",          NA,        cor(ict[k_idx], exec[k_idx], method = "kendall"),   paste("first", length(k_idx), "simulated years"),
    "spearman_rho_ict_exec",         NA,        cor(ict, exec, method = "spearman"),                "all simulated years",
    "diversified_var_999_permuted",  NA,        standalone_var(permuted_total),                     "Execution shuffled against ICT",
    "diversified_es_999_permuted",   NA,        standalone_es(permuted_total),                      "Execution shuffled against ICT",
    "n_truth_years",                 NA,        n_truth_years,                                      ""
  )
)

write.csv(ground_truth, "data/ground_truth.csv", row.names = FALSE)

cat("=== ground_truth.R: diagnostic summary ===\n\n")
print(standalone)
cat("\nAdditive VaR:     ", format(round(additive_var), big.mark = ","), "\n")
cat("Diversified VaR:  ", format(round(diversified_var), big.mark = ","), "\n")
cat("Benefit (VaR):    ", round(100 * (additive_var - diversified_var) / additive_var, 1), "%\n")
cat("Benefit (ES):     ", round(100 * (additive_es - diversified_es) / additive_es, 1), "%\n")
cat("Permuted VaR:     ", format(round(standalone_var(permuted_total)), big.mark = ","),
    " (", round(100 * (standalone_var(permuted_total) / diversified_var - 1), 2), "% vs. true)\n", sep = "")
cat("Done.\n")
