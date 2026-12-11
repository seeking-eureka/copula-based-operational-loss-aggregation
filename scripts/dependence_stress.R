# ==============================================================================
# dependence_stress.R
# Project: The Diversification Question (NexaCore Financial Technologies)
#
# Purpose: The base case models dependence for one pair only and treats the
#          other three categories as independent. This script relaxes that.
#          It puts all five categories through a five-dimensional copula with
#          a single common parameter rho (Gaussian, then Student-t with 4
#          degrees of freedom) over a grid of rho, and runs one targeted
#          scenario: the reference t(df=2) copula on Clients & Business
#          Practices <-> Internal Fraud, the two categories that carry most
#          of the standalone VaR, on top of the base case.
#
#          rho is the copula's own correlation parameter, not a claim that
#          Pearson correlation of losses equals rho.
#
# Output:  data/dependence_stress.csv
# Seed:    42
# ==============================================================================

library(tidyverse)
library(copula)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

set.seed(params$seed)

n_sim <- params$dependence_stress$n_sim
rho_grid <- params$dependence_stress$rho_grid

marginal_fits <- read.csv("data/marginal_fits.csv",    stringsAsFactors = FALSE)
reference     <- read.csv("data/reference_copula.csv", stringsAsFactors = FALSE)

marg_params <- marginal_params_list(marginal_fits)
samples     <- simulate_marginals(marg_params, n_sim)
sorted  <- purrr::map(samples, sort)

sa           <- standalone_table(samples)
additive_var <- sum(sa$var_999)
additive_es  <- sum(sa$es_999)

summarise_total <- function(total, scenario, copula_label, rho = NA_real_) {
  v <- standalone_var(total)
  e <- standalone_es(total)
  tibble::tibble(
    scenario = scenario, copula = copula_label, rho = rho,
    diversified_var = v, diversified_es = e,
    additive_var = additive_var, additive_es = additive_es,
    benefit_var_pct = (additive_var - v) / additive_var,
    benefit_es_pct  = (additive_es  - e) / additive_es
  )
}

# ------------------------------------------------------------------------------
# Base case: reference copula on ICT <-> Execution, everything else independent
# ------------------------------------------------------------------------------
u1 <- runif(n_sim)
w  <- runif(n_sim)
u2 <- pair_second_uniform(u1, w, reference$family, reference$param)

ict_base  <- quantile_map_sorted(u1, sorted[["ICT & Business Disruption"]])
exec_base <- quantile_map_sorted(u2, sorted[["Execution, Delivery & Process Mgmt"]])
others_base <- samples[["Internal Fraud"]] + samples[["External Fraud"]] +
  samples[["Clients & Business Practices"]]

base_total <- ict_base + exec_base + others_base
results <- list(summarise_total(base_total, "Base case", paste0(reference$family, " on ICT-Execution only")))

# ------------------------------------------------------------------------------
# Five-dimensional copulas
# ------------------------------------------------------------------------------
map_five <- function(u) {
  rowSums(purrr::map_dfc(seq_along(category_order), \(j) {
    quantile_map_sorted(u[, j], sorted[[category_order[j]]])
  }))
}

for (rho in rho_grid) {
  g <- copula::normalCopula(param = rho, dim = 5, dispstr = "ex")
  results[[length(results) + 1]] <- summarise_total(
    map_five(copula::rCopula(n_sim, g)), paste0("Gaussian, rho = ", rho), "Gaussian (5-D)", rho
  )
  tc <- copula::tCopula(param = rho, dim = 5, dispstr = "ex", df = params$dependence_stress$t_df, df.fixed = TRUE)
  results[[length(results) + 1]] <- summarise_total(
    map_five(copula::rCopula(n_sim, tc)), paste0("t (df=", params$dependence_stress$t_df, "), rho = ", rho),
    paste0("t, df = ", params$dependence_stress$t_df, " (5-D)"), rho
  )
}

# ------------------------------------------------------------------------------
# Targeted scenario: reference copula on Clients & Business Practices <-> Internal Fraud
# ------------------------------------------------------------------------------
ref_cop  <- build_copula_object(reference$family, reference$param)
v        <- copula::rCopula(n_sim, ref_cop)
cbp_dep  <- quantile_map_sorted(v[, 1], sorted[["Clients & Business Practices"]])
if_dep   <- quantile_map_sorted(v[, 2], sorted[["Internal Fraud"]])

targeted_total <- ict_base + exec_base + cbp_dep + if_dep + samples[["External Fraud"]]
results[[length(results) + 1]] <- summarise_total(
  targeted_total, "Targeted: CBP-Internal Fraud", paste0(reference$family, " added on CBP-Internal Fraud"), NA_real_
)

dependence_stress <- dplyr::bind_rows(results)
write.csv(dependence_stress, "data/dependence_stress.csv", row.names = FALSE)

cat("=== dependence_stress.R: diagnostic summary ===\n\n")
print(dplyr::select(dependence_stress, scenario, diversified_var, diversified_es, benefit_var_pct, benefit_es_pct), n = 20)
cat("\nDone.\n")
