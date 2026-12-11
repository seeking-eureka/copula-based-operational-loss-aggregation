# ==============================================================================
# joint_simulation.R
# Project: The Diversification Question - Copula-Based Aggregation of
#          Operational Risk Losses (NexaCore Financial Technologies)
#
# Purpose: (1) Monte Carlo simulation of the joint annual total loss across
#              all 5 categories. The ICT <-> Execution/Process pair is drawn
#              through each candidate copula (copula uniforms mapped through
#              each category's own simulated annual-loss distribution); the
#              other 3 categories are simulated independently and summed in.
#          (2) Diversified 99.9% VaR and Expected Shortfall against the
#              additive ("silo") sum of standalone category VaR/ES.
#          (3) Repeats (1) for independence plus each copula family, using
#              COMMON RANDOM NUMBERS: every family shares the same marginal
#              draws and the same base uniforms (u1, w), so differences
#              between families are differences in dependence, not noise.
#          (4) mc_replicate(): reruns the whole simulation with fresh draws to
#              measure Monte Carlo error, so it can be compared with the
#              spread across families.
#
# CHANGES 2026-12-11 (critical-review fix list):
#   - Independence added as a family.
#   - Main run raised from 50,000 to 1,000,000 draws.
#   - Reference case is the best-ranked t copula (data/reference_copula.csv);
#     AIC itself prefers independence.
#   - Monte Carlo error table (data/mc_error.csv).
#   - Count marginal follows freq_model in marginal_fits.csv.
#
# Output:  data/standalone_var_es.csv, data/var_comparison.csv,
#          data/joint_sim.csv (first 50,000 draws of the reference case only),
#          data/mc_error.csv
#
# Seed:    42 (project standard)
# ==============================================================================

library(tidyverse)
library(copula)

source("R/params.R")
params <- load_params()
source("R/sim_helpers.R")

set.seed(params$seed)

marginal_fits  <- read.csv("data/marginal_fits.csv",  stringsAsFactors = FALSE)
copula_aic     <- read.csv("data/copula_aic.csv",     stringsAsFactors = FALSE)
reference_cop  <- read.csv("data/reference_copula.csv", stringsAsFactors = FALSE)

n_sim_main <- params$joint_simulation$n_sim_main
marg_params <- marginal_params_list(marginal_fits)
families   <- representative_families(copula_aic)
reference_label <- reference_cop$family

# ------------------------------------------------------------------------------
# 1. Main run
# ------------------------------------------------------------------------------
samples <- simulate_marginals(marg_params, n_sim_main)
u1 <- runif(n_sim_main)
w  <- runif(n_sim_main)

main <- evaluate_families(samples, families, u1, w, keep = reference_label)

standalone_var_es <- main$standalone
var_comparison    <- main$table |> dplyr::arrange(aic)

write.csv(standalone_var_es, "data/standalone_var_es.csv", row.names = FALSE)
write.csv(var_comparison,    "data/var_comparison.csv",    row.names = FALSE)

ref_draws <- main$kept
keep_n <- min(50000, n_sim_main)
write.csv(
  tibble::tibble(
    iter           = seq_len(keep_n),
    internal_fraud = samples[["Internal Fraud"]][seq_len(keep_n)],
    external_fraud = samples[["External Fraud"]][seq_len(keep_n)],
    ict            = ref_draws$ict[seq_len(keep_n)],
    exec           = ref_draws$exec[seq_len(keep_n)],
    conduct        = samples[["Clients & Business Practices"]][seq_len(keep_n)],
    joint_total    = ref_draws$total[seq_len(keep_n)]
  ),
  "data/joint_sim.csv", row.names = FALSE
)

# ------------------------------------------------------------------------------
# 2. Monte Carlo replication
# ------------------------------------------------------------------------------
# Each replicate redraws the marginals and the base uniforms and evaluates every
# family on them. Returns one row per replicate and family.
mc_replicate <- function(families, n_rep = 100, n_sim = 50000) {
  purrr::map_dfr(seq_len(n_rep), function(r) {
    s <- simulate_marginals(marg_params, n_sim)
    evaluate_families(s, families, runif(n_sim), runif(n_sim))$table |>
      dplyr::mutate(rep = r, n_sim = n_sim)
  })
}

summarise_mc <- function(reps) {
  n_rep <- dplyr::n_distinct(reps$rep)
  per_family <- reps |>
    tidyr::pivot_longer(c(diversified_var, diversified_es, benefit_var_pct, benefit_es_pct),
                        names_to = "metric", values_to = "value") |>
    dplyr::summarise(
      n_rep = n_rep,
      mean = mean(value), sd = sd(value),
      q025 = quantile(value, 0.025), q975 = quantile(value, 0.975),
      .by = c(family, n_sim, metric)
    )
  # Range across families inside each replicate (same draws), then over replicates.
  ranges <- reps |>
    dplyr::summarise(
      diversified_var = max(diversified_var) - min(diversified_var),
      benefit_var_pct = max(benefit_var_pct) - min(benefit_var_pct),
      .by = c(rep, n_sim)
    ) |>
    tidyr::pivot_longer(c(diversified_var, benefit_var_pct), names_to = "metric", values_to = "value") |>
    dplyr::summarise(
      family = "Cross-family range", n_rep = n_rep,
      mean = mean(value), sd = sd(value),
      q025 = quantile(value, 0.025), q975 = quantile(value, 0.975),
      .by = c(n_sim, metric)
    )
  dplyr::bind_rows(per_family, ranges)
}

cat("Running Monte Carlo replication (small run size) ...\n")
mc_small <- mc_replicate(families, n_rep = params$joint_simulation$mc_replication$small$n_rep,
                         n_sim = params$joint_simulation$mc_replication$small$n_sim)
cat("Running Monte Carlo replication (large run size) ...\n")
mc_large <- mc_replicate(families, n_rep = params$joint_simulation$mc_replication$large$n_rep,
                         n_sim = params$joint_simulation$mc_replication$large$n_sim)

mc_error <- dplyr::bind_rows(summarise_mc(mc_small), summarise_mc(mc_large))
write.csv(mc_error, "data/mc_error.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Console diagnostics
# ------------------------------------------------------------------------------
cat("\n=== joint_simulation.R: diagnostic summary ===\n\n")
cat("Main run draws:", format(n_sim_main, big.mark = ","), "| level:", var_level, "\n\n")
print(standalone_var_es)
cat("\nAdditive VaR:", format(round(var_comparison$additive_var[1]), big.mark = ","), "\n")
cat("Reference case:", reference_label, "\n\n")
print(dplyr::select(var_comparison, family, aic, diversified_var, benefit_var_pct, diversified_es, benefit_es_pct))
cat("\nMonte Carlo error (diversified VaR):\n")
print(mc_error |> dplyr::filter(metric == "diversified_var") |>
        dplyr::select(family, n_sim, n_rep, mean, sd), n = 30)
cat("\nDone.\n")
