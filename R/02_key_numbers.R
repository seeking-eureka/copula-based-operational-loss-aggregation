# ==============================================================================
# 02_key_numbers.R -- every number quoted in the prose is computed here or inline
# from the CSVs loaded in 01_data.R. The stopifnot() guard at the end fails the
# render if a data refresh changes the order of the three uncertainty sources
# ranked in the Conclusion, so the prose cannot go stale silently.
# ==============================================================================


structural_label <- "Common-shock (structural)"

ref        <- reference_copula
n_sim_main <- max(mc_error$n_sim)

ref_row  <- var_comparison |> dplyr::filter(family == ref$family)
ind_row  <- var_comparison |> dplyr::filter(family == "Independence")
cs_row   <- var_comparison |> dplyr::filter(family == structural_label)
vc_cop   <- var_comparison |> dplyr::filter(family != structural_label)

gt     <- ground_truth |> dplyr::filter(is.na(category)) |> dplyr::select(metric, value) |> tibble::deframe()
gt_cat <- ground_truth |> dplyr::filter(!is.na(category))
gt_var <- \(cat) gt_cat$value[gt_cat$metric == "standalone_var_999" & gt_cat$category == cat]

bs <- param_bootstrap_summary |> tibble::column_to_rownames("metric")

tau_test <- dependence_test |> dplyr::filter(statistic == "kendall_tau")
rho_test <- dependence_test |> dplyr::filter(statistic == "spearman_rho")

# Tail dependence of the reference t copula
lambda_ref <- 2 * pt(-sqrt((ref$df + 1) * (1 - ref$param) / (1 + ref$param)), ref$df + 1)

# Clayton: tau = theta / (theta + 2)
clayton_theta <- as.numeric(copula_aic$params[copula_aic$family == "Clayton"])
clayton_tau   <- clayton_theta / (clayton_theta + 2)

aic_rank <- \(fam) copula_aic$rank[copula_aic$family == fam]
aic_of   <- \(fam) copula_aic$aic[copula_aic$family == fam]
non_t    <- copula_aic |> dplyr::filter(!family %in% c("Independence"), !stringr::str_starts(family, "t "))
lr_range <- range(copula_aic$lr_p_value, na.rm = TRUE)

# Monte Carlo error at the main-run size, and the spread across families
mc_main     <- mc_error |> dplyr::filter(n_sim == n_sim_main)
mc_small    <- mc_error |> dplyr::filter(n_sim == min(n_sim))
mc_sd_ref   <- mc_main  |> dplyr::filter(family == ref$family, metric == "diversified_var") |> dplyr::pull(sd)
mc_sd_small <- mc_small |> dplyr::filter(family == ref$family, metric == "diversified_var") |> dplyr::pull(sd)
mc_sd_ben   <- mc_main  |> dplyr::filter(family == ref$family, metric == "benefit_var_pct") |> dplyr::pull(sd)
mc_rep_main <- mc_main$n_rep[1]
mc_rep_small <- mc_small$n_rep[1]
spread_var  <- diff(range(vc_cop$diversified_var))
spread_ben  <- diff(range(vc_cop$benefit_var_pct))
spread_small_mean <- mc_small |> dplyr::filter(family == "Cross-family range", metric == "diversified_var") |> dplyr::pull(mean)

# Bootstrap, stress test, tail scenario
boot_var_width <- bs["diversified_var_999", "p95"] - bs["diversified_var_999", "p05"]
boot_ben_lo    <- bs["benefit_var_pct", "p05"]
boot_ben_hi    <- bs["benefit_var_pct", "p95"]

stress_g   <- dependence_stress |> dplyr::filter(copula == "Gaussian (5-D)")
stress_t_df <- params$dependence_stress$t_df
stress_t    <- dependence_stress |> dplyr::filter(copula == paste0("t, df = ", stress_t_df, " (5-D)"))
rho_mid <- 0.25   # grid points quoted in the prose; must be in params.yaml's rho_grid
rho_hi  <- 0.5
stopifnot(all(c(rho_mid, rho_hi) %in% params$dependence_stress$rho_grid))
disp_threshold <- params$fitting$dispersion_threshold
stress_row <- \(d, r) d |> dplyr::filter(rho == r)
stress_base     <- dependence_stress |> dplyr::filter(scenario == "Base case")
stress_targeted <- dependence_stress |> dplyr::filter(scenario == "Targeted: CBP-Internal Fraud")
stress_var_range <- stress_row(stress_g, rho_hi)$diversified_var - stress_row(stress_g, 0)$diversified_var
stress_ben_lo    <- stress_row(stress_g, rho_hi)$benefit_var_pct

tail_base  <- tail_sensitivity[1, ]
tail_heavy <- tail_sensitivity[2, ]

# The conclusion ranks three sources of uncertainty by size. Fail the render if
# a data refresh ever changes that order, so the prose cannot go stale silently.
stopifnot(
  boot_var_width > stress_var_range,
  stress_var_range > spread_var
)

# Years in which Clients & Business Practices is the largest category
cbp_top_years <- annual_category_losses |>
  dplyr::slice_max(total_loss, by = year) |>
  dplyr::count(category) |>
  dplyr::filter(category == "Clients & Business Practices") |>
  dplyr::pull(n)

# Contagion: share of months with at least one ICT event
ict_trigger_share <- monthly_category_losses |>
  dplyr::filter(category == "ICT & Business Disruption") |>
  dplyr::summarise(share = mean(event_count > 0)) |>
  dplyr::pull(share)
ict_trigger_per_year <- monthly_category_losses |>
  dplyr::filter(category == "ICT & Business Disruption") |>
  dplyr::summarise(n = sum(event_count > 0), .by = year)

exec_fit <- marginal_fits |> dplyr::filter(category == "Execution, Delivery & Process Mgmt")

# Share of additive VaR from the two heaviest categories
top2_share <- standalone_var_es |>
  dplyr::slice_max(var_999, n = 2) |>
  dplyr::summarise(s = sum(var_999)) |> dplyr::pull(s) / sum(standalone_var_es$var_999)
top2_names <- standalone_var_es |> dplyr::slice_max(var_999, n = 2) |> dplyr::pull(category)
cbp_name  <- "Clients & Business Practices"
model_cbp_var <- standalone_var_es$var_999[standalone_var_es$category == cbp_name]
cbp_sigma <- sigma_ci |> dplyr::filter(category == "Clients & Business Practices")
true_cbp_sigma <- gt_cat$value[gt_cat$metric == "true_severity_sigma" & gt_cat$category == "Clients & Business Practices"]

# Lookup used by the reader notes under the marginal-fits table
mf <- \(cat, col) marginal_fits[[col]][marginal_fits$category == cat]
