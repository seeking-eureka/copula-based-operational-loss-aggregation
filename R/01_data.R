# ==============================================================================
# 01_data.R -- loads params.yaml and every CSV written by scripts/*.R.
# Run the pipeline first (Rscript run_all.R) if data/ is empty.
# ==============================================================================

source("R/params.R")
params <- load_params()

# ------------------------------------------------------------------------------
# Load pre-computed data (written by scripts/*.R, see Reproducibility notes in
# INSTRUCTIONS.md Sec 2 for the run order)
# ------------------------------------------------------------------------------
rd <- function(f) {
  path <- file.path("data", f)
  if (!file.exists(path)) {
    stop("data/", f, " is missing. data/ is written by the pipeline scripts; ",
         "run `Rscript run_all.R` (about 30 minutes) to regenerate it.", call. = FALSE)
  }
  read_csv(path, show_col_types = FALSE)
}

loss_events             <- rd("loss_events.csv")
monthly_category_losses <- rd("monthly_category_losses.csv")
annual_category_losses  <- rd("annual_category_losses.csv")
marginal_fits           <- rd("marginal_fits.csv")
copula_aic              <- rd("copula_aic.csv")
pseudo_obs_df           <- rd("pseudo_obs.csv")
copula_overlay          <- rd("copula_overlay.csv")
reference_copula        <- rd("reference_copula.csv")
dependence_test         <- rd("dependence_test.csv")
vine_check              <- rd("vine_check.csv")
standalone_var_es       <- rd("standalone_var_es.csv")
var_comparison          <- rd("var_comparison.csv")
mc_error                <- rd("mc_error.csv")
ground_truth            <- rd("ground_truth.csv")
param_bootstrap_summary <- rd("param_bootstrap_summary.csv")
sigma_ci                <- rd("sigma_ci.csv")
dependence_stress       <- rd("dependence_stress.csv")
tail_sensitivity        <- rd("tail_sensitivity.csv")
common_shock_params     <- rd("common_shock_params.csv")
