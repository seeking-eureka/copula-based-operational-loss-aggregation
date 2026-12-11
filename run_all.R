# Runs the full pipeline in dependency order, then renders the site.
# Run from the project root: Rscript run_all.R
# Takes roughly 30 minutes, almost all of it in joint_simulation.R (Monte Carlo
# replication) and parameter_bootstrap.R.

scripts <- c(
  "generate_losses", "fit_copulas", "joint_simulation", "common_shock_model",
  "ground_truth", "parameter_bootstrap", "dependence_stress", "tail_sensitivity"
)

dir.create("data", showWarnings = FALSE)
dir.create("models", showWarnings = FALSE)

for (s in scripts) {
  message("== ", s, " ==")
  status <- system2("Rscript", file.path("scripts", paste0(s, ".R")))
  if (status != 0) stop("scripts/", s, ".R failed with status ", status)
}

status <- system2("quarto", "render")
if (status != 0) stop("quarto render failed")
