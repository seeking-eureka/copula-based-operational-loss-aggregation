# Reads and validates params.yaml. Scripts and pages call load_params();
# the PARAMS_FILE environment variable points to another file (used only to
# smoke-test the pipeline at small run sizes).

load_params <- function(path = Sys.getenv("PARAMS_FILE", "params.yaml")) {
  params <- yaml::read_yaml(path)
  validate_params(params)
  params
}

validate_params <- function(params) {
  stopifnot(
    params$var_level > 0, params$var_level < 1,
    params$generator$n_years > 0,
    length(params$generator$categories) == 5,
    params$generator$contagion$extra_lambda >= 0,
    params$generator$contagion$severity_multiplier > 0,
    params$joint_simulation$n_sim_main %% params$joint_simulation$chunk_size == 0 ||
      params$joint_simulation$n_sim_main < params$joint_simulation$chunk_size,
    params$ground_truth$n_years %% params$ground_truth$chunk_years == 0,
    params$fitting$dispersion_threshold >= 1,
    all(params$dependence_stress$rho_grid >= 0), all(params$dependence_stress$rho_grid < 1),
    params$bootstrap$n_boot > 0
  )
  for (nm in names(params$generator$categories)) {
    spec <- params$generator$categories[[nm]]
    stopifnot(spec$lambda_annual > 0, spec$severity_median > 0, spec$severity_sigma > 0)
  }
  invisible(params)
}

# Generator categories as a tibble, in the order that fixes the random stream.
generator_categories <- function(params) {
  cats <- params$generator$categories
  tibble::tibble(
    category        = names(cats),
    lambda_annual   = purrr::map_dbl(cats, "lambda_annual"),
    severity_median = purrr::map_dbl(cats, "severity_median"),
    severity_sigma  = purrr::map_dbl(cats, "severity_sigma")
  )
}
