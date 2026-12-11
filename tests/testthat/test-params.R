test_that("params.yaml loads and validates", {
  p <- load_params(proj("params.yaml"))
  expect_equal(p$var_level, 0.999)
  expect_length(p$generator$categories, 5)
  expect_true(all(p$dependence_stress$rho_grid >= 0 & p$dependence_stress$rho_grid < 1))
})

test_that("validate_params rejects impossible settings", {
  p <- load_params(proj("params.yaml"))

  bad <- p; bad$var_level <- 1.5
  expect_error(validate_params(bad))

  bad <- p; bad$generator$categories[["Internal Fraud"]]$severity_sigma <- -1
  expect_error(validate_params(bad))

  bad <- p; bad$generator$categories[["Extra"]] <- bad$generator$categories[[1]]
  expect_error(validate_params(bad))

  bad <- p; bad$fitting$dispersion_threshold <- 0.5
  expect_error(validate_params(bad))
})

test_that("generator_categories keeps the YAML order, which fixes the random stream", {
  cats <- generator_categories(params)
  expect_equal(cats$category, names(params$generator$categories))
  expect_equal(cats$category, category_order)
  expect_named(cats, c("category", "lambda_annual", "severity_median", "severity_sigma"))
})
