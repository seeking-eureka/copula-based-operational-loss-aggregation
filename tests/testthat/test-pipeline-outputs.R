# These check the files the pipeline wrote; they skip on a fresh clone before run_all.R.

test_that("the reference copula is the best-ranked t copula", {
  skip_if_not(file.exists(proj("data/reference_copula.csv")))
  ref <- read.csv(proj("data/reference_copula.csv"))
  aic <- read.csv(proj("data/copula_aic.csv"))
  best_t <- aic[grepl("^t \\(", aic$family), ][1, ]
  expect_equal(ref$family, best_t$family)
  expect_equal(ref$param, as.numeric(best_t$params))
  expect_equal(ref$aic_best_family, "Independence")
})

test_that("every copula row in var_comparison shares one additive benchmark", {
  skip_if_not(file.exists(proj("data/var_comparison.csv")))
  vc <- read.csv(proj("data/var_comparison.csv"))
  expect_equal(length(unique(vc$additive_var)), 1)
  expect_equal(vc$benefit_var_pct, (vc$additive_var - vc$diversified_var) / vc$additive_var)
  expect_true("Independence" %in% vc$family)
  expect_true("Common-shock (structural)" %in% vc$family)
})

test_that("ground truth is in the expected range and dependence adds almost nothing", {
  skip_if_not(file.exists(proj("data/ground_truth.csv")))
  gt <- read.csv(proj("data/ground_truth.csv"))
  val <- \(m) gt$value[gt$metric == m & is.na(gt$category)]
  expect_gt(val("diversified_var_999"), 25e6)
  expect_lt(val("diversified_var_999"), 29e6)
  expect_gt(val("benefit_var_pct"), 0.22)
  expect_lt(val("benefit_var_pct"), 0.28)
  expect_lt(abs(val("diversified_var_999_permuted") / val("diversified_var_999") - 1), 0.01)
})

test_that("marginal fits carry the dispersion check", {
  skip_if_not(file.exists(proj("data/marginal_fits.csv")))
  mf <- read.csv(proj("data/marginal_fits.csv"))
  expect_true(all(c("dispersion_index", "freq_model") %in% names(mf)))
  expect_true(all(mf$freq_model %in% c("Poisson", "NegBin")))
  expect_true(all(mf$dispersion_index > 0))
})

test_that("Monte Carlo error is reported at both run sizes", {
  skip_if_not(file.exists(proj("data/mc_error.csv")))
  mc <- read.csv(proj("data/mc_error.csv"))
  expect_length(unique(mc$n_sim), 2)
  expect_true(all(mc$sd > 0))
  expect_true("Cross-family range" %in% mc$family)
})
