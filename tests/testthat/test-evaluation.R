make_samples <- function(n, seed) {
  mp <- purrr::map(seq_along(category_order), \(i) {
    list(lambda_monthly = 0.4 + 0.2 * i, sev_mu = 8 + i / 2, sev_sigma = 0.9,
         freq_model = "Poisson", nb_size = NA_real_, nb_mu = NA_real_)
  }) |> rlang::set_names(category_order)
  set.seed(seed)
  simulate_marginals(mp, n)
}

test_that("evaluate_families reports a consistent additive total and sane benefits", {
  n <- 20000
  s <- make_samples(n, 31)
  fam <- tibble::tibble(family = c("Independence", "Gumbel"), aic = c(0, 1.3), param = c(NA, 1.5))
  set.seed(32)
  ev <- evaluate_families(s, fam, runif(n), runif(n), keep = "Gumbel")

  expect_equal(nrow(ev$table), 2)
  expect_equal(ev$table$additive_var[1], sum(ev$standalone$var_999))
  expect_equal(ev$table$additive_var[1], ev$table$additive_var[2])
  expect_true(all(ev$table$benefit_var_pct > 0 & ev$table$benefit_var_pct < 1))
  expect_equal(ev$table$benefit_var, ev$table$additive_var - ev$table$diversified_var)
  expect_equal(ev$table$benefit_var_pct, ev$table$benefit_var / ev$table$additive_var)
  expect_named(ev$kept, c("ict", "exec", "total"))
  expect_length(ev$kept$total, n)
})

test_that("common random numbers give identical results for identical families", {
  n <- 10000
  s <- make_samples(n, 33)
  fam <- tibble::tibble(family = c("Independence", "Independence"), aic = 0, param = NA_real_)
  set.seed(34)
  ev <- evaluate_families(s, fam, runif(n), runif(n))
  expect_equal(ev$table$diversified_var[1], ev$table$diversified_var[2])
})

test_that("the t-copula grid is charged two parameters in the fitted AIC table", {
  skip_if_not(file.exists(proj("data/copula_aic.csv")))
  aic <- read.csv(proj("data/copula_aic.csv"))
  expect_true(all(aic$k_params[grepl("^t \\(", aic$family)] == 2))
  expect_true(all(aic$k_params[aic$family %in% c("Gaussian", "Clayton", "Gumbel", "Frank")] == 1))
  expect_equal(aic$aic[aic$family == "Independence"], 0)
  expect_equal(aic$rank, seq_len(nrow(aic)))
  expect_false(is.unsorted(aic$aic))
})
