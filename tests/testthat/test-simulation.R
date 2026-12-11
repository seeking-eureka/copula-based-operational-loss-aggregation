test_that("grouped_sums adds severities within each group", {
  n <- c(2, 0, 3)
  set.seed(1); res <- grouped_sums(n, 0, 1)
  set.seed(1); x <- rlnorm(5, 0, 1)
  expect_equal(res, c(sum(x[1:2]), 0, sum(x[3:5])))

  set.seed(1); res_m <- grouped_sums(n, 0, 1, mult = c(1, 2, 3))
  expect_equal(res_m, c(sum(x[1:2]), 0, 3 * sum(x[3:5])))
})

test_that("grouped_sums returns zeros when there are no events", {
  expect_equal(grouped_sums(c(0, 0, 0), 0, 1), c(0, 0, 0))
})

test_that("annual Poisson-lognormal losses have the right mean", {
  p <- list(lambda_monthly = 1, sev_mu = 0, sev_sigma = 0.5, freq_model = "Poisson",
            nb_size = NA_real_, nb_mu = NA_real_)
  set.seed(11)
  x <- simulate_annual_losses(20000, p)
  expect_length(x, 20000)
  expect_equal(mean(x), 12 * exp(0.125), tolerance = 0.02)
})

test_that("the negative binomial branch has the right mean and extra dispersion", {
  p_nb <- list(lambda_monthly = 1, sev_mu = 0, sev_sigma = 0.01, freq_model = "NegBin",
               nb_size = 2, nb_mu = 1)
  set.seed(12)
  x <- simulate_annual_losses(20000, p_nb)
  expect_equal(mean(x), 12 * exp(0.00005), tolerance = 0.03)
  p_po <- modifyList(p_nb, list(freq_model = "Poisson"))
  set.seed(12)
  expect_gt(var(x), var(simulate_annual_losses(20000, p_po)))
})

test_that("zero frequency gives zero losses", {
  p <- list(lambda_monthly = 0, sev_mu = 0, sev_sigma = 1, freq_model = "Poisson",
            nb_size = NA_real_, nb_mu = NA_real_)
  expect_true(all(simulate_annual_losses(100, p) == 0))
})

test_that("chunking preserves the requested length", {
  p <- list(lambda_monthly = 0.5, sev_mu = 0, sev_sigma = 1, freq_model = "Poisson",
            nb_size = NA_real_, nb_mu = NA_real_)
  expect_length(simulate_annual_losses(1050, p, chunk_size = 400), 1050)
})

test_that("simulate_marginals is seeded, named and ordered", {
  mp <- purrr::map(category_order, \(cat) {
    list(lambda_monthly = 0.5, sev_mu = 8, sev_sigma = 1, freq_model = "Poisson",
         nb_size = NA_real_, nb_mu = NA_real_)
  }) |> rlang::set_names(category_order)
  set.seed(3); a <- simulate_marginals(mp, 500)
  set.seed(3); b <- simulate_marginals(mp, 500)
  expect_identical(a, b)
  expect_named(a, category_order)
  expect_true(all(lengths(a) == 500))
})

test_that("expected shortfall is at least the VaR", {
  set.seed(5); x <- rlnorm(50000)
  expect_gte(standalone_es(x), standalone_var(x))
})
