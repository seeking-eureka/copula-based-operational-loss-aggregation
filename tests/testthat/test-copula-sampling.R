test_that("closed-form and bisection inverses match copula::cCopula", {
  set.seed(21)
  u <- runif(400); w <- runif(400)
  for (spec in list(list("Gumbel", 1.3179), list("Frank", 1.3573), list("Frank", -2),
                    list("Gumbel", 3))) {
    ours <- pair_second_uniform(u, w, spec[[1]], spec[[2]])
    ref  <- copula::cCopula(cbind(u, w), build_copula_object(spec[[1]], spec[[2]]),
                            inverse = TRUE)[, 2]
    expect_lt(max(abs(ours - ref)), 1e-3)
  }
})

test_that("conditional sampling gives uniform margins and the right sign of dependence", {
  set.seed(22)
  u <- runif(5000); w <- runif(5000)
  v <- pair_second_uniform(u, w, "Gumbel", 3)
  expect_gt(ks.test(v, "punif")$p.value, 0.001)
  expect_gt(cor(u, v, method = "spearman"), 0.4)
  v_neg <- pair_second_uniform(u, w, "Clayton", -0.5)
  expect_lt(cor(u, v_neg, method = "spearman"), 0)
})

test_that("independence returns the second base uniform unchanged", {
  expect_identical(pair_second_uniform(c(.2, .8), c(.3, .6), "Independence", NA_real_), c(.3, .6))
})

test_that("Gumbel conditional inverse is increasing in w", {
  w <- seq(0.05, 0.95, by = 0.05)
  v <- gumbel_cond_inverse(rep(0.4, length(w)), w, theta = 2)
  expect_true(all(diff(v) > 0))
})

test_that("quantile_map_sorted maps by rank and clamps the ends", {
  s <- 1:10
  expect_equal(quantile_map_sorted(c(0, 0.001, 0.5, 1), s), c(1, 1, 5, 10))
})

test_that("build_copula_object builds the requested family and rejects unknown ones", {
  expect_s4_class(build_copula_object("t (df=4)", 0.3), "tCopula")
  expect_equal(copula::getTheta(build_copula_object("t (df=4)", 0.3), freeOnly = FALSE), c(0.3, 4))
  expect_s4_class(build_copula_object("Frank", 1), "frankCopula")
  expect_error(build_copula_object("Joe", 1), "Unknown copula family")
})

test_that("representative_families keeps the best row of each family and independence", {
  aic <- tibble::tibble(
    family = c("Independence", "Gumbel", "t (df=2)", "t (df=4)"),
    params = c(NA, "1.3", "0.27", "0.28"),
    aic    = c(0, 1.3, 2.4, 3.0)
  )
  rf <- representative_families(aic)
  expect_equal(rf$family, c("Independence", "Gumbel", "t (df=2)"))
  expect_true(is.na(rf$param[1]))
})
