rgpd <- function(n, k, sigma = 1) {
  u <- runif(n)
  if (k == 0) -sigma * log(1 - u) else sigma * ((1 - u)^(-k) - 1) / k
}

test_that("estimate_pareto_k recovers the shape of a generalized Pareto sample", {
  set.seed(42)
  for (k in c(-0.3, 0, 0.3, 0.6)) {
    est <- mean(replicate(50, estimate_pareto_k(rgpd(2000, k))))
    expect_equal(est, k, tolerance = 0.05, info = paste("k =", k))
  }
})

test_that("smooth_pareto_tail reproduces the scale of the sample", {
  set.seed(43)
  x <- rgpd(5000, 0.3, sigma = 2)
  smoothed <- smooth_pareto_tail(x, estimate_pareto_k(x), length(x))
  expect_equal(median(smoothed), median(x), tolerance = 0.05)
  expect_equal(mean(smoothed), mean(x), tolerance = 0.05)
})

test_that("psis_smooth flags heavy-tailed ratios and bounds the weights", {
  set.seed(44)
  light <- psis_smooth(rnorm(4000, sd = 0.1))
  heavy <- psis_smooth(log(rgpd(4000, 0.9) + 1))
  expect_lt(light$k, 0.5)
  expect_gt(heavy$k, 0.7)
  expect_true(all(light$log_weights <= 0))
  expect_equal(sort(order(light$log_weights)), seq_len(4000))
})
