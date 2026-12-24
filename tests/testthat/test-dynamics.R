test_that("dynamics() creates valid phase_dynamics", {

  dyn <- dynamics("active", y ~ x)
  expect_s3_class(dyn, "phase_dynamics")
  expect_equal(dyn$phase, "active")
  expect_equal(dyn$response, "y")
})

test_that("dynamics() requires two-sided formula", {
  expect_error(dynamics("A", ~ x), "two-sided")
})

test_that("dynamics() rejects difference terms", {
  expect_error(dynamics("A", diff(y) ~ x), "difference|delta")
  expect_error(dynamics("A", delta_y ~ x), "difference|delta")
})

test_that("print.phase_dynamics works", {
  dyn <- dynamics("active", y ~ x, family = poisson())
  expect_output(print(dyn), "active")
  expect_output(print(dyn), "poisson")
})

test_that("dynamics() reads differences from the parse tree of the formula", {
  expect_s3_class(dynamics("A", y ~ x - 1), "phase_dynamics")
  expect_s3_class(dynamics("A", y ~ delta_t), "phase_dynamics")
  expect_s3_class(dynamics("A", y ~ I(a - b)), "phase_dynamics")
  expect_s3_class(dynamics("A", cbind(y, n - y) ~ x, family = binomial()),
                  "phase_dynamics")
  expect_error(dynamics("A", y - y_before ~ x), "difference/delta")
  expect_error(dynamics("A", I(y - y_before) ~ x), "difference/delta")
  expect_error(dynamics("A", y ~ diff(x)), "difference/delta")
  expect_error(dynamics("A", Delta ~ x), "difference/delta")
  expect_error(dynamics("A", cbind(y - y_before, n) ~ x), "difference/delta")
})
