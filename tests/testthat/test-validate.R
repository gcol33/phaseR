two_phase <- function(trans = ~ 1, family = gaussian()) {
  phase_model(
    phases("a", "b"),
    transition("a", "b", trans),
    dynamics("a", y ~ 1, family = family),
    dynamics("b", y ~ 1, family = family)
  )
}

test_that("units with one observation are named in the error", {
  d <- data.frame(id = c(1, 1, 2), time = c(1, 2, 1), y = c(1, 2, 3))
  expect_error(
    validate_model_data(two_phase(), d),
    "fewer than 2 observations: 2\\. Phase models require at least 2 time points"
  )
})

test_that("a missing response is reported with its name and count", {
  d <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), y = c(1, NA, 3, 4))
  expect_error(
    validate_model_data(two_phase(), d),
    "Response variable 'y' contains 1 NA values\\. Remove or impute"
  )
})

test_that("a response in the transition formula gives one complete warning", {
  d <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), y = c(1, 2, 3, 4))
  w <- NULL
  withCallingHandlers(
    validate_model_data(two_phase(~ y), d),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(w, 1)
  expect_match(w, "Response variable 'y' appears in transition formula\\. This may indicate")
})

test_that("binomial dynamics need a 0/1 response", {
  d <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), y = c(0, 7, 3, 1))
  expect_error(validate_model_data(two_phase(family = binomial()), d),
               "binomial family.*must be 0 or 1")
  d$y <- c(0, 1, 1, 0)
  expect_true(validate_model_data(two_phase(family = binomial()), d))
  expect_true(validate_model_data(two_phase(), transform(d, y = y * 7)))
})

test_that("dynamics() accepts a formula that deparses to several lines", {
  f <- response_variable ~ covariate_one + covariate_two + covariate_three +
    covariate_four + covariate_five
  expect_gt(length(deparse(f)), 1)
  expect_s3_class(dynamics("a", f), "phase_dynamics")
  expect_error(dynamics("a", update(f, . ~ . + diff(covariate_six))),
               "difference/delta")
})

test_that("prior() evaluates distributions where the formula was written", {
  make_prior <- function(scale) prior(beta ~ normal(0, scale))
  expect_equal(make_prior(1.5)$beta$sd, 1.5)
})

test_that("two random-effect terms on one grouping factor are refused", {
  expect_error(parse_formula_re(y ~ x + (1 | site) + (0 + x | site)),
               "share the grouping factor 'site'")
  expect_equal(parse_formula_re(y ~ x + (1 | site) + (1 | plot))$n_re_terms, 2L)
  expect_equal(parse_formula_re(y ~ x + (1 | site / plot))$n_re_terms, 2L)
})

test_that("simulators return one row per unit for a single time point", {
  expect_equal(nrow(sim_phaseR(n_units = 3, n_times = 1, seed = 1)), 3)
  expect_equal(nrow(sim_phaseR_k(n_units = 3, n_times = 1, seed = 1)), 3)
  expect_equal(nrow(sim_phaseR_poisson(n_units = 3, n_times = 1, seed = 1)), 3)
  expect_equal(nrow(sim_phaseR_binomial(n_units = 3, n_times = 1, seed = 1)), 3)
})

test_that("a Laplace fit is summarised as one set of draws", {
  model <- phase_model(
    phases("inactive", "active"),
    transition("inactive", "active", ~ x),
    dynamics("inactive", y ~ 1),
    dynamics("active", y ~ x)
  )
  dat <- sim_phaseR(n_units = 40, n_times = 5, seed = 1)
  fit <- fit_phaseR(model, dat, backend = "laplace", seed = 1, n_samples = 200)
  expect_false("Rhat" %in% colnames(summary(fit)$summaries))
  out <- capture.output(print(fit))
  expect_true(any(grepl("Draws: 200", out)))
  expect_false(any(grepl("Chains", out)))
})
