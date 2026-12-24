count_model <- function(response_0, response_1 = response_0,
                        family = poisson()) {
  reference_two_phase(~ x, response_0, response_1, family_0 = family)
}

# Log predictive density of each observation of one unit given its earlier
# ones, for a two-phase binomial model with `n` trials per observation.
binomial_filter_log_lik <- function(successes, n, x, theta) {
  p_move <- plogis(theta[1] + theta[2] * x)
  e_0 <- dbinom(successes, n, plogis(theta[3]))
  e_1 <- dbinom(successes, n, plogis(theta[4] + theta[5] * x))
  ll <- numeric(length(successes))
  a <- c(1, 0)
  ll[1] <- log(e_0[1])
  for (t in seq_along(successes)[-1]) {
    new <- c(a[1] * (1 - p_move[t]) * e_0[t],
             (a[1] * p_move[t] + a[2]) * e_1[t])
    ll[t] <- log(sum(new))
    a <- new / sum(new)
  }
  ll
}

trials_model <- function() {
  phase_model(
    phases("inactive", "active"),
    transition("inactive", "active", ~ x),
    dynamics("inactive", cbind(y, n_trials - y) ~ 1, family = binomial()),
    dynamics("active", cbind(y, n_trials - y) ~ x, family = binomial())
  )
}

test_that("a Poisson response must hold non-negative whole numbers", {
  dat <- reference_data()
  model <- count_model(count ~ x)
  expect_true(validate_model_data(model, dat))
  expect_error(validate_model_data(model, transform(dat, count = count + 0.9)),
               "Poisson family: response variable 'count' must hold non-negative whole")
  expect_error(validate_model_data(model, transform(dat, count = count - 20)),
               "Poisson family")
  expect_error(fit_phaseR(model, transform(dat, count = count + 0.5),
                          backend = "laplace"),
               "Poisson family")
  # Every route to the likelihood checks the counts, new data included
  expect_error(prepare_stan_data(model, transform(dat, count = count + 0.5),
                                 require_response = FALSE),
               "Poisson family")
  expect_false(prepare_stan_data(model, dat[names(dat) != "count"],
                                 require_response = FALSE)$has_response)
  # A Gaussian phase of the same model does not constrain other models
  expect_true(validate_model_data(reference_two_phase(~ x, y ~ x, y ~ 1), dat))
})

test_that("phases that name different responses are refused", {
  dat <- reference_data()
  model <- reference_two_phase(~ x, y ~ 1, count ~ x)
  expect_error(validate_model_data(model, dat),
               "phase 'inactive' have the response `y`.*phase 'active' have `count`")
  expect_error(prepare_stan_data(model, dat), "describe one outcome")
  expect_error(
    validate_model_data(reference_two_phase(~ x, y ~ 1, log(y) ~ x), dat),
    "describe one outcome"
  )
})

test_that("the response expression is evaluated, not only its variable", {
  dat <- reference_data()
  model <- reference_two_phase(~ x, log(y) ~ 1, log(y) ~ x)
  stan_data <- prepare_stan_data(model, dat)
  sorted <- dat[order(dat$id, dat$time), ]
  expect_equal(stan_data$y, log(sorted$y))
  expect_error(validate_model_data(model, transform(dat, y = -abs(y))),
               "Response variable 'log\\(y\\)' contains 160 NA values") |>
    suppressWarnings()
  expect_error(prepare_stan_data(model, dat[names(dat) != "y"]),
               "Response variable 'y' not found")
})

test_that("a cbind() response gives proportions and trials", {
  dat <- reference_data()
  model <- count_model(cbind(successes, trials - successes) ~ x,
                       family = binomial())
  response <- model_response(model, dat)
  expect_equal(response$y, dat$successes / dat$trials)
  expect_equal(response$n_trials, dat$trials)
  expect_true(validate_model_data(model, dat))

  none <- transform(dat, successes = 0, trials = 0)
  expect_equal(model_response(model, none)$y, numeric(nrow(dat)))

  expect_error(
    validate_model_data(model, transform(dat, successes = successes + 0.5)),
    "non-negative whole numbers of successes and failures"
  )
  expect_error(
    validate_model_data(model, transform(dat, successes = trials + 1)),
    "non-negative whole numbers of successes and failures"
  )
  gaussian_phase <- reference_two_phase(
    ~ x, cbind(successes, trials - successes) ~ x,
    cbind(successes, trials - successes) ~ 1,
    family_0 = binomial(), family_1 = gaussian())
  expect_error(validate_model_data(gaussian_phase, dat),
               "give phase 'active' dynamics with family = binomial\\(\\)")
  expect_error(
    validate_model_data(count_model(cbind(successes, trials, x) ~ x,
                                    family = binomial()), dat),
    "cbind\\(successes, failures\\)"
  )
})

test_that("one trial per observation is the 0/1 response", {
  dat <- reference_data()
  single <- reference_target(list(
    model = count_model(bin ~ x, family = binomial()), prior = prior()), dat)
  paired <- reference_target(list(
    model = count_model(cbind(bin, 1 - bin) ~ x, family = binomial()),
    prior = prior()), dat)
  set.seed(1)
  theta <- rnorm(single$n_params, 0, 0.4)
  expect_equal(log_posterior(paired, theta), log_posterior(single, theta))
})

test_that("the binomial likelihood counts every trial", {
  dat <- sim_phaseR_binomial(n_units = 10, n_times = 5, n_trials = 7,
                             seed = 3)
  dat$n_trials <- 1L + (dat$id + dat$time) %% 7L
  dat$y <- pmin(dat$y, dat$n_trials)
  dat <- dat[sample(nrow(dat)), ]
  set.seed(4)
  draws <- cbind(rnorm(3, -1, 0.3), rnorm(3, 0.5, 0.3), rnorm(3, 0.5, 0.3),
                 rnorm(3, -0.5, 0.3), rnorm(3, 0.3, 0.3), 0, 0)
  fit <- list(model = trials_model(), data = dat, draws = draws)

  ll <- compute_pointwise_ll(fit)
  for (d in 1:3) {
    for (unit in unique(dat$id)) {
      rows <- which(dat$id == unit)
      rows <- rows[order(dat$time[rows])]
      expect_equal(ll[d, rows],
                   binomial_filter_log_lik(dat$y[rows], dat$n_trials[rows],
                                           dat$x[rows], draws[d, ]),
                   tolerance = 1e-10)
    }
  }
})

test_that("the default output of sim_phaseR_binomial() can be fitted", {
  dat <- sim_phaseR_binomial(n_units = 150, n_times = 6, seed = 11)
  expect_true(all(dat$n_trials == 10))
  fit <- fit_phaseR(trials_model(), dat, backend = "laplace", seed = 2,
                    n_samples = 400)
  est <- coef(fit)
  expect_equal(unname(est["beta_inactive_(Intercept)"]), 0.5, tolerance = 0.3)
  expect_equal(unname(est["beta_active_(Intercept)"]), -0.5, tolerance = 0.3)
  expect_equal(unname(est["beta_active_x"]), 0.3, tolerance = 0.3)

  proportion <- dat$y / dat$n_trials
  fitted_values <- fitted(fit)
  expect_true(all(fitted_values > 0 & fitted_values < 1))
  expect_equal(residuals(fit), proportion - fitted_values)
  pearson <- residuals(fit, type = "pearson")
  expect_equal(sd(pearson), 1, tolerance = 0.15)

  sims <- posterior_predict(fit, n_sims = 50)
  expect_equal(dim(sims), c(nrow(dat), 50L))
  expect_true(all(abs(sims * 10 - round(sims * 10)) < 1e-9))
  expect_true(all(sims >= 0 & sims <= 1))
  expect_equal(mean(sims), mean(proportion), tolerance = 0.05)

  # Without the response, one trial per row
  new <- dat[c("id", "time", "x")]
  expect_true(all(posterior_predict(fit, newdata = new, n_sims = 20) %in%
                    c(0, 1)))
  expect_equal(nrow(predict(fit, newdata = new)), nrow(dat))
})

test_that("counts beyond the integer range enter the likelihood whole", {
  dat <- reference_data()
  first <- !duplicated(dat$id)
  dat$large <- 3e9 + 1e4 * dat$time
  draws <- rbind(c(-1, 0.5, log(3e9), log(3e9), 0, 0, 0))
  fit <- list(model = count_model(large ~ 1, large ~ x), data = dat,
              draws = draws)
  expect_equal(compute_pointwise_ll(fit)[1, first],
               dpois(dat$large[first], 3e9, log = TRUE), tolerance = 1e-5)

  draws[3:4] <- 0
  dat$successes <- dat$large
  dat$failures <- 3e9
  fit <- list(model = count_model(cbind(successes, failures) ~ 1,
                                  cbind(successes, failures) ~ x,
                                  family = binomial()),
              data = dat, draws = draws)
  expect_equal(compute_pointwise_ll(fit)[1, first],
               dbinom(dat$successes[first], dat$successes[first] + 3e9, 0.5,
                      log = TRUE), tolerance = 1e-5)
})
