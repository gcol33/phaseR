# Socket workers load the installed package, so these tests need the code
# under test to be the installed one.
skip_if_not_installed_build <- function() {
  skip_on_cran()
  # Only an installed package has a Meta directory
  installed <- dir.exists(file.path(getNamespaceInfo("phaseR", "path"), "Meta"))
  skip_if_not(installed, "phaseR is loaded from source, not installed")
}

test_that("parallel_lapply returns the results of lapply in order", {
  expect_equal(phaseR:::parallel_lapply(1:3, function(i, a) i + a, a = 10),
               list(11, 12, 13))
  expect_error(phaseR:::parallel_lapply(1:3, identity, cores = 0), "cores")

  skip_if_not_installed_build()
  expect_equal(phaseR:::parallel_lapply(c(4, 5, 6), phaseR:::resolve_seed,
                                        cores = 2),
               list(4L, 5L, 6L))
})

test_that("chains run on several cores give the draws of chains run in turn", {
  skip_if_not_installed_build()
  model <- phase_model(
    phases("inactive", "active"),
    transition("inactive", "active", ~ x),
    dynamics("inactive", y ~ 1),
    dynamics("active", y ~ x)
  )
  dat <- sim_phaseR(n_units = 30, n_times = 4, seed = 1)
  serial <- fit_phaseR(model, dat, chains = 2, iter = 100, cores = 1, seed = 3)
  parallel <- fit_phaseR(model, dat, chains = 2, iter = 100, cores = 2,
                         seed = 3)
  expect_identical(parallel$draws, serial$draws)
  expect_identical(parallel$diagnostics, serial$diagnostics)
})

test_that("an error in a parallel process reaches the caller", {
  skip_if_not_installed_build()
  expect_error(
    phaseR:::parallel_lapply(list("a", "b"), phaseR:::resolve_seed, cores = 2),
    "seed"
  )
})
