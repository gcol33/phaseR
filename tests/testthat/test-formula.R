test_that("the fixed formula keeps terms that deparsed text would misread", {
  expect_equal(parse_formula_re(y ~ x - 1 + (1 | site))$fixed_formula,
               y ~ x - 1, ignore_formula_env = TRUE)
  expect_equal(parse_formula_re(y ~ (1 | site) + x)$fixed_formula, y ~ x,
               ignore_formula_env = TRUE)
  expect_equal(parse_formula_re(y ~ (1 | site) - 1 + x)$fixed_formula,
               y ~ -1 + x, ignore_formula_env = TRUE)
  expect_equal(parse_formula_re(~ (1 | site) + (1 | year))$fixed_formula, ~ 1,
               ignore_formula_env = TRUE)
  expect_equal(parse_formula_re(y ~ poly(x, 2) + (1 | site))$fixed_formula,
               y ~ poly(x, 2), ignore_formula_env = TRUE)
})

test_that("a logical `|` inside a function call is not a random effect", {
  parsed <- parse_formula_re(y ~ I(x > 0 | z > 0) + (1 | site))
  expect_equal(parsed$re_groups, "site")
  expect_equal(parsed$fixed_formula, y ~ I(x > 0 | z > 0),
               ignore_formula_env = TRUE)
  expect_false(parse_formula_re(y ~ I(x > 0 | z > 0))$has_re)
})

test_that("a formula longer than one deparsed line keeps all its terms", {
  f <- response_variable ~ covariate_one + covariate_two + covariate_three +
    covariate_four + covariate_five + covariate_six + (1 + covariate_one |
    grouping_factor_one) + (1 | grouping_factor_two / grouping_factor_three)
  parsed <- parse_formula_re(f)
  expect_equal(parsed$re_groups,
               c("grouping_factor_one", "grouping_factor_two",
                 "grouping_factor_two:grouping_factor_three"))
  expect_equal(attr(terms(parsed$fixed_formula), "term.labels"),
               paste0("covariate_", c("one", "two", "three", "four", "five",
                                      "six")))
})

test_that("the fixed formula is evaluated where the formula was written", {
  make <- function() {
    scale <- 10
    parse_formula_re(y ~ I(x * scale) + (1 | site))$fixed_formula
  }
  X <- model.matrix(make(), data.frame(y = 0, x = 1:3))
  expect_equal(unname(X[, 2]), c(10, 20, 30))
})

test_that("random-effect terms read intercepts, slopes and groupings from the tree", {
  term <- function(f) parse_formula_re(f)$re_terms[[1]]
  expect_equal(term(~ (x - 1 | site))$type, "slope")
  expect_equal(term(~ (-1 + x | site))$type, "slope")
  expect_equal(term(~ (1 + x + z || site))$slope_vars, c("x", "z"))
  expect_false(term(~ (1 + x || site))$correlated)
  expect_error(parse_formula_re(~ (1 + log(x) | site)),
               "Invalid random effect term.*log\\(x\\)")
  expect_error(parse_formula_re(~ (0 | site)), "neither an intercept nor a slope")
  expect_error(parse_formula_re(~ (1 | site + plot)), "grouping is a variable")
})

test_that("an interaction grouping is built from its factors", {
  dat <- sim_phaseR(n_units = 12, n_times = 3, seed = 1)
  dat$site <- dat$id %% 3
  dat$plot <- dat$id %% 2
  model <- phase_model(
    phases("a", "b"),
    transition("a", "b", ~ 1),
    dynamics("a", y ~ 1 + (1 | site:plot)),
    dynamics("b", y ~ x)
  )
  stan_data <- prepare_stan_data(model, dat)
  expect_equal(stan_data$re_dyn[[1]]$re_list[["site:plot"]]$n_groups, 6L)
})
