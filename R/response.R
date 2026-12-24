#' Response of a phase model
#'
#' All phases describe one outcome, so the dynamics of a model share their
#' response: an expression of the data such as `y` or `log(y)`, or, for
#' binomial counts with several trials per observation,
#' `cbind(successes, failures)` as in [stats::glm()].
#'
#' @param model A `phase_model`
#' @return List with `expr` (the response expression), `env` (the environment
#'   it is evaluated in after the data), `vars` (the variables it uses),
#'   `label` (its text) and `trials` (whether it is a `cbind()` of successes
#'   and failures)
#' @keywords internal
model_response_spec <- function(model) {
  lhs <- lapply(model$dynamics, function(d) d$formula[[2]])
  label <- vapply(lhs, expr_label, character(1))
  other <- which(!vapply(lhs, identical, logical(1), lhs[[1]]))
  if (length(other) > 0) {
    stop(sprintf(paste0("The phases of a model describe one outcome, but the ",
                        "dynamics of phase '%s' have the response `%s` and ",
                        "those of phase '%s' have `%s`."),
                 model$dynamics[[1]]$phase, label[1],
                 model$dynamics[[other[1]]]$phase, label[other[1]]),
         call. = FALSE)
  }

  expr <- lhs[[1]]
  trials <- is.call(expr) && identical(expr[[1]], quote(cbind))
  if (trials && length(expr) != 3L) {
    stop("A `cbind()` response has two columns: cbind(successes, failures).",
         call. = FALSE)
  }
  list(expr = expr, env = environment(model$dynamics[[1]]$formula),
       vars = all.vars(expr), label = label[1], trials = trials)
}


#' Evaluate the response of a phase model on data
#'
#' @param model A `phase_model`
#' @param data Data frame
#' @param required If `FALSE`, data without the response variables give a
#'   placeholder outcome of zeros (one trial each) instead of an error
#' @return List with `y` (the outcome; for a `cbind()` response the
#'   proportion of successes, zero where there are no trials), `n_trials`
#'   (trials per observation, one unless the response is a `cbind()`),
#'   `counts` (the successes and failures of a `cbind()` response, else
#'   `NULL`), `label` (the text of the response) and `has_response`
#' @keywords internal
model_response <- function(model, data, required = TRUE) {
  spec <- model_response_spec(model)
  n <- nrow(data)
  missing <- setdiff(spec$vars, names(data))
  if (length(missing) > 0) {
    if (required) {
      stop(sprintf("Response variable '%s' not found in data", missing[1]),
           call. = FALSE)
    }
    return(list(y = numeric(n), n_trials = rep(1L, n), counts = NULL,
                label = spec$label, has_response = FALSE))
  }

  value <- eval(spec$expr, data, spec$env)
  if (spec$trials) {
    if (!is.numeric(value) || !is.matrix(value) || nrow(value) != n) {
      stop(sprintf("Response `%s` must give two numeric columns.", spec$label),
           call. = FALSE)
    }
    total <- value[, 1] + value[, 2]
    y <- ifelse(!is.na(total) & total == 0, 0, value[, 1] / total)
    return(list(y = as.numeric(y), n_trials = total,
                counts = unname(value), label = spec$label,
                has_response = TRUE))
  }

  if (!(is.numeric(value) || is.logical(value)) || !is.null(dim(value)) ||
      length(value) != n) {
    stop(sprintf("Response `%s` must give one number per row of the data.",
                 spec$label), call. = FALSE)
  }
  list(y = as.numeric(value), n_trials = rep(1L, n), counts = NULL,
       label = spec$label, has_response = TRUE)
}


#' Check the response against the outcome family of every phase
#'
#' Count families need counts: the Poisson family non-negative whole numbers,
#' the binomial family 0 or 1, or whole numbers of successes and failures
#' from a `cbind()` response, which no other family reads. Missing values
#' are not judged.
#'
#' @param model A `phase_model`
#' @param response Evaluated response from [model_response()]
#' @return `TRUE`, invisibly; stops if the response does not fit a family
#' @keywords internal
validate_response_family <- function(model, response) {
  is_count <- function(x) all(x >= 0 & x == round(x), na.rm = TRUE)
  family <- vapply(model$dynamics, function(d) {
    if (is.null(d$family)) "gaussian" else d$family$family
  }, character(1))
  phase <- vapply(model$dynamics, function(d) d$phase, character(1))

  if (!is.null(response$counts)) {
    other <- c(phase[family != "binomial"],
               setdiff(model$phases$names, phase))
    if (length(other) > 0) {
      stop(sprintf(paste0("Response `%s` gives successes and failures, which ",
                          "the binomial family models: give phase '%s' ",
                          "dynamics with family = binomial()."),
                   response$label, other[1]), call. = FALSE)
    }
    if (!is_count(response$counts)) {
      stop(sprintf(paste0("Response `%s` must hold non-negative whole ",
                          "numbers of successes and failures."),
                   response$label), call. = FALSE)
    }
    return(invisible(TRUE))
  }

  y <- response$y
  for (i in seq_along(family)) {
    if (family[i] == "binomial" && !all(y %in% c(0, 1, NA))) {
      stop(sprintf(paste0("Dynamics of phase '%s' use the binomial family ",
                          "with one trial per observation: response variable ",
                          "'%s' must be 0 or 1. For several trials per ",
                          "observation use cbind(successes, failures) as the ",
                          "response."),
                   phase[i], response$label), call. = FALSE)
    }
    if (family[i] == "poisson" && !is_count(y)) {
      stop(sprintf(paste0("Dynamics of phase '%s' use the Poisson family: ",
                          "response variable '%s' must hold non-negative ",
                          "whole numbers."),
                   phase[i], response$label), call. = FALSE)
    }
  }
  invisible(TRUE)
}
