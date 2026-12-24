#' Specify phase-specific dynamics
#'
#' The response is the outcome itself, never its change: a formula is refused
#' if it calls `diff()` or `Diff()`, or if its response is a difference
#' (`y - y_before ~ x`) or uses a variable whose name contains "delta".
#' Covariates are free of these limits (`y ~ x - 1`, `y ~ delta_t`).
#'
#' @param phase Character name of the phase
#' @param formula A two-sided formula specifying the outcome model
#'   (e.g., `y ~ x1 + x2`). All phases of a model share the response. For
#'   binomial counts with several trials per observation the response is
#'   `cbind(successes, failures)`, as in [stats::glm()].
#' @param family A family object (e.g., `gaussian()`, `poisson()`).
#'   Default is `gaussian()`. `poisson()` needs non-negative whole numbers,
#'   `binomial()` a 0/1 response or `cbind(successes, failures)`.
#'
#' @return A `phase_dynamics` object
#' @export
#'
#' @examples
#' # Gaussian outcome
#' dynamics("active", y ~ treatment + time)
#'
#' # Poisson outcome
#' dynamics("infected", cases ~ age + region, family = poisson())
#'
#' # Binomial outcome with several trials per observation
#' dynamics("infected", cbind(positive, tested - positive) ~ age,
#'          family = binomial())
#'
dynamics <- function(phase, formula, family = gaussian()) {

  if (!is.character(phase) || length(phase) != 1) {
    stop("`phase` must be a single character string", call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a formula", call. = FALSE)
  }
  if (length(formula) != 3) {
    stop("Dynamics formula must be two-sided (response ~ predictors)", call. = FALSE)
  }

  if (models_change(formula)) {
    stop("Dynamics formula cannot contain difference/delta terms. ",
         "phaseR models outcomes, not changes.", call. = FALSE)
  }

  structure(
    list(
      phase = phase,
      formula = formula,
      family = family,
      response = all.vars(formula[[2]])
    ),
    class = "phase_dynamics"
  )
}



#' Whether a dynamics formula models a change of the outcome
#'
#' @param formula A two-sided formula
#' @return `TRUE` if the formula calls `diff()` or `Diff()` anywhere, or if
#'   its response contains a subtraction or a variable whose name contains
#'   "delta". The failures of a `cbind(successes, failures)` response may be
#'   a subtraction (`total - successes`).
#' @keywords internal
models_change <- function(formula) {
  any_call <- function(expr, is_match) {
    if (!is.call(expr)) return(FALSE)
    is_match(expr) ||
      any(vapply(as.list(expr), any_call, logical(1), is_match = is_match))
  }
  is_diff <- function(call) {
    is.name(call[[1]]) && as.character(call[[1]]) %in% c("diff", "Diff")
  }
  is_subtraction <- function(call) {
    identical(call[[1]], quote(`-`)) && length(call) == 3L
  }
  response <- formula[[2]]
  outcome <- response
  if (is.call(response) && identical(response[[1]], quote(cbind)) &&
      length(response) == 3L) {
    outcome <- response[[2]]
  }
  any_call(formula, is_diff) || any_call(outcome, is_subtraction) ||
    any(grepl("delta|Delta", all.vars(response)))
}

#' @export
print.phase_dynamics <- function(x, ...) {
  cat(sprintf("Dynamics for phase '%s':\n", x$phase))
  cat(sprintf("  Formula: %s\n", deparse(x$formula)))
  cat(sprintf("  Family: %s\n", x$family$family))
  invisible(x)
}
