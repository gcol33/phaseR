#' Parse formula for random effects
#'
#' Reads the random-effect terms from the parse tree of the formula.
#' Supports:
#' - `y ~ x + (1|site)` - random intercept
#' - `y ~ x + (1 + x|site)` - correlated random intercept and slope
#' - `y ~ x + (1 + x||site)` - uncorrelated random intercept and slope
#' - `y ~ x + (0 + x|site)` or `(x|site)` - random slope only
#' - `y ~ x + (1|site/plot)` - nested random effects (expands to (1|site) + (1|site:plot))
#' - `y ~ x + (1|site:plot)` - one effect per combination of the two factors
#'
#' A term is a `|` or `||` call that is itself a term of the formula, in
#' parentheses or not; a `|` inside a function call, as in `I(a | b)`, is
#' the logical operator.
#'
#' @param formula A formula potentially containing random effect terms
#'
#' @return A list with:
#'   - `fixed_formula`: Formula without RE terms, in the environment of
#'     `formula`
#'   - `has_re`: Logical, TRUE if any RE terms found
#'   - `re_terms`: List of RE specifications (one per term)
#'   - `n_re_terms`: Number of RE terms
#'   - `re_groups`: Character vector of group names (for backward compat)
#'   - `has_slopes`: Logical, TRUE if any RE term has slopes
#'   - `has_nested`: Logical, TRUE if nested RE terms were expanded
#'   - `nested_interactions`: Character vector of interaction terms to create
#'
#' @keywords internal
#'
parse_formula_re <- function(formula) {

  rhs <- length(formula)
  bars <- find_re_bars(formula[[rhs]])

  if (length(bars) == 0) {
    return(list(
      fixed_formula = formula,
      has_re = FALSE,
      re_terms = list(),
      n_re_terms = 0L,
      re_groups = character(0),
      has_slopes = FALSE,
      has_nested = FALSE,
      nested_interactions = character(0)
    ))
  }

  parsed <- unlist(lapply(bars, parse_re_term), recursive = FALSE)
  group_names <- vapply(parsed, function(term) term$group, character(1))
  repeated <- group_names[duplicated(group_names)]
  if (length(repeated) > 0) {
    stop(sprintf(paste0("Several random-effect terms share the grouping ",
                        "factor '%s'. Combine them into one term, e.g. ",
                        "(1 + x || %s) for uncorrelated effects."),
                 repeated[1], repeated[1]), call. = FALSE)
  }
  re_terms <- lapply(seq_along(parsed), function(i) {
    c(parsed[[i]], list(term_idx = i))
  })
  names(re_terms) <- group_names

  fixed <- drop_re_bars(formula[[rhs]])
  fixed_formula <- formula
  fixed_formula[[rhs]] <- if (is.null(fixed)) 1 else fixed

  list(
    fixed_formula = fixed_formula,
    has_re = TRUE,
    re_terms = re_terms,
    n_re_terms = length(re_terms),
    re_groups = group_names,
    has_slopes = any(vapply(re_terms, function(term) term$type != "intercept",
                            logical(1))),
    has_nested = length(parsed) > length(bars),
    nested_interactions = unique(grep(":", group_names, fixed = TRUE,
                                      value = TRUE))
  )
}


#' Whether an expression is a call to one of the named functions
#'
#' @param expr A language object
#' @param names Character vector of function names
#' @return `TRUE` or `FALSE`
#' @keywords internal
is_call_to <- function(expr, names) {
  is.call(expr) && is.name(expr[[1]]) && as.character(expr[[1]]) %in% names
}


#' Text of an expression
#'
#' @param expr A language object
#' @return A single string
#' @keywords internal
expr_label <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}


#' Random-effect terms of a formula's right-hand side
#'
#' Walks the sums, differences and parentheses of the expression and
#' collects its `|` and `||` calls.
#'
#' @param expr Right-hand side of a formula
#' @return List of `|` and `||` calls, in the order of the formula
#' @keywords internal
find_re_bars <- function(expr) {
  if (is_call_to(expr, c("|", "||"))) return(list(expr))
  if (is_call_to(expr, c("+", "-", "("))) {
    return(unlist(lapply(as.list(expr)[-1], find_re_bars), recursive = FALSE))
  }
  list()
}


#' Remove the random-effect terms from a formula's right-hand side
#'
#' @param expr Right-hand side of a formula
#' @return The expression without its `|` and `||` terms, or `NULL` if
#'   nothing else is left
#' @keywords internal
drop_re_bars <- function(expr) {
  if (is_call_to(expr, c("|", "||"))) return(NULL)
  if (is_call_to(expr, "(")) {
    inner <- drop_re_bars(expr[[2]])
    return(if (is.null(inner)) NULL else call("(", inner))
  }
  if (!is_call_to(expr, c("+", "-"))) return(expr)

  args <- lapply(as.list(expr)[-1], drop_re_bars)
  kept <- !vapply(args, is.null, logical(1))
  if (!any(kept)) return(NULL)
  if (all(kept)) return(as.call(c(expr[[1]], args)))
  # One side of a sum or difference was a random-effect term: the other
  # side stays, negated if it was being subtracted
  if (length(args) == 2L && kept[2] && is_call_to(expr, "-")) {
    return(call("-", args[[2]]))
  }
  args[[which(kept)]]
}


#' Parse a random-effect term
#'
#' @param bar A call `effects | group` or `effects || group`. `effects` is a
#'   sum of `1` (intercept), `0` or `- 1` (no intercept) and variables
#'   (slopes); without a `1` there is no intercept. `group` is a variable,
#'   an interaction `a:b`, or a nesting `a/b`, which stands for the two
#'   groupings `a` and `a:b`.
#' @return List with one specification per grouping: `group`, `type`,
#'   `has_intercept`, `slope_vars`, `correlated` and `n_coefs`
#' @keywords internal
#'
parse_re_term <- function(bar) {

  invalid <- function(reason) {
    stop("Invalid random effect term (", expr_label(bar), "): ", reason,
         call. = FALSE)
  }

  has_intercept <- FALSE
  no_intercept <- FALSE
  slope_vars <- character(0)
  read_effects <- function(expr, negated = FALSE) {
    if (is_call_to(expr, "(")) return(read_effects(expr[[2]], negated))
    if (is_call_to(expr, "+") && length(expr) == 3L) {
      read_effects(expr[[2]], negated)
      return(read_effects(expr[[3]], negated))
    }
    if (is_call_to(expr, "-")) {
      if (length(expr) == 3L) read_effects(expr[[2]], negated)
      return(read_effects(expr[[length(expr)]], !negated))
    }
    if (is.numeric(expr) && expr %in% c(0, 1)) {
      if (xor(expr == 1, negated)) {
        has_intercept <<- TRUE
      } else {
        no_intercept <<- TRUE
      }
    } else if (is.name(expr) && !negated) {
      slope_vars <<- c(slope_vars, as.character(expr))
    } else {
      invalid(paste0("the effects are 1, 0 and variables of the data, not `",
                     expr_label(expr), "`"))
    }
  }
  read_effects(bar[[2]])
  has_intercept <- has_intercept && !no_intercept
  slope_vars <- unique(slope_vars)

  type <- if (has_intercept && length(slope_vars) == 0) {
    "intercept"
  } else if (has_intercept) {
    "intercept_slope"
  } else if (length(slope_vars) > 0) {
    "slope"
  } else {
    invalid("it has neither an intercept nor a slope")
  }

  lapply(re_group_names(bar[[3]], invalid), function(group) {
    list(
      group = group,
      type = type,
      has_intercept = has_intercept,
      slope_vars = slope_vars,
      correlated = is_call_to(bar, "|"),
      n_coefs = as.integer(has_intercept) + length(slope_vars)
    )
  })
}


#' Grouping factors of a random-effect term
#'
#' @param group Right-hand side of a random-effect term: a variable, an
#'   interaction `a:b`, or a nesting `a/b/...`
#' @param invalid Function that stops with a reason
#' @return Character vector of grouping names: the variables of an
#'   interaction joined by ":", and for `a/b/c` the cumulative interactions
#'   `a`, `a:b` and `a:b:c`
#' @keywords internal
re_group_names <- function(group, invalid) {
  if (is_call_to(group, "(")) return(re_group_names(group[[2]], invalid))
  if (is_call_to(group, "/") && length(group) == 3L) {
    outer <- re_group_names(group[[2]], invalid)
    inner <- re_group_names(group[[3]], invalid)
    if (length(inner) != 1L) {
      invalid("nest groupings from the left, as in a/b/c")
    }
    return(c(outer, paste(outer[length(outer)], inner, sep = ":")))
  }
  if (is_call_to(group, ":") && length(group) == 3L) {
    parts <- c(re_group_names(group[[2]], invalid),
               re_group_names(group[[3]], invalid))
    if (length(parts) != 2L) invalid("`/` cannot follow `:` in a grouping")
    return(paste(parts, collapse = ":"))
  }
  if (is.name(group)) return(as.character(group))
  invalid(paste0("the grouping is a variable, a:b or a/b, not `",
                 expr_label(group), "`"))
}


#' Build random effect index structure
#'
#' @param data Data frame
#' @param group_var Name of grouping variable
#'
#' @return List with group indices and counts
#' @keywords internal
#'
build_re_index <- function(data, group_var) {

  if (!group_var %in% names(data)) {
    stop(sprintf("Grouping variable '%s' not found in data", group_var),
         call. = FALSE)
  }

  groups <- as.factor(data[[group_var]])
  group_idx <- as.integer(groups)
  n_groups <- nlevels(groups)
  group_levels <- levels(groups)

  list(
    idx = group_idx,
    n_groups = n_groups,
    levels = group_levels
  )
}


#' Build multiple random effect structures
#'
#' @param data Data frame
#' @param re_terms List of RE term specifications from parse_formula_re()
#'
#' @return List with:
#'   - `n_re_terms`: Number of RE terms
#'   - `re_list`: List of RE structures (one per term)
#'   - `total_re_params`: Total number of RE parameters
#'   - `has_slopes`: Whether any term has slopes
#'
#' @keywords internal
#'
build_multi_re <- function(data, re_terms) {

  if (length(re_terms) == 0) {
    return(list(
      n_re_terms = 0L,
      re_list = list(),
      total_re_params = 0L,
      has_slopes = FALSE
    ))
  }

  has_slopes <- FALSE
  re_list <- lapply(re_terms, function(term) {
    re_info <- build_re_index(data, term$group)
    re_info$group_var <- term$group
    re_info$type <- term$type
    re_info$has_intercept <- term$has_intercept
    re_info$slope_vars <- term$slope_vars
    re_info$correlated <- term$correlated
    re_info$n_coefs <- term$n_coefs

    # Build Z matrix if there are slopes
    if (term$type != "intercept") {
      has_slopes <<- TRUE
      re_info$Z <- build_re_z_matrix(data, term)
    } else {
      re_info$Z <- NULL
    }

    re_info
  })
  names(re_list) <- names(re_terms)

  # Calculate total RE parameters
  # For each term:
  #   - n_groups * n_coefs raw RE values
  #   - Variance params: correlated uses Cholesky (n_coefs*(n_coefs+1)/2)
  #                      uncorrelated uses diagonal (n_coefs)
  total_re_params <- sum(vapply(re_list, function(x) {
    n_raw <- x$n_groups * x$n_coefs
    if (x$n_coefs == 1) {
      # Just intercept: 1 log_sigma
      n_var <- 1L
    } else if (x$correlated) {
      # Correlated: Cholesky lower triangle
      n_var <- x$n_coefs * (x$n_coefs + 1L) / 2L
    } else {
      # Uncorrelated: diagonal variances
      n_var <- x$n_coefs
    }
    as.integer(n_raw + n_var)
  }, integer(1)))

  list(
    n_re_terms = length(re_list),
    re_list = re_list,
    total_re_params = total_re_params,
    has_slopes = has_slopes
  )
}


#' Build Z matrix (RE design matrix) for a term with slopes
#'
#' @param data Data frame
#' @param term RE term specification
#'
#' @return Matrix with n_obs rows and n_coefs columns
#' @keywords internal
#'
build_re_z_matrix <- function(data, term) {

  n_obs <- nrow(data)
  n_coefs <- term$n_coefs

  Z <- matrix(0, nrow = n_obs, ncol = n_coefs)
  col_idx <- 1

  # Intercept column (all 1s)
  if (term$has_intercept) {
    Z[, col_idx] <- 1
    col_idx <- col_idx + 1
  }

  # Slope columns
  for (var in term$slope_vars) {
    if (!var %in% names(data)) {
      stop(sprintf("Slope variable '%s' not found in data", var), call. = FALSE)
    }
    Z[, col_idx] <- data[[var]]
    col_idx <- col_idx + 1
  }

  Z
}
