#' HMC backend for phase models
#'
#' Runs the No-U-Turn sampler on the log posterior of the model, one chain
#' after another or, with `cores > 1`, several at a time through
#' [parallel_lapply()]. A chain's draws depend on `seed` and its index only,
#' so they are the same however the chains are run.
#'
#' @param stan_data Prepared data list
#' @param chains Number of chains
#' @param iter Iterations per chain
#' @param warmup Warmup iterations
#' @param cores Number of cores
#' @param seed Integer seed; chain `c` samples from the stream seeded by
#'   `(seed, c)`, which also perturbs its initial values. The initial values
#'   are the data-informed starting points of [initial_values()], drawn with
#'   `seed`.
#' @param adapt_delta Target average acceptance statistic of the step-size
#'   adaptation, in (0, 1)
#' @param max_treedepth Maximum tree depth; a transition takes at most
#'   `2^max_treedepth - 1` leapfrog steps
#' @param ... Unused
#'
#' @return Raw fit object
#' @keywords internal
#'
fit_hmc <- function(stan_data, chains, iter, warmup, cores, seed,
                    adapt_delta = 0.8, max_treedepth = 10L, ...) {

  target <- posterior_target(stan_data)
  inits <- with_seed(seed, initial_values(target, chains))
  chain_list <- parallel_lapply(
    seq_len(chains), run_nuts_chain, cores = cores,
    target = target, inits = inits, iter = iter, warmup = warmup, seed = seed,
    adapt_delta = adapt_delta, max_treedepth = max_treedepth
  )

  all_draws <- do.call(rbind, lapply(chain_list, function(x) x$draws))
  colnames(all_draws) <- stan_data$param_names

  list(
    draws = all_draws,
    chain_id = rep(seq_len(chains), each = iter - warmup),
    diagnostics = combine_diagnostics(chain_list, max_treedepth),
    n_params = stan_data$n_params,
    param_names = stan_data$param_names,
    k_phases = stan_data$k_phases
  )
}


#' Run one NUTS chain
#'
#' @param chain Index of the chain
#' @param target Model description from [posterior_target()]
#' @param inits List of initial parameter vectors, one per chain
#' @param iter,warmup,seed,adapt_delta,max_treedepth As in [fit_hmc()]
#' @return The result of `phaseR_nuts_sampler()` for the chain
#' @keywords internal
run_nuts_chain <- function(chain, target, inits, iter, warmup, seed,
                           adapt_delta, max_treedepth) {
  phaseR_nuts_sampler(
    target = target,
    init = inits[[chain]],
    n_iter = as.integer(iter),
    n_warmup = as.integer(warmup),
    seed = as.integer(seed),
    chain = as.integer(chain),
    adapt_delta = as.numeric(adapt_delta),
    max_treedepth = as.integer(max_treedepth)
  )
}


#' Apply a function to a list, on several cores if asked
#'
#' With one core (or one element) this is `lapply()`. Otherwise the elements
#' are spread over `min(cores, length(x))` processes: forked ones where the
#' platform can fork, and on Windows, which cannot, the workers of a socket
#' cluster. A socket worker is a fresh R session that sees the library paths
#' of the calling session; `fun` must be a function of an installed package,
#' whose namespace the worker loads. An error in any element is raised in the
#' calling session.
#'
#' @param x Vector or list
#' @param fun Function of an element of `x` and `...`
#' @param cores Number of processes
#' @param ... Further arguments of `fun`
#' @return List of the results, in the order of `x`
#' @keywords internal
parallel_lapply <- function(x, fun, cores = 1L, ...) {
  if (!is.numeric(cores) || length(cores) != 1L || is.na(cores) || cores < 1) {
    stop("`cores` must be a positive integer.", call. = FALSE)
  }
  cores <- min(as.integer(cores), length(x))
  if (cores <= 1L) {
    return(lapply(x, fun, ...))
  }

  if (.Platform$OS.type == "windows") {
    cluster <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cluster))
    # By name: the closure `.libPaths` would be copied with its own state
    parallel::clusterCall(cluster, ".libPaths", .libPaths())
    return(parallel::clusterApply(cluster, x, fun, ...))
  }

  out <- parallel::mclapply(x, fun, ..., mc.cores = cores)
  failed <- vapply(out, function(r) is.null(r) || inherits(r, "try-error"),
                   logical(1))
  if (any(failed)) {
    first <- out[[which(failed)[1]]]
    reason <- if (inherits(first, "try-error")) {
      paste0(": ", conditionMessage(attr(first, "condition")))
    } else {
      "."
    }
    stop("A parallel process failed", reason, call. = FALSE)
  }
  out
}


#' Combine diagnostics from multiple chains
#'
#' @param chain_list List of per-chain results of `phaseR_nuts_sampler()`
#' @param max_treedepth Maximum tree depth the chains ran with
#' @return List with the post-warmup number of divergent transitions, the
#'   number of transitions that hit `max_treedepth`, the mean acceptance
#'   statistic, and per chain the step size, mean number of leapfrog steps,
#'   E-BFMI and adapted inverse metric
#' @keywords internal
combine_diagnostics <- function(chain_list, max_treedepth) {
  ebfmi <- function(energy) {
    sum(diff(energy)^2) / sum((energy - mean(energy))^2)
  }
  list(
    n_divergent = sum(vapply(chain_list, function(x) x$n_divergent, integer(1))),
    n_max_treedepth = sum(vapply(chain_list, function(x) {
      sum(x$treedepth >= max_treedepth)
    }, integer(1))),
    mean_accept_prob = mean(vapply(chain_list, function(x) x$accept_prob, numeric(1))),
    step_sizes = vapply(chain_list, function(x) x$step_size, numeric(1)),
    mean_leapfrog = vapply(chain_list, function(x) mean(x$n_leapfrog), numeric(1)),
    ebfmi = vapply(chain_list, function(x) ebfmi(x$energy), numeric(1)),
    inv_metric = lapply(chain_list, function(x) x$inv_metric)
  )
}
