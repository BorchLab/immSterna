#' @importFrom stats median
#' @importFrom utils combn
NULL

#' Whether a component count gives back the same components on a refit
#'
#' Refits the same data from several seeds and reports how well the components
#' of one fit match the components of another. [selectK()] answers whether a
#' cohort needs `K` components; this answers whether the `K` it gets back mean
#' anything individually.
#'
#' @section What the numbers mean:
#' `correlation.median` is the median over seed pairs of the mean matched
#' correlation, and is the headline. `correlation.min` is the worst pair.
#' `worst.component` is the lowest single matched correlation anywhere,
#' which is the number to read before quoting one component: a high mean
#' with a low worst means most components are reproducible and one is not.
#'
#' Correlation is scale invariant, so a component reproduced up to a
#' constant factor counts as reproduced. That is deliberate. The overall
#' scale of a component is absorbed by the weights and is not a property
#' of the shape.
#'
#' @param x A [TrajectorySet-class] from [combineTrajectories()].
#' @param n.basis Component counts to assess.
#' @param lambda Penalty weight, the same for every fit.
#' @param seed Integer seed. Fit `j` uses `seed + j - 1`.
#' @param n.seed Refits per candidate, at least 2.
#' @param control Output of [sternaControl()], shared by every fit.
#' @return A `data.frame` with one row per candidate, carrying
#'   `correlation.median`, `correlation.min`, `worst.component`, the
#'   number of `pairs` compared, the fraction of fits that converged and
#'   the fraction whose weights collapsed.
#' @seealso [selectK()], [mergeBases()].
#' @examples
#' tr <- simulateTrajectories(n.group = 4, n.clone = 10, K = 2,
#'                            times = c(0, 30, 90, 180), ragged = FALSE,
#'                            seed = 1)
#' basisStability(tr, n.basis = 2, lambda = 0.1, seed = 1, n.seed = 2)
#' @export
basisStability <- function(x,
                           n.basis,
                           lambda,
                           seed,
                           n.seed = 20L,
                           control = NULL) {
  if (!is(x, "TrajectorySet")) {
    cli::cli_abort("{.arg x} must be a {.cls TrajectorySet}, not {.cls {class(x)}}.")
  }
  if (missing(lambda)) {
    cli::cli_abort(c(
      "{.arg lambda} has no default and must be supplied.",
      i = "A basis fitted at one penalty weight and a basis fitted at
           another are different estimates, so their agreement is not a
           property of the data."
    ))
  }
  if (missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} has no default and must be supplied.",
      i = "The seeds compared here are {.code seed + j - 1}, so the set of
           fits is reproducible only if the first one is named."
    ))
  }
  if (!is.numeric(n.basis) || !length(n.basis) || anyNA(n.basis) ||
      any(n.basis != round(n.basis)) || any(n.basis < 1)) {
    cli::cli_abort("{.arg n.basis} must be whole numbers of at least 1, not {.val {n.basis}}.")
  }
  n.basis <- sort(unique(as.integer(n.basis)))
  n.seed <- .oneCount(n.seed, "n.seed")
  if (n.seed < 2L) {
    cli::cli_abort(c(
      "{.arg n.seed} must be at least 2, not {.val {n.seed}}.",
      i = "Agreement is between fits, so one fit has nothing to agree with."
    ))
  }
  if (is.null(control)) control <- sternaControl()
  if (!inherits(control, "sternaControl")) {
    cli::cli_abort("{.arg control} must come from {.fn sternaControl}, not {.cls {class(control)}}.")
  }
  .needs("clue", "match components between two fits")

  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  spec <- .psplineSpec(range(tsamp), control$spline.dim, control$degree,
                       control$penalty.order)
  grid <- seq(spec$raw.range[1L], spec$raw.range[2L],
              length.out = control$grid.size)

  cli::cli_inform(c(
    i = "Refitting {.val {nrow(x)}} clone{?s} {.val {n.seed}} time{?s} at
         {.val {length(n.basis)}} candidate{?s}:
         {.val {length(n.basis) * n.seed}} fits."
  ))

  out <- do.call(rbind, lapply(n.basis, function(K) {
    fits <- lapply(seq_len(n.seed), function(j) {
      ## reason: a seed that lands on a singular inner Hessian cannot be
      ## compared, and dropping it with a count is more use than failing
      ## the whole assessment. How many were dropped is reported.
      tryCatch(.sternaShared(x, K, lambda, seed + j - 1L, control, spec),
               error = function(e) NULL)
    })
    got <- !vapply(fits, is.null, logical(1L))
    .basisStabilityRow(fits[got], K, spec, grid, n.seed, sum(!got))
  }))
  .stamp(out, "stability")
}

#' Pairwise agreement among the fits at one candidate
#'
#' @param fits Non-null elements of [.sternaShared()] output.
#' @param K Number of components.
#' @param spec Shared basis.
#' @param grid Times to compare the components on.
#' @param n.seed Seeds attempted.
#' @param n.drop Seeds that could not be fitted.
#' @return A one-row `data.frame`.
#' @keywords internal
.basisStabilityRow <- function(fits, K, spec, grid, n.seed, n.drop) {
  blank <- data.frame(
    n.basis = K, n.seed = n.seed, n.dropped = n.drop, pairs = 0L,
    correlation.median = NA_real_, correlation.min = NA_real_,
    worst.component = NA_real_, status.ok = NA_real_, collapsed = NA_real_)
  if (length(fits) < 2L) {
    cli::cli_warn(c(
      "Fewer than two fits at {.val {K}} component{?s} could be compared.",
      x = "{.val {n.drop}} of {.val {n.seed}} seed{?s} failed to fit.",
      i = "Stability at that candidate is not reported rather than
           reported from one fit."
    ))
    return(blank)
  }
  curves <- lapply(fits, function(f) {
    .evalBasis(spec, .centerRows(f$psi$log.gamma), grid)
  })
  pairs <- utils::combn(length(curves), 2L)
  per <- apply(pairs, 2L, function(p) {
    m <- .matchBases(curves[[p[1L]]], curves[[p[2L]]])
    c(mean = m$mean, min = m$min)
  })
  data.frame(
    n.basis = K, n.seed = n.seed, n.dropped = n.drop,
    pairs = ncol(pairs),
    correlation.median = stats::median(per["mean", ]),
    correlation.min = min(per["mean", ]),
    worst.component = min(per["min", ]),
    status.ok = mean(vapply(fits, function(f) f$opt$convergence == 0L,
                            logical(1L))),
    collapsed = mean(vapply(fits, function(f) f$collapse$collapsed,
                            logical(1L))))
}
