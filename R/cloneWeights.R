#' Per-clone shape weights and amplitude
#'
#' Shape and size are deliberately separate. `beta` says what a clone's
#' trajectory looks like and sums to one; `scale` says how big it is. The
#' published method multiplies a simplex vector by a free per-clone scale
#' and reports the product, so its weights are neither a shape nor a size.
#'
#' @section Intervals:
#' `intervals = TRUE` adds a standard error and an interval for every
#' weight and for the amplitude, from the conditional covariance of the
#' clone's random effects given the shared parameters. The weight
#' interval is built on the logit scale and the amplitude interval on the
#' log scale, so neither can leave the range its quantity lives in.
#'
#' These are conditional on the basis, the dispersion and the priors
#' being known, and they are a Gaussian approximation to a conditional
#' that is skewed. Both limitations are real and are set out in full
#' under `.cloneWeightIntervals()`.
#'
#' What they require is that each clone's reported estimate be a
#' conditional mode *given* those shared parameters, which is checked and
#' refused if it fails. That is **not** the same as the outer optimizer
#' having converged, and the distinction matters: the inner solve finds
#' each clone's mode separately, so a fit whose shared parameters the
#' optimizer never settled still has well defined per-clone intervals.
#' They are then correct statements about parameters you have other
#' reasons to distrust, and they will be wide, which is itself the
#' reading.
#'
#' Only the `sterna` engine has them. The published method reports point
#' estimates and has no uncertainty to report.
#'
#' @param x A [SternaFit-class].
#' @param intervals Add standard errors and intervals. See above.
#' @param level Interval level, used only when `intervals = TRUE`.
#' @param export.table Return a `data.frame` carrying `method_version`
#'   instead of a matrix.
#' @return A clone by `K` matrix with a `scale` attribute, or a
#'   `data.frame` with one row per clone. With `intervals = TRUE` the
#'   matrix carries `se`, `lower` and `upper` attributes and the
#'   data.frame gains a `.se`, `.lower` and `.upper` column per
#'   component.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(cloneWeights(fit, export.table = TRUE))
#' @export
cloneWeights <- function(x,
                         intervals = FALSE,
                         level = 0.95,
                         export.table = FALSE) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  if (length(intervals) != 1L || !is.logical(intervals) || is.na(intervals)) {
    cli::cli_abort("{.arg intervals} must be TRUE or FALSE.")
  }
  ci <- if (intervals) .cloneWeightIntervals(x, level) else NULL

  if (!export.table) {
    b <- x@beta
    attr(b, "scale") <- x@scale
    if (!is.null(ci)) {
      attr(b, "se") <- ci$se
      attr(b, "lower") <- ci$lower
      attr(b, "upper") <- ci$upper
      attr(b, "scale.se") <- ci$scale.se
      attr(b, "scale.lower") <- ci$scale.lower
      attr(b, "scale.upper") <- ci$scale.upper
      attr(b, "level") <- level
    }
    return(b)
  }
  out <- data.frame(clone = rownames(x@beta), stringsAsFactors = FALSE)
  if (is.null(ci)) {
    out <- cbind(out, as.data.frame(x@beta))
    out$scale <- as.vector(x@scale)
  } else {
    ## Each component's four numbers kept together, so a reader scanning a
    ## row sees an estimate beside its own interval rather than four
    ## blocks to line up by eye.
    for (k in seq_len(ncol(x@beta))) {
      nm <- colnames(x@beta)[k]
      out[[nm]] <- x@beta[, k]
      out[[paste0(nm, ".se")]] <- ci$se[, k]
      out[[paste0(nm, ".lower")]] <- ci$lower[, k]
      out[[paste0(nm, ".upper")]] <- ci$upper[, k]
    }
    out$scale <- as.vector(x@scale)
    out$scale.se <- ci$scale.se
    out$scale.lower <- ci$scale.lower
    out$scale.upper <- ci$scale.upper
  }
  rownames(out) <- NULL
  .stamp(out, if (is.null(ci)) .fitVersion(x) else "interval.laplace")
}
