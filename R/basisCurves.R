#' Evaluate the shared basis anywhere in the fitted range
#'
#' The basis is a function of continuous time, so it can be evaluated at
#' times no sample was taken at. It cannot be evaluated outside the fitted
#' range, where a P-spline design stops being a partition of unity and the
#' components stop being bounded.
#'
#' @param x A [SternaFit-class].
#' @param times Times at which to evaluate, or `NULL` for an even grid.
#' @param n Length of that grid when `times` is `NULL`.
#' @param export.table Return a long `data.frame` carrying
#'   `method_version` instead of a matrix.
#' @return A `length(times)` by `K` matrix with a `times` attribute, or a
#'   long `data.frame`.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' head(basisCurves(fit, times = c(0, 90, 180)))
#' @export
basisCurves <- function(x,
                        times = NULL,
                        n = 200L,
                        export.table = FALSE) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  spec <- x@basisSpec
  if (identical(spec$type, "tabulated")) {
    if (is.null(times)) times <- spec$times
    if (any(times < min(spec$times)) || any(times > max(spec$times))) {
      cli::cli_abort(c(
        "{sum(times < min(spec$times) | times > max(spec$times))} time{?s}
         fall{?s/} outside the tabulated grid.",
        x = "The grid covers {.val {signif(range(spec$times), 6)}}."
      ))
    }
    b <- vapply(seq_len(nrow(x@basisPar)), function(k) {
      approx(spec$times, x@basisPar[k, ], xout = times)$y
    }, numeric(length(times)))
    b <- matrix(b, nrow = length(times))
  } else if (identical(spec$type, "decomptcr")) {
    if (is.null(times)) times <- seq_len(spec$n.time) - 1L
    b <- .evalDecomptcrBasis(spec, x@basisPar, times)
  } else {
    spec <- structure(spec, class = "sternaBasisSpec")
    if (is.null(times)) {
      times <- seq(spec$raw.range[1L], spec$raw.range[2L],
                   length.out = .oneCount(n, "n"))
    }
    b <- .evalBasis(spec, x@basisPar, times)
  }
  colnames(b) <- rownames(x@basisPar)
  if (!export.table) {
    attr(b, "times") <- times
    return(b)
  }
  out <- data.frame(
    time = rep(times, times = ncol(b)),
    component = rep(colnames(b), each = length(times)),
    value = as.vector(b),
    stringsAsFactors = FALSE
  )
  .stamp(out, .fitVersion(x))
}
