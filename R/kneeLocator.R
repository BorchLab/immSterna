#' @importFrom stats poly lm fitted
NULL

#' Relative extrema, matching `scipy.signal.argrelextrema`
#'
#' `order = 1` and `mode = "clip"`, so an endpoint is compared against itself
#' on the missing side and therefore only has to beat its one real neighbor.
#' The comparison is non-strict, so every point of a plateau counts as an
#' extremum, which is what `np.greater_equal` does and what the knee search
#' then relies on.
#'
#' @param v A numeric vector.
#' @param greater `TRUE` for maxima, `FALSE` for minima.
#' @return Integer indices.
#' @keywords internal
.relExtrema <- function(v, greater) {
  n <- length(v)
  i <- seq_len(n)
  plus <- v[pmin(i + 1L, n)]
  minus <- v[pmax(i - 1L, 1L)]
  which(if (greater) v >= plus & v >= minus else v <= plus & v <= minus)
}

#' Locate the elbow of a decreasing convex curve
#'
#' @param y Values, in the order they are plotted against `0, 1, ..., n-1`.
#'   The published caller sorts each basis column descending first.
#' @param S Sensitivity. Larger means a knee has to be more pronounced
#'   before it counts. The published value is 10.
#' @param polynomial.degree Degree of the smoothing fit. The published
#'   value is 4.
#'
#' @return The index of the knee, 1-based, or `NA_integer_` with a
#'   `reason` attribute when there is none.
#' @keywords internal
.kneeLocator <- function(y, S = 10, polynomial.degree = 4L) {
  if (!is.numeric(y) || anyNA(y) || any(!is.finite(y))) {
    cli::cli_abort("{.arg y} must be finite and numeric.")
  }
  n <- length(y)
  if (n <= polynomial.degree + 1L) {
    cli::cli_abort(c(
      "{.arg y} has {.val {n}} value{?s}, too few for a degree
       {polynomial.degree} fit.",
      i = "Need more than {.val {polynomial.degree + 1L}}."
    ))
  }
  x <- seq_len(n) - 1

  ## Step 1, a smooth line. Orthogonal polynomials rather than a raw Vandermonde
  smooth <- fitted(lm(y ~ poly(x, polynomial.degree)))

  none <- function(why) structure(NA_integer_, reason = why)
  span <- max(smooth) - min(smooth)
  if (span <= 1e-12 * max(abs(smooth), 1)) {
    return(none("the smoothed curve is constant"))
  }

  ## Steps 2 and 3, normalize and difference. The flip for a convex
  ## decreasing curve is `max(y) - y`, not a reversal.
  nrm <- function(a) (a - min(a)) / (max(a) - min(a))
  xn <- nrm(x)
  yn <- nrm(smooth)
  yn <- max(yn) - yn
  ydiff <- yn - xn
  if (diff(range(ydiff)) < 1e-10) {
    return(none("the difference curve is numerical noise"))
  }

  ## Steps 4 and 5, extrema and thresholds.
  mx <- .relExtrema(ydiff, TRUE)
  if (!length(mx)) return(none("the difference curve has no local maximum"))
  mn <- .relExtrema(ydiff, FALSE)
  Tmx <- ydiff[mx] - S * abs(mean(diff(xn)))

  ## Step 6, walk the difference curve.
  hit <- 0L
  threshold <- NA_real_
  at <- NA_integer_
  for (i in seq_len(n)) {
    if (i < mx[1L]) next
    if (i == n) break
    if (i %in% mx) {
      hit <- hit + 1L
      threshold <- Tmx[hit]
      at <- i
    }
    if (i %in% mn) threshold <- 0
    if (isTRUE(ydiff[i + 1L] < threshold)) return(at)
  }
  none("the difference curve never drops below its threshold")
}
