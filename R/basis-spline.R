#' @importFrom splines splineDesign
NULL

## ---------------------------------------------------------------------------
## The P-spline basis.
##
## Every component is b_k(t) = B(t) gamma_k with gamma_k >= 0, where B is a
## P-spline design built exactly as mgcv builds one. That design is a
## partition of unity: non-negative, rows summing to exactly 1, four
## non-zeros per row at the default degree. Three consequences, each of
## which removes a piece of machinery a neural basis needs.
##
##   1. b_k(t) is automatically non-negative, so there is no sigmoid.
##   2. b_k(t) <= max_p gamma_kp, so it is bounded without renormalization.
##   3. Nothing in the evaluation branches on the data, so the whole thing
##      can be taped once.
## ---------------------------------------------------------------------------

#' Specify a P-spline basis over a time range
#'
#' Places knots the way `mgcv::smoothCon(s(x, bs = "ps"))` places them:
#' `spline.dim - degree + 1` equally spaced knots spanning the range padded
#' by `pad` of its width at each end, then `degree` further knots of the
#' same spacing beyond each boundary.
#'
#' @param range Numeric length 2, the observed time range.
#' @param spline.dim Number of B-spline coefficients per component.
#' @param degree B-spline degree. 3 is cubic and matches `mgcv`'s default
#'   `m = c(2, 2)`.
#' @param penalty.order Order of the difference penalty.
#' @param pad Fraction of the range width added at each end before knots
#'   are placed, matching `mgcv`'s 0.001.
#' @return A list of class `sternaBasisSpec`, holding everything needed to
#'   rebuild the design: `knots`, `degree`, `spline.dim`, `penalty.order`,
#'   the padded `range` over which the basis is a partition of unity, and
#'   the unpadded `raw.range`.
#' @keywords internal
.psplineSpec <- function(range, spline.dim, degree = 3L, penalty.order = 2L,
                         pad = 0.001) {
  if (length(range) != 2L || !is.numeric(range) || anyNA(range) ||
      any(!is.finite(range)) || range[2L] <= range[1L]) {
    cli::cli_abort(c(
      "{.arg range} must be two finite increasing numbers.",
      x = "Got {.val {range}}."
    ))
  }
  spline.dim <- as.integer(spline.dim)
  degree <- as.integer(degree)
  penalty.order <- as.integer(penalty.order)

  if (spline.dim < degree + 1L) {
    cli::cli_abort(c(
      "{.arg spline.dim} must be at least {.val {degree + 1L}} for degree {degree}.",
      x = "Got {.val {spline.dim}}.",
      i = "A B-spline basis of degree {degree} needs at least {degree + 1L} coefficients."
    ))
  }
  if (penalty.order >= spline.dim) {
    cli::cli_abort(c(
      "{.arg penalty.order} must be less than {.arg spline.dim}.",
      x = "Got order {.val {penalty.order}} with {.val {spline.dim}} coefficients.",
      i = "A difference of order {penalty.order} needs more than {penalty.order} values."
    ))
  }

  width <- range[2L] - range[1L]
  lo <- range[1L] - width * pad
  hi <- range[2L] + width * pad
  nk <- spline.dim - degree + 1L
  dx <- (hi - lo) / (nk - 1L)
  knots <- seq(lo - dx * degree, hi + dx * degree,
               length.out = nk + 2L * degree)

  structure(
    list(
      type          = "pspline",
      knots         = knots,
      degree        = degree,
      spline.dim    = spline.dim,
      penalty.order = penalty.order,
      range         = c(lo, hi),
      raw.range     = c(range[1L], range[2L]),
      pad           = pad
    ),
    class = "sternaBasisSpec"
  )
}

#' Evaluate a basis specification at given times
#'
#' @param spec A `sternaBasisSpec` from [.psplineSpec()].
#' @param t Numeric times.
#' @return A `length(t)` by `spec$spline.dim` matrix.
#' @keywords internal
.basisDesign <- function(spec, t) {
  if (!inherits(spec, "sternaBasisSpec")) {
    cli::cli_abort("{.arg spec} must come from {.fn .psplineSpec}.")
  }
  if (!is.numeric(t) || anyNA(t) || any(!is.finite(t))) {
    cli::cli_abort("{.arg t} must be finite and numeric.")
  }
  out <- t < spec$range[1L] - 1e-8 | t > spec$range[2L] + 1e-8
  if (any(out)) {
    cli::cli_abort(c(
      "{sum(out)} time{?s} fall{?s/} outside the basis range.",
      x = "Range is {.val {signif(spec$range, 6)}}; saw {.val {signif(range(t[out]), 6)}}.",
      i = "The basis is a partition of unity only inside its range."
    ))
  }
  tc <- pmin(pmax(t, spec$range[1L]), spec$range[2L])
  splines::splineDesign(spec$knots, tc, ord = spec$degree + 1L,
                        outer.ok = TRUE)
}

#' Difference-penalty matrix for a basis specification
#'
#' Returns the difference operator `D`, not `t(D) %*% D`. The objective
#' evaluates `sum((D %*% g)^2)`.
#'
#' @param spec A `sternaBasisSpec`.
#' @return A `spline.dim - penalty.order` by `spline.dim` matrix.
#' @keywords internal
.basisPenalty <- function(spec) {
  if (!inherits(spec, "sternaBasisSpec")) {
    cli::cli_abort("{.arg spec} must come from {.fn .psplineSpec}.")
  }
  diff(diag(spec$spline.dim), differences = spec$penalty.order)
}

#' Evaluate basis components from their coefficients
#'
#' @param spec A `sternaBasisSpec`.
#' @param basis.par A `K` by `spline.dim` matrix of log coefficients.
#' @param t Numeric times.
#' @return A `length(t)` by `K` matrix of non-negative values.
#' @keywords internal
.evalBasis <- function(spec, basis.par, t) {
  if (!is.matrix(basis.par) || ncol(basis.par) != spec$spline.dim) {
    cli::cli_abort(c(
      "{.arg basis.par} must be a matrix with {.val {spec$spline.dim}} columns.",
      x = "Got {.val {dim(basis.par)}}."
    ))
  }
  .basisDesign(spec, t) %*% t(exp(basis.par))
}

#' @export
print.sternaBasisSpec <- function(x, ...) {
  cli::cli_inform(c(
    "{.cls sternaBasisSpec} ({x$type})",
    "*" = "{x$spline.dim} coefficient{?s} per component, degree {x$degree}",
    "*" = "difference penalty of order {x$penalty.order}",
    "*" = "range {.val {signif(x$range, 6)}} (observed {.val {signif(x$raw.range, 6)}})"
  ))
  invisible(x)
}
