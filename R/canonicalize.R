## ---------------------------------------------------------------------------
## Canonicalization.
##
## The model mu_i(t) = s_i sum_k beta_ik b_k(t) with beta_i on the simplex
## has exactly one unidentified scalar: a common factor on every b_k,
## absorbed by every s_i. Per-component factors are not free, because
## beta_i is pinned to the simplex and cannot rescale a single column.
##
## So the fit leaves one scalar undetermined, and everything else is
## pinned. Rather than normalize inside the objective, which needs a
## running maximum and is exactly the thing RTMB cannot tape, the whole
## normalization happens here, afterwards, as an exact reparameterization.
##
##   c_k      = max_t b_k(t)        on a dense grid
##   b'_k     = b_k / c_k
##   u_ik     = beta_ik * c_k
##   lam_i    = sum_k u_ik
##   beta'_ik = u_ik / lam_i
##   s'_i     = s_i * lam_i
##
## which leaves mu_i(t) unchanged:
##
##   s'_i sum_k beta'_ik b'_k(t)
##     = s_i lam_i (1/lam_i) sum_k beta_ik c_k b_k(t)/c_k
##     = s_i sum_k beta_ik b_k(t).
##
## A test asserts that identity to machine precision rather than taking
## the algebra on trust. Note that "max" here means the maximum over the
## grid, and the grid is therefore part of the definition.
## ---------------------------------------------------------------------------

#' Canonicalize a fitted decomposition
#'
#' Rescales each component to peak at one, moving the scale into the clone
#' amplitudes, then orders components by the time of their peak so that
#' component `k` means the same thing across refits and across seeds.
#'
#' @param basis.par A `K` by `spline.dim` matrix of log coefficients.
#' @param beta A clone by `K` matrix with rows on the simplex.
#' @param scale A per-clone amplitude vector.
#' @param spec A `sternaBasisSpec`.
#' @param grid.size Number of grid points defining the maximum.
#' @return A list with the canonicalized `basis.par`, `beta`, `scale`, the
#'   `peak` time of each component, and the `order` applied.
#' @keywords internal
.canonicalizeFit <- function(basis.par, beta, scale, spec, grid.size = 512L) {
  K <- nrow(basis.par)
  if (ncol(beta) != K) {
    cli::cli_abort(c(
      "{.arg beta} has {.val {ncol(beta)}} columns but there are {.val {K}} components.",
      i = "These are the same quantity and must agree."
    ))
  }
  if (nrow(beta) != length(scale)) {
    cli::cli_abort(
      "{.arg beta} has {.val {nrow(beta)}} rows but {.arg scale} has length {.val {length(scale)}}."
    )
  }
  ## The grid spans the *observed* range, not the padded one. The pad
  ## exists only so that mgcv-style knot placement puts a boundary knot
  ## outside the data, and no sample lives there, so a peak found in the
  ## pad is an artifact of knot placement rather than a feature of the
  ## trajectory.
  grid <- seq(spec$raw.range[1L], spec$raw.range[2L],
              length.out = as.integer(grid.size))
  b <- .evalBasis(spec, basis.par, grid)

  cK <- apply(b, 2L, max)
  if (any(!is.finite(cK)) || any(cK <= 0)) {
    cli::cli_abort(c(
      "{sum(!is.finite(cK) | cK <= 0)} component{?s} ha{?s/ve} a non-positive peak.",
      i = "A P-spline design is non-negative and the coefficients are
           exponentiated."
    ))
  }

  ## Subtracting log(c_k) from row k divides gamma_k, and so b_k, by c_k.
  basis.par <- basis.par - log(cK)
  u <- beta * rep(cK, each = nrow(beta))
  lam <- rowSums(u)
  beta <- u / lam
  scale <- scale * lam

  b <- b / rep(cK, each = length(grid))
  peak <- grid[apply(b, 2L, which.max)]
  ord <- order(peak)

  list(
    basis.par = basis.par[ord, , drop = FALSE],
    beta      = beta[, ord, drop = FALSE],
    scale     = scale,
    peak      = peak[ord],
    order     = ord
  )
}
