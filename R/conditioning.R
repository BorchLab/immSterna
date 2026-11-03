#' Random-effect indices of each clone's inner Hessian block
#'
#' The inner Hessian is block diagonal with one `K` by `K` block per clone,
#' because clones are conditionally independent given the shared
#' parameters. That is the structural fact the whole backend choice rests
#' on, and it is also what lets a failure be localized to the clone that
#' caused it. Finding a block means knowing where `TMB` put each clone's random
#' effects. `log.s` is one entry per clone and `eta` is a clone by `K - 1`
#' matrix flattened column major, so clone `i`'s `k`th weight parameter
#' sits at `(k - 1) * n.clone + i` inside the `eta` run.
#'
#' @param obj An `RTMB` objective built with random effects.
#' @param n.clone Number of clones.
#' @param K Number of components.
#' @return An `n.clone` by `K` integer matrix of indices into the
#'   random-effect vector. Column 1 is `log.s`, columns 2 onward are `eta`.
#' @keywords internal
.cloneBlockIndex <- function(obj, n.clone, K) {
  rn <- names(obj$env$par)[obj$env$random]
  if (length(rn) != n.clone * K) {
    cli::cli_abort(c(
      "Expected {.val {n.clone * K}} random effects for {.val {n.clone}}
       clones at {.arg n.basis} {.val {K}}.",
      x = "Found {.val {length(rn)}}, named {.val {unique(rn)}}.",
      i = "This function assumes {.field log.s} and {.field eta} are the
           only random effects, because it reads one {.val {K}} by
           {.val {K}} block per clone."
    ))
  }
  i.s <- which(rn == "log.s")
  if (length(i.s) != n.clone) {
    cli::cli_abort(c(
      "Expected {.val {n.clone}} {.field log.s} random effects.",
      x = "Found {.val {length(i.s)}}."
    ))
  }
  out <- matrix(NA_integer_, nrow = n.clone, ncol = K)
  out[, 1L] <- i.s
  if (K > 1L) {
    i.e <- which(rn == "eta")
    if (length(i.e) != n.clone * (K - 1L)) {
      cli::cli_abort(c(
        "Expected {.val {n.clone * (K - 1L)}} {.field eta} random effects
         for {.val {n.clone}} clones at {.arg n.basis} {.val {K}}.",
        x = "Found {.val {length(i.e)}}."
      ))
    }
    out[, -1L] <- i.e
  }
  out
}

#' Smallest eigenvalue of each clone's block, optionally prior-scaled
#'
#' A pure function of a matrix and an index map, so that it can be checked
#' on blocks whose eigenvalues are known by construction. Reaching it only
#' through a fit would make the prior-scaled score indistinguishable from a
#' fixed cutoff on the raw eigenvalue, because the two agree at one fitted
#' prior width and a fit cannot vary that.
#'
#' @param H A symmetric matrix, sparse or dense, holding the blocks.
#' @param idx An `n.clone` by `K` index matrix from [.cloneBlockIndex()].
#' @param K Number of components, which is the block dimension.
#' @param prior Optional length-`K` vector of prior precisions, aligned to
#'   the columns of `idx`.
#' @return A numeric vector, one value per row of `idx`. A block holding
#'   any non-finite entry yields `NaN` rather than an error, so the caller
#'   can name the clone instead of aborting from inside `eigen()`.
#' @keywords internal
.cloneBlockMinEig <- function(H, idx, K, prior = NULL) {
  n.clone <- nrow(idx)
  if (!is.null(prior) && length(prior) != K) {
    cli::cli_abort(
      "{.arg prior} must have {.val {K}} entries, not {.val {length(prior)}}."
    )
  }
  scl <- if (is.null(prior)) rep(1, K) else sqrt(prior)
  ent <- function(a, b) {
    as.numeric(H[cbind(idx[, a], idx[, b])]) / (scl[a] * scl[b])
  }

  if (K == 1L) return(ent(1L, 1L))

  if (K == 2L) {
    ## The stable form. `(a + d)/2 - sqrt(((a - d)/2)^2 + b^2)`
    a <- ent(1L, 1L); d <- ent(2L, 2L); b <- ent(1L, 2L)
    tt <- (a + d) / 2
    rr <- sqrt(((a - d) / 2)^2 + b * b)
    big <- ifelse(tt >= 0, tt + rr, tt - rr)
    det <- a * d - b * b
    small <- ifelse(big == 0, 0, det / big)
    return(pmin(big, small))
  }

  ## K * K vectorized lookups to gather every block, then one `eigen()`
  ## per clone on a small dense matrix.
  blocks <- array(0, c(K, K, n.clone))
  for (a in seq_len(K)) {
    for (b in seq_len(K)) blocks[a, b, ] <- ent(a, b)
  }
  apply(blocks, 3L, function(m) {
    if (!all(is.finite(m))) return(NaN)
    min(eigen(m, symmetric = TRUE, only.values = TRUE)$values)
  })
}

#' How well conditioned each clone's inner Hessian block is
#'
#' The Laplace term is `0.5 * log det H`, and because `H` is block diagonal
#' that equals `0.5 * sum_i log det H_i`. The approximation therefore exists
#' only if **every** block is positive definite, so one clone is enough to make
#' the marginal objective undefined for a whole cohort. When that happens the
#' sparse Cholesky fails, the objective returns `NaN`, and the reported
#' gradient is a finite difference across the resulting discontinuity rather
#' than a measure of how far the fit is from a solution. The verdict uses the
#' prior-scaled score from  [.cloneBlockMinEig()], not the raw eigenvalue. The
#' prior contributes  `1 / s.sd^2` to the `log.s` diagonal and `1 / eta.sd^2`
#' to each `eta` diagonal.
#'
#' @param obj An `RTMB` objective built with random effects.
#' @param par.full The joint parameter vector at the conditional mode,
#'   which is `obj$env$last.par.best` after a fit.
#' @param pl Parameter list from `obj$env$parList()`.
#' @param K Number of components.
#' @param clone.names Row names of the fitted `TrajectorySet`, so that a
#'   message can say which clone rather than how many.
#' @param tol Largest surviving fraction of the prior curvature still
#'   counted as pathological.
#' @return A list with the per-clone raw `min.eig`, the prior-scaled
#'   `score`, the `prior.precision` vector, the named indices of the `bad`
#'   clones, `n.bad`, the `worst` index, the `tol` used, and
#'   `method_version`.
#' @keywords internal
.cloneConditioning <- function(obj, par.full, pl, K, clone.names,
                               tol = 1e-3) {
  n.clone <- length(pl$log.s)
  idx <- .cloneBlockIndex(obj, n.clone, K)
  H <- obj$env$spHess(par.full, random = TRUE)

  ## Aligned to the columns of `idx`
  prior <- if (K == 1L) {
    c(log.s = 1 / exp(as.numeric(pl$log.s.sd))^2)
  } else {
    c(log.s = 1 / exp(as.numeric(pl$log.s.sd))^2,
      eta = rep(1 / exp(as.numeric(pl$log.eta.sd))^2, K - 1L))
  }

  min.eig <- .cloneBlockMinEig(H, idx, K)
  score <- .cloneBlockMinEig(H, idx, K, prior = prior)
  names(min.eig) <- clone.names
  names(score) <- clone.names

  ## A non-finite score disrupts everything - `which(NaN < tol)` drops it
  bad <- which(!is.finite(score) | score < tol)
  ## Ranked so that a non-finite block sorts worst rather than out.
  worst <- which.min(ifelse(is.finite(score), score, -Inf))

  list(min.eig = min.eig,
       score = score,
       prior.precision = prior,
       bad = bad,
       n.bad = length(bad),
       worst = worst,
       tol = tol,
       method_version = .methodVersion("conditioning"))
}
