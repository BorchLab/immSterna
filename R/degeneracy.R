#' Whether the fitted weights collapsed onto the prior mean
#'
#' A clone's weights enter the likelihood only through its own mean trajectory.
#' When a clone's observations carry no information about which components it
#' uses, its conditional posterior for `eta` *is* the prior, so its mode sits
#' at the prior mean. If that happens for every clone the fitted `beta` matrix
#' has identical rows, only the common mixture `sum_k beta_k b_k(t)` is
#' identified, and the individual components are free.
#'
#' This is the correct answer on structureless data and a silent disaster
#' downstream. `cloneWeights()`, `assignClones()`, `plotWeightHeatmap()`
#' and `testEnrichment()` all read `beta`, and on such a fit every one of them
#' is reporting the prior back to the caller. Nothing else in the fit reports
#' it: the gradient is small, the Hessian blocks are well conditioned, and the
#' optimizer returns success.
#'
#' @param beta A clones by `K` matrix of simplex weights.
#' @param tol Largest spread still counted as a collapse.
#' @return A list with the `spread`, the logical `collapsed`, the `tol`
#'   used, and `method_version`.
#' @keywords internal
.weightCollapse <- function(beta, tol = 1e-3) {
  if (!is.matrix(beta) || !is.numeric(beta)) {
    cli::cli_abort("{.arg beta} must be a numeric matrix, not
                    {.cls {class(beta)}}.")
  }
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    cli::cli_abort("{.arg tol} must be one positive finite number, not
                    {.val {tol}}.")
  }
  ## The widest spread over components, not the mean of them. One
  ## component that separates the clones is enough for the weights to
  ## carry information, and averaging would hide it behind the others.
  spread <- if (ncol(beta) < 2L) 0 else max(apply(beta, 2L, stats::sd))
  list(spread = spread,
       collapsed = ncol(beta) > 1L && spread < tol,
       tol = tol,
       method_version = .methodVersion("weight.collapse"))
}

#' Warn when a fit's weights carry no information
#'
#' Separate from the gradient diagnostics in [.cloneConditioning()] because
#' this is a property of a *converged* fit. It has to fire whether or not the
#' optimizer reported trouble, and on the cohorts where it fires most often the
#' optimizer reports none.
#'
#' @param collapse Output of [.weightCollapse()].
#' @param K Number of components.
#' @return `invisible(NULL)`, called for the warning.
#' @keywords internal
.warnWeightCollapse <- function(collapse, K) {
  if (!isTRUE(collapse$collapsed)) {
    return(invisible(NULL))
  }
  cli::cli_warn(c(
    "Every clone was given the same component weights.",
    x = "The widest spread across components is
         {.val {signif(collapse$spread, 3)}}, against a tolerance of
         {.val {collapse$tol}}.",
    i = "Each clone's observations do not distinguish the
         {.val {K}} components, so its conditional posterior for the
         weights is the prior and its mode is the prior mean. Only the
         common mixture is identified here; the individual components
         are not.",
    i = "The fitted mean trajectories and the amplitudes are unaffected.
         {.fn cloneWeights}, {.fn assignClones}, {.fn plotWeightHeatmap}
         and {.fn testEnrichment} all read these weights, and on this fit
         they are reporting the prior back to you.",
    i = "Refit at a smaller {.arg n.basis}. Measured on structureless
         four-timepoint cohorts, {.arg n.basis} {.val {2}} lands here on
         28 of 40 replicate fits and {.arg n.basis} {.val {1}} on none,
         because at one component there is nothing for clones to differ
         about."
  ))
  invisible(NULL)
}
