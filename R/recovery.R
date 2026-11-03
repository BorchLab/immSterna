#' Score a fit against a known truth
#'
#' The numeric core of the recovery harness, written before any engine so that
#' the metric cannot be chosen to flatter a fit.
#'
#' Reported, in order of how much each would hurt to get wrong:
#'
#' \describe{
#'   \item{`basis.cor.mean`, `basis.cor.min`}{Correlation of each matched
#'     basis component with its true counterpart. The minimum matters more
#'     than the mean, since a decomposition with one good component and one
#'     junk component is not a recovered decomposition.}
#'   \item{`weight.rmse`}{Root mean squared error of the simplex weights
#'     after matching.}
#'   \item{`weight.tv`}{Mean total variation distance per clone, which is
#'     the fraction of a clone's weight assigned to the wrong component and
#'     is interpretable without reference to `K`.}
#'   \item{`amplitude.cor`}{Correlation of fitted and true `log10` scale.
#'     Shape and size are separated on purpose, so they are scored apart.}
#'   \item{`n.unmatched`}{True components no fitted component was assigned
#'     to. Non-zero means `K` was too small, and no other number in the row
#'     should be read without it.}
#' }
#'
#' @param basis.fit Fitted basis evaluated on `truth$grid`.
#' @param beta.fit Fitted clone by component weights.
#' @param scale.fit Fitted per-clone amplitude.
#' @param truth The `truth` element of a simulated set's `metadata()`.
#' @return A one-row `data.frame`, stamped with its method version.
#' @keywords internal
.recoveryReport <- function(basis.fit, beta.fit, scale.fit, truth) {
  if (nrow(beta.fit) != length(scale.fit)) {
    cli::cli_abort("{.arg beta.fit} has {nrow(beta.fit)} rows and
                   {.arg scale.fit} has length {length(scale.fit)}.")
  }
  if (nrow(beta.fit) != nrow(truth$beta)) {
    cli::cli_abort(c(
      "{.arg beta.fit} has {nrow(beta.fit)} clones and the truth has {nrow(truth$beta)}.",
      i = "Score the fit against the truth it was simulated from, subset the same way."
    ))
  }
  if (ncol(basis.fit) != ncol(beta.fit)) {
    cli::cli_abort("{.arg basis.fit} has {ncol(basis.fit)} components and
                   {.arg beta.fit} has {ncol(beta.fit)}.")
  }
  m <- .matchBases(basis.fit, truth$b)
  got <- !is.na(m$map)
  bt <- truth$beta[, m$map[got], drop = FALSE]
  bf <- beta.fit[, got, drop = FALSE]
  d <- bf - bt
  out <- data.frame(
    K.fit = ncol(beta.fit),
    K.true = ncol(truth$b),
    n.unmatched = length(m$unmatched),
    basis.cor.mean = m$mean,
    basis.cor.min = m$min,
    weight.rmse = sqrt(mean(d^2)),
    weight.tv = mean(0.5 * rowSums(abs(d))),
    amplitude.cor = stats::cor(log10(scale.fit), log10(truth$scale)),
    stringsAsFactors = FALSE
  )
  .stamp(out, "recovery")
}

#' Score recovery on clones the shared basis never saw
#'
#' The recovery harness scored a fit against the truth on the clones it was
#' fitted to. That answers "can this model describe these clones", which is
#' not the question. A shared basis is estimated from every clone at once, so
#' a clone's own data helped build the thing being scored against it.
#'
#' @param x A [TrajectorySet-class] carrying a `truth` in its metadata.
#' @param K Number of components.
#' @param lambda Penalty weight. No default, as everywhere.
#' @param seed Integer seed. No default, as everywhere.
#' @param nest.by Name of the `rowData` column holding each clone's group.
#' @param holdout Fraction of clones to hold out. Under `by = "group"`
#'   whole groups are taken until that fraction is reached, so the
#'   realized fraction is at or above it.
#' @param by `"group"` holds out whole groups, which is the honest split.
#'   `"clone"` holds out clones at random and exists to measure what the
#'   dishonest one buys.
#' @param control Output of [sternaControl()], or `NULL` for defaults.
#' @param n.start Fresh starts for the training fit.
#' @return A one-row `data.frame` of the metrics in [.recoveryReport()],
#'   plus the held-out mean-trajectory correlation and the split sizes,
#'   stamped `recovery.holdout`.
#' @keywords internal
.recoveryHoldout <- function(x, K, lambda, seed, nest.by, holdout = 0.3,
                             by = c("group", "clone"), control = NULL,
                             n.start = 1L) {
  by <- match.arg(by)
  if (!is(x, "TrajectorySet")) {
    cli::cli_abort("{.arg x} must be a {.cls TrajectorySet}, not {.cls {class(x)}}.")
  }
  truth <- S4Vectors::metadata(x)$truth
  if (is.null(truth)) {
    cli::cli_abort(c(
      "{.arg x} carries no truth, so there is nothing to recover.",
      i = "Use a set from {.fn simulateTrajectories}."
    ))
  }
  if (is.null(control)) control <- sternaControl()
  if (identical(control$likelihood, "beta-binomial")) {
    cli::cli_abort(c(
      "Held-out recovery is not implemented for the beta-binomial
       likelihood.",
      x = "The held-out clones' modes come from the negative binomial's
           conditional score, so they would be the wrong model's modes."
    ))
  }
  if (length(holdout) != 1L || !is.numeric(holdout) || !is.finite(holdout) ||
      holdout <= 0 || holdout >= 1) {
    cli::cli_abort("{.arg holdout} must be one number strictly between 0
                    and 1, not {.val {holdout}}.")
  }
  nest.by <- .oneName(nest.by, "nest.by")
  rd <- SummarizedExperiment::rowData(x)
  if (!nest.by %in% colnames(rd)) {
    cli::cli_abort(c(
      "Column {.field {nest.by}}, named by {.arg nest.by}, is not in
       {.fn rowData}.",
      i = "Available: {.val {colnames(rd)}}."
    ))
  }
  grp <- as.character(.asPlain(rd[[nest.by]], nest.by))
  nC <- nrow(x)

  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)
  lev <- sort(unique(grp))
  if (identical(by, "group")) {
    if (length(lev) < 3L) {
      cli::cli_abort(c(
        "A group-held-out split needs at least three groups, and
         {.arg x} has {.val {length(lev)}}.",
        i = "Two leaves one group to fit a shared basis on."
      ))
    }
    ord <- sample(lev)
    n.want <- holdout * nC
    take <- character(0L)
    for (g in ord) {
      take <- c(take, g)
      if (sum(grp %in% take) >= n.want) break
    }
    if (length(take) >= length(lev)) {
      cli::cli_abort("{.arg holdout} of {.val {holdout}} would hold out
                      every group.")
    }
    test <- which(grp %in% take)
  } else {
    test <- sort(sample(nC, max(1L, round(holdout * nC))))
    take <- character(0L)
  }
  train <- setdiff(seq_len(nC), test)
  if (!length(train) || !length(test)) {
    cli::cli_abort("The split left {.val {length(train)}} training and
                    {.val {length(test)}} held-out clones.")
  }

  ## One spec, from the full range of days. See the note above.
  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  spec <- .psplineSpec(range(tsamp), control$spline.dim, control$degree,
                       control$penalty.order)
  sh <- .sternaShared(x[train, ], K, lambda, seed, control, spec, n.start)
  psi <- sh$psi

  ## The held-out clones' own parameters, given the training basis.
  dat <- .sternaData(x[test, ], spec, lambda)
  bmat <- dat$B %*% t(exp(.centerRows(psi$log.gamma)))
  theta <- exp(as.numeric(psi$log.theta))
  prec <- c(rep(1 / exp(as.numeric(psi$log.eta.sd))^2, max(K - 1L, 0L)),
            1 / exp(as.numeric(psi$log.s.sd))^2)
  pmean <- c(as.numeric(psi$eta.mu)[seq_len(K - 1L)],
             as.numeric(psi$s.mu))
  v <- .cloneModes(dat, bmat, dat$clone, dat$sample, dat$count, theta,
                   prec, pmean, K)
  canon <- .canonicalizeFit(.centerRows(psi$log.gamma),
                            .softmaxWeights(v[, seq_len(K - 1L), drop = FALSE], K),
                            exp(v[, K]), spec, control$grid.size)

  ## Scored against the truth of the held-out clones only.
  sub <- list(b = truth$b, grid = truth$grid,
              beta = truth$beta[test, , drop = FALSE],
              scale = truth$scale[test])
  out <- .recoveryReport(.evalBasis(spec, canon$basis.par, truth$grid),
                         canon$beta, canon$scale, sub)
  out$method_version <- NULL

  ## And the quantity that actually recovers in this model. The components
  ## are only weakly identified, by the convex-hull result in
  ## test-identifiability.R, so the mean trajectory is the number to read.
  fl <- .flattenTrajectories(x[test, ])
  lin <- rowSums(canon$beta[fl$clone, , drop = FALSE] *
                   .evalBasis(spec, canon$basis.par,
                              tsamp)[fl$sample, , drop = FALSE])
  mu.fit <- fl$depth * canon$scale[fl$clone] * lin
  mu.true <- fl$depth * sub$scale[fl$clone] *
    rowSums(sub$beta[fl$clone, , drop = FALSE] *
              truth$bAtSample[fl$sample, , drop = FALSE])
  out$mu.cor <- stats::cor(log(mu.fit), log(mu.true))
  out$split <- by
  out$n.group <- length(lev)
  out$n.group.test <- if (identical(by, "group")) length(take) else NA_integer_
  out$n.clone.train <- length(train)
  out$n.clone.test <- length(test)
  out$train.status <- sh$opt$convergence
  out$train.gradient <- sh$opt$gradient.norm
  .stamp(out, "recovery.holdout")
}
