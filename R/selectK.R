#' @importFrom stats median nlminb quantile rnbinom sd
NULL

#' How many shared components the data supports
#'
#' Scores each candidate `n.basis` by how well it predicts the clones of
#' groups it never saw, and accepts a candidate when that score improves
#' on the one below it over those groups. Returns one row per candidate
#' and marks the selected one.
#'
#' @section The score:
#' Groups are split into `n.fold` folds. For each fold the shared
#' parameters are fitted on the other groups, then each held-out clone is
#' scored with those parameters held fixed, integrating its component
#' weights and amplitude out under the fitted priors:
#' \deqn{D_K = -2 \sum_i \log \int p(y_i \mid \eta_i, s_i, \psi_K)\,
#'   p(\eta_i \mid \psi_K)\, p(s_i \mid \psi_K)\, d\eta_i\, ds_i.}
#' Every clone is scored exactly once, under parameters fitted without its
#' group. `delta` is \eqn{D_K - D_1}, so a negative value means the extra
#' components bought something.
#'
#' The difference penalty is *not* in that sum. It is a prior on the
#' shared coefficients, and it has `K` rows of them in it, so leaving it
#' in would charge each candidate for its own size and rig the
#' comparison.
#'
#' @section Why the integral is quadrature and the fit is not:
#' The engine fits by the Laplace approximation. This scores by
#' quadrature, in [.cloneMarginal()], and the two are not in conflict:
#' the fit is whatever the shipped estimator produces, and the score is
#' an exact evaluation of how well that estimate predicts.
#'
#' It has to be exact, because the Laplace approximation cannot compare
#' one `K` against another. Measured against three independent
#' integrators that agree to \eqn{10^{-8}}, on six held-out clones of a
#' structureless cohort: the Laplace score says three components beat one
#' by 0.310 nats while the exact marginal says three components *lose* to
#' one by 0.227. The error is driven by how far apart the fitted
#' components are, not by `K`. Where they coincide it is \eqn{+0.00087}
#' nats per clone at every `K` to five digits; where they separate, which
#' is the whole point of fitting `K > 1`, it is 62 to 159 times that and
#' it changes sign. At four fitted points on structureless cohorts it
#' reads \eqn{+1.2\times10^{-3}}, \eqn{+7.0\times10^{-3}},
#' \eqn{-1.9\times10^{-1}} and not finite at all. It does not cancel in
#' a difference and it grows like the clone count rather than its square
#' root.
#'
#' The consequence is visible end to end. On three structureless cohorts
#' of about 317 clones, `delta` under the Laplace score runs -5.2 at two
#' components and -25.2 at three, so a deviance curve read off it puts
#' the minimum at three components on data where nothing happens. Under
#' quadrature the same cohorts give +2.96, +2.74 and -1.16 at two
#' components and +6.68, +40.01 and +12.32 at three. The sign is
#' different and the answer is right.
#'
#' @section The rule:
#' Each group contributes its own paired difference \eqn{d_g}, so there
#' are as many paired observations as there are groups. Groups, not
#' folds, and not clones: clones are nested in groups and that is the
#' only unit this package treats as independent, for the reason set out
#' in [testEnrichment()].
#'
#' Two differences are reported, for two jobs. `delta` is against the
#' smallest candidate and is the interpretable cumulative quantity: what
#' all the extra components together bought. `gain` is against the next
#' smaller candidate and is what the rule tests. `p.value` is a one-sided
#' paired t-test of \eqn{\bar{g}_g < 0} on \eqn{G - 1} degrees of freedom,
#' and because `gain.se` is the standard error of the sum the statistic is
#' exactly `gain / gain.se`.
#'
#' Candidates are tested upwards from the smallest and the run stops at
#' the first failure. The test has to be against the candidate below for
#' that to be coherent: a rule that tests every candidate against the
#' baseline and still stops at the first failure is asking one question
#' and answering another.
#'
#' The residual quadrature error is negligible against what the rule
#' measures. Checked per clone against nested `stats::integrate` on three
#' structureless cohorts: one component converges to between
#' \eqn{-5.6\times10^{-9}} and \eqn{-4.6\times10^{-9}} by twelve nodes,
#' two components to between \eqn{+7\times10^{-10}} and
#' \eqn{-6\times10^{-5}} by twenty-four. A real two-component signal is
#' about 0.2 nats per clone and what separates the candidates on
#' structureless data is about 0.009, so the rule sits three to six
#' orders below the thing it is used to compare.
#'
#' @section What it recovers, and what limits it:
#' Measured on cohorts of 16 groups by 25 clones, four data seeds per
#' cell, with the candidates `1:4`.
#'
#' | sampling days | true 1 | true 2 | true 3 |
#' |---|---|---|---|
#' | 4 | 1, 1, 1, 1 | 1, 2, 2, 2 | 2, 1, 2, 1 |
#' | 6 | 1, 1, 1, 1 | 2, 2, 2, 2 | 3, 4, 3, 3 |
#'
#' Seven of twelve right at four days and eleven of twelve at six, and
#' every error at four days is an under-call. That is the sampling design and
#' not the rule. With four days the observable clone-by-time mean matrix
#' has rank at most four, so telling three components from two sits near
#' the ceiling of what the design can express, whatever the cohort size.
#' On one cohort the three-component step reads `gain -9.6` against a
#' standard error of 9.4 at four days and `-123.6` against 46.7 at six.
#'
#' Groups are what buy power, not clones. The differences tested are per
#' held-out group, so a cohort of 40 clones in 8 groups and one of 10
#' clones in 32 groups carry the same clones and very different amounts
#' of information about a shared basis.
#'
#' At 40 clones per group the rule is sharper still. Over twelve data
#' seeds at each of 8 and 16 groups it returns one component on 24 of 24
#' structureless cohorts, and over eight seeds at each size it finds two
#' real components on 16 of 16.
#'
#' @section What is reported and never used to select:
#' `status.ok`. A status of 1 with a gradient of
#' \eqn{10^8} is routine for this objective, which is unbounded below at
#' the boundary of the positive-definite cone, and on a cohort with two
#' real components every fold fit at two components can report it while
#' two components is still the right answer. A rule that gated on
#' convergence would reject the truth.
#'
#' `collapsed` is the one exception, and it is not of the same kind. A
#' convergence flag describes the optimizer. Collapse describes the
#' estimate: when every clone is given the same component weights the
#' fitted `K`-component model *is* the one-component model, its held-out
#' score is the one-component score, and `delta` and `se` are both
#' numerical zero. Measured on a structureless cohort, that gave `delta`
#' of `-2.4e-04` against an `se` of `2.3e-04`, which is a p-value
#' computed from the last bit of a subtraction. A candidate that
#' collapsed on every fold is therefore refused outright.
#'
#' @param x A [TrajectorySet-class] from [combineTrajectories()].
#' @param n.basis Candidate component counts. Must include `1`, which is
#'   the no-structure baseline every other candidate is measured against.
#' @param lambda Penalty weight, the same for every candidate. Selecting
#'   `K` at one penalty says nothing about another, so this is not
#'   searched over.
#' @param seed Integer seed for the fold split, the null draws and every
#'   starting value. No default.
#' @param nest.by Either the name of a `rowData` column giving each
#'   clone's group, or a vector of groups one per clone. No default: see
#'   the section in [testEnrichment()]. Clones are nested in groups and
#'   share a trajectory by construction, so holding out clones from groups
#'   the basis was fitted on scores it against its own siblings.
#' @param n.fold Folds, reduced to the number of groups when there are
#'   fewer.
#' @param n.start Fresh starts per fit. The one the optimizer converged
#'   at is kept, which is not the one with the lowest objective: see
#'   [.sternaShared()].
#' @param n.node Quadrature nodes per dimension in the held-out score.
#'   The grid is `n.node^K`, so cost is exponential in the largest
#'   candidate and the default is set by that rather than by accuracy.
#'   See [.cloneMarginal()] for both, measured.
#' @param alpha Level the sequential rule tests at.
#' @param control Output of [sternaControl()], shared by every fit.
#' @return A `data.frame` with one row per candidate, in increasing
#'   `n.basis`:
#'   \describe{
#'     \item{`deviance`}{\eqn{D_K}, summed over every held-out group.}
#'     \item{`delta`}{\eqn{D_K - D_1}. Negative is better.}
#'     \item{`delta.median`}{Median over held-out groups of that group's
#'       own contribution to `delta`. Reported because the sum is
#'       dominated by its tails whenever a training fit lands badly, and a
#'       median that disagrees with the sum is the signal to look at
#'       `attr(x, "per.group")`.}
#'     \item{`se`}{Standard error of `delta`, paired over held-out
#'       groups.}
#'     \item{`gain`, `gain.se`}{The same against the next smaller
#'       candidate rather than the smallest, which is what the rule tests.}
#'     \item{`p.value`}{One-sided paired t-test of the per-group
#'       increments against zero, on `n.group - 1` degrees of freedom.}
#'     \item{`selected`}{The chosen candidate.}
#'     \item{`status.ok`}{Fraction of fold fits that converged. Reported,
#'       never used to select.}
#'     \item{`collapsed`, `blocked`}{Fraction of fold fits whose weights
#'       collapsed, and whether that was every fold. A candidate whose
#'       every fold fit collapsed is refused: its components are the same
#'       curve, so its score is the smaller model's score and the
#'       difference between them is arithmetic rather than evidence.}
#'   }
#' @seealso [basisStability()], which asks the other question: whether the
#'   components a chosen `K` gives back are the same ones on a refit.
#' @examples
#' tr <- simulateTrajectories(n.group = 4, n.clone = 10, K = 2,
#'                            times = c(0, 30, 90, 180), ragged = FALSE,
#'                            seed = 1)
#' selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
#'         nest.by = ".block", n.fold = 2, n.start = 1)
#' @export
selectK <- function(x, n.basis, lambda, seed, nest.by,
                    n.fold = 5L, n.start = 3L, n.node = 12L, alpha = 0.1,
                    control = NULL) {
  if (!is(x, "TrajectorySet")) {
    cli::cli_abort("{.arg x} must be a {.cls TrajectorySet}, not {.cls {class(x)}}.")
  }
  if (missing(lambda)) {
    cli::cli_abort(c(
      "{.arg lambda} has no default and must be supplied.",
      i = "A basis fitted at one penalty weight and a basis fitted at
           another are different estimates, so the component count chosen
           under one does not transfer to the other."
    ))
  }
  if (missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} has no default and must be supplied.",
      i = "The fold split, the permutations and every starting value come
           from it, so an unseeded selection is not reproducible."
    ))
  }
  if (missing(nest.by)) {
    cli::cli_abort(c(
      "{.arg nest.by} has no default and must be supplied.",
      i = "Clones are nested in groups and share a trajectory by
           construction, so a fold that holds out clones rather than
           whole groups scores the basis against its own siblings."
    ))
  }
  if (!is.numeric(n.basis) || !length(n.basis) || anyNA(n.basis) ||
      any(n.basis != round(n.basis)) || any(n.basis < 1)) {
    cli::cli_abort("{.arg n.basis} must be whole numbers of at least 1, not {.val {n.basis}}.")
  }
  n.basis <- sort(unique(as.integer(n.basis)))
  if (!1L %in% n.basis) {
    cli::cli_abort(c(
      "{.arg n.basis} must include {.val 1}.",
      x = "Got {.val {n.basis}}.",
      i = "One component is the no-structure baseline every other
           candidate is measured against, and the question this function
           answers is whether a cohort needs more than it."
    ))
  }
  if (length(n.basis) < 2L) {
    cli::cli_abort(c(
      "{.arg n.basis} must offer something to choose between.",
      i = "Got only {.val {n.basis}}."
    ))
  }
  n.fold <- .oneCount(n.fold, "n.fold")
  n.start <- .oneCount(n.start, "n.start")
  if (n.start < 1L) {
    cli::cli_abort("{.arg n.start} must be at least 1, not {.val {n.start}}.")
  }
  n.node <- .oneCount(n.node, "n.node")
  if (n.node < 2L) {
    cli::cli_abort(c(
      "{.arg n.node} must be at least 2, not {.val {n.node}}.",
      i = "One node is the Laplace expansion, which is what this score
           exists to avoid."
    ))
  }
  if (n.fold < 2L) {
    cli::cli_abort("{.arg n.fold} must be at least 2, not {.val {n.fold}}.")
  }
  if (length(alpha) != 1L || !is.numeric(alpha) || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    cli::cli_abort("{.arg alpha} must be one number in (0, 1), not {.val {alpha}}.")
  }
  if (is.null(control)) control <- sternaControl()
  if (identical(control$likelihood, "beta-binomial")) {
    cli::cli_abort(c(
      "{.fn selectK} is not implemented for the beta-binomial likelihood.",
      x = "The held-out score integrates a negative binomial conditional
           by quadrature, so it would score a beta-binomial fit under the
           wrong observation model.",
      i = "Choose {.arg n.basis} under {.code likelihood = \"nbinom\"} and
           refit at that {.arg n.basis}, or compare beta-binomial fits by
           a criterion of your own and say which."
    ))
  }
  if (!inherits(control, "sternaControl")) {
    cli::cli_abort("{.arg control} must come from {.fn sternaControl}, not {.cls {class(control)}}.")
  }
  .needs("clue", "match components between fold fits")

  unit <- .selectKUnit(x, nest.by)
  lev <- unique(unit)
  if (length(lev) < 2L) {
    cli::cli_abort(c(
      "{.arg nest.by} gives only one group, so nothing can be held out.",
      i = "Cross-validation over groups needs at least two of them."
    ))
  }
  if (length(lev) < n.fold) {
    cli::cli_inform(c(i = "Reducing {.arg n.fold} from {.val {n.fold}} to
                           {.val {length(lev)}}, the number of groups."))
    n.fold <- length(lev)
  }

  ## One basis for every fit in this call. The knots are placed over the
  ## range of the sampling times, so a spec rebuilt inside a fold would
  ## differ whenever that fold's samples do, and coefficients from the
  ## training fit would then mean something else in the scorer.
  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  spec <- .psplineSpec(range(tsamp), control$spline.dim, control$degree,
                       control$penalty.order)

  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)
  folds <- .selectKFolds(unit, n.fold)

  n.fit <- length(n.basis) * n.fold * n.start
  cli::cli_inform(c(
    i = "Scoring {.val {length(n.basis)}} candidate{?s} on
         {.val {nrow(x)}} clone{?s} in {.val {length(lev)}} group{?s} over
         {.val {n.fold}} fold{?s}: {.val {n.fit}} fits."
  ))

  obs <- .selectKSweep(x, n.basis, lambda, seed, unit, folds, control, spec,
                       n.start, n.node)
  tab <- .selectKDelta(obs, n.basis)

  out <- .selectKDecide(tab, n.basis, alpha)
  .selectKReport(out, n.basis, alpha)
  attr(out, "folds") <- folds
  attr(out, "per.group") <- obs
  attr(out, "provenance") <- .provenance(
    match.call(),
    list(n.basis = n.basis, lambda = lambda, n.fold = n.fold,
         n.start = n.start, n.node = n.node, alpha = alpha,
         control = control),
    seed, list(n.clone = nrow(x), n.group = length(lev)))
  out
}

#' Resolve each clone's group
#'
#' The same contract as `nest.by` in [testEnrichment()], against a
#' trajectory set rather than a fit.
#'
#' @param x A [TrajectorySet-class].
#' @param nest.by Column name or one value per clone.
#' @return A character vector, one per clone.
#' @keywords internal
.selectKUnit <- function(x, nest.by) {
  if (!is.character(nest.by) || length(nest.by) != 1L) {
    if (length(nest.by) != nrow(x)) {
      cli::cli_abort(c(
        "{.arg nest.by} has length {.val {length(nest.by)}} but there are
         {.val {nrow(x)}} clone{?s}.",
        i = "Supply one group per clone, or the name of a {.fn rowData}
             column."
      ))
    }
    u <- as.character(.asPlain(nest.by, "nest.by"))
  } else {
    nest.by <- .oneName(nest.by, "nest.by")
    rd <- SummarizedExperiment::rowData(x)
    if (!nest.by %in% colnames(rd)) {
      cli::cli_abort(c(
        "Column {.field {nest.by}}, named by {.arg nest.by}, is not in {.fn rowData}.",
        i = "Available: {.val {colnames(rd)}}.",
        x = "No alias is tried and no column is inferred."
      ))
    }
    u <- as.character(.asPlain(rd[[nest.by]], nest.by))
  }
  if (anyNA(u)) {
    cli::cli_abort("{.arg nest.by} holds {sum(is.na(u))} missing value{?s}.")
  }
  u
}

#' Assign groups to folds
#'
#' @param unit One group per clone.
#' @param n.fold Folds.
#' @return An integer vector, one fold per clone.
#' @keywords internal
.selectKFolds <- function(unit, n.fold) {
  lev <- unique(unit)
  a <- sample(rep(seq_len(n.fold), length.out = length(lev)))
  names(a) <- lev
  f <- unname(a[unit])
  ## Every clone scored exactly once is what makes the fold totals a
  ## cross-validated deviance rather than an average of overlapping ones.
  if (anyNA(f) || !setequal(unique(f), seq_len(n.fold))) {
    cli::cli_abort(c(
      "The fold assignment does not partition the clones.",
      i = "{.fn .selectKFolds} should have made this impossible."
    ))
  }
  f
}

#' Shuffle the sampling day of each sample within its block
#'
#' Kept, unused, as a guard. This was [selectK()]'s first null and it is
#' wrong. Counts, depths, clone identities and each clone's own vector of
#' observations are untouched and only the day labels move, which looks
#' like the null "there is no shared temporal structure" and is not: a
#' shared basis uses the agreement between the clones of a group about
#' the pattern across that group's samples, and relabeling the days
#' leaves that agreement exactly where it was. Measured numbers are in
#' [selectK()]'s documentation. A guard test asserts that the quantity it
#' was meant to destroy survives it, so that it cannot come back as an
#' improvement.
#'
#' @param x A [TrajectorySet-class].
#' @param seed Integer seed.
#' @return `x` with a permuted time column.
#' @keywords internal
.permuteSampleTime <- function(x, seed) {
  cd <- SummarizedExperiment::colData(x)
  tv <- as.numeric(cd[[x@timeVar]])
  blk <- as.character(cd[[x@blockVar]])
  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)
  for (b in unique(blk)) {
    j <- which(blk == b)
    if (length(j) > 1L) tv[j] <- tv[sample(j)]
  }
  cd[[x@timeVar]] <- tv
  SummarizedExperiment::colData(x) <- cd
  x
}

#' The model one gate's null replicates are drawn from
#'
#' Fitted at `K.base`, the candidate the gate is measured against. The
#' shared shape, the dispersion, the weight prior and every sample's
#' depth come from that fit. Each replicate then draws its own weights
#' from that prior, which is what the fitted model says a cohort of
#' clones looks like, and takes each clone's amplitude as the plug-in
#' that matches its real total given those weights.
#'
#' @section Why the weights are drawn and the amplitude is not:
#' Both choices are measured. Using each clone's *conditional mode* for
#' the weights, which is the obvious thing, makes the null cohort less
#' diverse in its weights than the real one, because a mode is shrunk
#' toward the prior. A larger candidate then finds less to work with on
#' the null than on the real data and the gate reads significant when it
#' should not: on a cohort of ten groups with two real components the
#' three-component gate came back at `p = 0.10` and the rule selected
#' three. Drawing from the prior instead is the parametric bootstrap the
#' hierarchical model actually implies.
#'
#' The amplitude goes the other way. Its prior is normal on the log
#' scale and real amplitude distributions are not, so drawing from it
#' would replace the cohort's amplitudes with the prior's, and the
#' amplitude is the one thing a larger candidate can exploit without any
#' temporal structure at all. The plug-in keeps each clone's real total.
#'
#' @section Why one null per gate:
#' A reference drawn at one component is the right null for the step up
#' from one component and the wrong one for the step from two to three,
#' which has to be calibrated against a world that has two. Used on
#' every gate, a one-component null is anti-conservative: measured on a
#' cohort of ten groups with two real components, the paired t-test
#' selects two at p-values 0.0225 and 0.134 while a one-component
#' bootstrap selects three, its three-component p-value pinned at 0.05,
#' the smallest 19 replicates can give.
#'
#' @inheritParams .sternaADFun
#' @param K.base The candidate the null is drawn from.
#' @param n.start Fresh starts, passed to [.sternaShared()].
#' @return A list with the `theta`, the per-observation shape `h`, the
#'   per-clone `scale`, and the flat index vectors the draw needs.
#' @keywords internal
.selectKNullModel <- function(x, K.base, lambda, seed, control, spec,
                              n.start) {
  fit <- .sternaShared(x, K.base, lambda, seed, control, spec, n.start)
  tsamp <- as.numeric(SummarizedExperiment::colData(x)[[x@timeVar]])
  bmat <- .evalBasis(spec, .centerRows(fit$psi$log.gamma), tsamp)
  fl <- .flattenTrajectories(x)
  list(theta = exp(as.numeric(fit$psi$log.theta)),
       bmat = bmat,
       eta.mu = as.numeric(fit$psi$eta.mu)[seq_len(max(K.base - 1L, 1L))],
       eta.sd = exp(as.numeric(fit$psi$log.eta.sd)),
       clone = fl$clone, sample = fl$sample, depth = fl$depth,
       count = fl$count, nClone = fl$nClone,
       K.base = K.base, collapse = fit$collapse, opt = fit$opt)
}

#' One draw from a gate's null
#'
#' @param x The cohort whose design, depths and blocks are reused.
#' @param model Output of [.selectKNullModel()].
#' @param seed Integer seed.
#' @return `x` with simulated counts.
#' @keywords internal
.selectKNullDraw <- function(x, model, seed) {
  old <- .withSeed(seed)
  on.exit(.restoreSeed(old), add = TRUE)

  K <- model$K.base
  nC <- model$nClone
  beta <- if (K == 1L) matrix(1, nC, 1L) else {
    eta <- matrix(stats::rnorm(nC * (K - 1L), rep(model$eta.mu, each = nC),
                               model$eta.sd), nC, K - 1L)
    .softmaxWeights(eta, K)
  }
  ## The clone's mixture of the components, per observation, then the
  ## amplitude that reproduces its real total under that mixture.
  h <- rowSums(beta[model$clone, , drop = FALSE] *
                 model$bmat[model$sample, , drop = FALSE])
  agg <- rowsum(cbind(model$count, model$depth * h), model$clone,
                reorder = TRUE)
  scale <- agg[, 1L] / agg[, 2L]
  if (any(!is.finite(scale)) || any(scale <= 0)) {
    cli::cli_abort(c(
      "{sum(!is.finite(scale) | scale <= 0)} clone{?s} ha{?s/ve} no usable
       amplitude in a null draw at {.val {K}} component{?s}.",
      i = "{.fn .sternaInit} refuses a clone with no positive count, so
           this should already have been impossible."
    ))
  }
  mu <- model$depth * scale[model$clone] * h
  y <- stats::rnbinom(length(mu), size = model$theta, mu = mu)

  ## Conditioned on the engine's own requirement, that every clone it
  ## fits was seen at least once. Redrawing only the clones that came
  ## back empty keeps the rest of the replicate independent of how many
  ## attempts they needed.
  bad <- integer(0L)
  for (it in seq_len(200L)) {
    tot <- as.vector(rowsum(y, model$clone, reorder = TRUE))
    bad <- which(tot <= 0)
    if (!length(bad)) break
    j <- which(model$clone %in% bad)
    y[j] <- stats::rnbinom(length(j), size = model$theta, mu = mu[j])
  }
  if (length(bad)) {
    cli::cli_abort(c(
      "{length(bad)} clone{?s} could not be drawn with a positive count in
       200 attempt{?s}.",
      x = "The worst has a drawn amplitude of
           {.val {signif(min(scale[bad]), 3)}} and an expected total of
           {.val {signif(min(tapply(mu, model$clone, sum)[bad]), 3)}}
           count{?s}.",
      i = "Its being observed at all is not something the
           {.val {model$K.base}}-component fit can reproduce, so a null
           built on that fit cannot describe it. Raise
           {.arg min.timepoints} in {.fn combineTrajectories}."
    ))
  }

  cnt <- matrix(0L, nrow(x), ncol(x),
                dimnames = list(rownames(x), colnames(x)))
  cnt[cbind(model$clone, model$sample)] <- as.integer(y)
  SummarizedExperiment::assay(x, "count") <- cnt
  x
}

#' Fit the shared parameters and hand them back uncanonicalized
#'
#' [runSterna()] is not used here, for two reasons. It canonicalizes the
#' fit, which rescales each component and compensates in the weights, and
#' a held-out clone has no weights to compensate with: its weights come
#' from the prior, which canonicalization does not touch. And it warns
#' per fit, which on a selection run would be dozens of warnings about
#' fits the caller never sees.
#'
#' @section Why the smallest gradient and not the lowest objective:
#' `n.start` fresh starts are run and the one with the smallest gradient
#' is kept. That is the opposite of what `n.restart` in [sternaControl()]
#' does, and deliberately so. The marginal objective carries
#' `+0.5 * log det H` and is unbounded below at the boundary of the
#' positive-definite cone, one boundary per clone, so the lowest objective
#' among several attempts can be the attempt furthest down a pole. Picking
#' the attempt the optimizer actually converged at halved the spread of
#' this function's output across replicates: the standard deviation of
#' `delta` over time-permuted copies of one cohort fell from 167.1 to 79.2
#' at two components, and from 196.1 to 67.7 at three.
#'
#' @inheritParams .sternaADFun
#' @param n.start Fresh starts, at seeds `seed` to `seed + n.start - 1`.
#' @return A list with the optimizer result, the shared parameters `psi`,
#'   the weight-collapse verdict, and how many starts were usable.
#' @keywords internal
.sternaShared <- function(x, K, lambda, seed, control, spec, n.start = 1L) {
  tries <- lapply(seq_len(n.start), function(j) {
    ## reason: one start landing on a singular inner Hessian is what the
    ## others are for. A start that cannot be optimized at all is dropped
    ## and counted, and the caller reports a fold only when every start
    ## failed.
    tryCatch({
      built <- .sternaADFun(x, K, lambda, seed + j - 1L, control,
                            random = TRUE, spec = spec)
      opt <- .sternaOptimize(built, control)
      pl <- built$obj$env$parList(opt$par, built$obj$env$last.par.best)
      list(opt = opt, pl = pl)
    }, error = function(e) NULL)
  })
  ## A start whose gradient cannot be evaluated at the point it stopped is
  ## dropped with the ones that could not be optimized at all.
  got <- !vapply(tries, is.null, logical(1L)) &
    vapply(tries, function(t) {
      !is.null(t) && is.finite(t$opt$gradient.norm)
    }, logical(1L))
  if (!any(got)) {
    cli::cli_abort(c(
      "No start out of {.val {n.start}} could be optimized at
       {.val {K}} component{?s}.",
      i = "Every attempt returned a non-finite objective, which is how
           the marginal fails when no inner Hessian is positive definite."
    ))
  }
  tries <- tries[got]
  best <- which.min(vapply(tries, function(t) t$opt$gradient.norm,
                           numeric(1L)))
  pl <- tries[[best]]$pl
  beta <- .softmaxWeights(pl$eta, K)
  list(opt = tries[[best]]$opt,
       n.start.used = length(tries),
       psi = pl[c("log.gamma", "log.theta", "eta.mu", "log.eta.sd",
                  "s.mu", "log.s.sd")],
       ## The conditional modes, which a bootstrap null at more than one
       ## component has to draw from. Shrunk toward the prior, which is
       ## what the model says about a clone its own data cannot pin down,
       ## and so the right thing to simulate.
       beta = beta,
       collapse = .weightCollapse(beta))
}

#' Predictive deviance of held-out clones at fixed shared parameters
#'
#' Evaluated by quadrature, in [.cloneMarginal()], whose documentation
#' says why the Laplace approximation the engine fits with cannot be used
#' to compare one `K` against another. Per clone, so that a group's
#' contribution is available without scoring it separately.
#'
#' @param x The held-out clones, with every sample column retained.
#' @param K Number of components.
#' @param psi Shared parameters from [.sternaShared()].
#' @param spec The basis shared with the training fit.
#' @param n.node Nodes per dimension.
#' @return `-2` times the predictive log density, one value per clone.
#' @keywords internal
.sternaPredictive <- function(x, K, psi, spec, n.node) {
  ## lambda is zero because the difference penalty is a prior on the
  ## shared coefficients and has K rows of them in it. Leaving it in
  ## would charge each candidate for its own size and rig the comparison,
  ## and here it is simply never formed.
  dat <- .sternaData(x, spec, 0)
  2 * .cloneMarginal(dat, psi, K, n.node)
}

#' One cross-validation sweep over every candidate and every fold
#'
#' One training fit and one scoring call per candidate and fold, with the
#' held-out deviance then split by group. The split is exact, not an
#' allocation: the integral is per clone and the clones are independent
#' given the shared parameters, so a group's deviance is the sum of its
#' clones'. Two things follow. The standard error of `delta` becomes an
#' estimate over groups rather than over folds, which is the unit clones
#' are nested in and the only unit this package treats as independent.
#' And a group whose prediction blows up because a training fit landed
#' badly is visible as one group rather than hidden inside a fold total.
#'
#' @param x A [TrajectorySet-class].
#' @param n.basis Candidates.
#' @param lambda Penalty weight, for the training fits only.
#' @param seed Base seed.
#' @param unit One group per clone.
#' @param folds One fold per clone, from [.selectKFolds()].
#' @param control Output of [sternaControl()].
#' @param spec Shared basis.
#' @param n.start Fresh starts per fit, passed to [.sternaShared()].
#' @param n.node Nodes per dimension, passed to [.sternaPredictive()].
#' @return A `data.frame`, one row per candidate and held-out group.
#' @keywords internal
.selectKSweep <- function(x, n.basis, lambda, seed, unit, folds, control,
                          spec, n.start, n.node) {
  n.fold <- max(folds)
  rows <- list()
  for (f in seq_len(n.fold)) {
    hi <- which(folds == f)
    ti <- which(folds != f)
    ## One seed block per fold, shared by every candidate, so the only
    ## thing that differs between two candidates on one fold is K. Spaced
    ## by `n.start` so that two folds never share a start.
    fs <- seed + (f - 1L) * n.start
    held <- unit[hi]
    for (K in n.basis) {
      ## reason: a fold whose every start collapses is a fold this
      ## candidate cannot be scored on, and that has to be reported as a
      ## missing cell rather than stop the whole selection.
      fit <- tryCatch(
        .sternaShared(x[ti, ], K, lambda, fs, control, spec, n.start),
        error = function(e) e)
      ok <- !inherits(fit, "condition")
      why <- if (ok) "" else conditionMessage(fit)
      dev <- rep(NA_real_, length(hi))
      if (ok) {
        ## reason: the same for the scorer. A clone whose observations
        ## the training prior cannot reach underflows the whole grid, and
        ## that is a missing cell with a named candidate, never a silent
        ## zero.
        sc <- tryCatch(
          .sternaPredictive(x[hi, ], K, fit$psi, spec, n.node),
          error = function(e) e)
        if (inherits(sc, "condition")) {
          why <- conditionMessage(sc)
        } else dev <- sc
      }
      by <- rowsum(dev, held, reorder = TRUE)
      nn <- rowsum(rep(1L, length(hi)), held, reorder = TRUE)
      rows[[length(rows) + 1L]] <- data.frame(
        n.basis = K, fold = f, group = rownames(by),
        deviance = as.vector(by), n.clone = as.vector(nn),
        status = if (ok) fit$opt$convergence else NA_integer_,
        gradient = if (ok) fit$opt$gradient.norm else NA_real_,
        collapsed = if (ok) fit$collapse$collapsed else NA,
        ## Whichever step failed. Recording only the fit's message left a
        ## missing cell with nothing in it whenever the fit succeeded and
        ## the scorer did not.
        message = why
      )
    }
  }
  do.call(rbind, rows)
}

#' Group totals, cumulative differences and the increment that is tested
#'
#' Two differences, for two jobs. `delta` is against the smallest
#' candidate and is the interpretable cumulative quantity: what all the
#' extra components together bought. `gain` is against the next smaller
#' candidate and is what the rule tests, because the question a forward
#' rule asks is whether the `K`-th component earns its place, and a rule
#' that stops at the first failure is only coherent if each test is
#' against the candidate below.
#'
#' Both are sums of per-group paired differences, so both have a standard
#' error over groups and `gain / gain.se` is a paired t statistic on
#' `G - 1` degrees of freedom.
#'
#' @param sweep Output of [.selectKSweep()].
#' @param n.basis Candidates.
#' @return A `data.frame`, one row per candidate.
#' @keywords internal
.selectKDelta <- function(sweep, n.basis) {
  grp <- unique(sweep$group)
  byK <- lapply(n.basis, function(K) {
    s <- sweep[sweep$n.basis == K, , drop = FALSE]
    s[match(grp, s$group), , drop = FALSE]
  })
  names(byK) <- as.character(n.basis)
  base <- byK[[1L]]$deviance

  do.call(rbind, lapply(seq_along(n.basis), function(j) {
    K <- n.basis[j]
    s <- byK[[j]]
    ## No na.rm anywhere here. A candidate missing one group has no
    ## comparable total, and summing over the groups it did manage would
    ## compare it against the others on different clones.
    d <- s$deviance - base
    g <- if (j == 1L) rep(0, length(d)) else {
      s$deviance - byK[[j - 1L]]$deviance
    }
    se <- stats::sd(d) * sqrt(length(d))
    g.se <- stats::sd(g) * sqrt(length(g))
    ## t is gain/gain.se exactly, since the standard error is of the SUM:
    ## sum(g) / (sd(g) sqrt(n)) = mean(g) / (sd(g)/sqrt(n)). One sided,
    ## because the only alternative worth entertaining is that the extra
    ## component predicts BETTER. Undefined at the baseline, which has no
    ## candidate below it.
    tt <- if (j == 1L) NA_real_ else sum(g) / g.se
    data.frame(
      n.basis = K,
      deviance = sum(s$deviance),
      delta = sum(d),
      delta.median = stats::median(d),
      se = se,
      gain = if (j == 1L) NA_real_ else sum(g),
      gain.se = if (j == 1L) NA_real_ else g.se,
      p.value = if (is.na(tt)) NA_real_ else
        stats::pt(tt, df = length(g) - 1L),
      n.clone.scored = sum(s$n.clone),
      n.group = nrow(s),
      status.ok = mean(s$status == 0L),
      collapsed = mean(s$collapsed)
    )
  }))
}

#' Apply the sequential rule
#'
#' @param tab Output of [.selectKDelta()] on the observed data.
#' @param n.basis Candidates.
#' @param alpha Level.
#' @return `tab` with the verdict columns added and stamped.
#' @keywords internal
.selectKDecide <- function(tab, n.basis, alpha) {
  tab$selected <- FALSE

  ## A candidate whose every fold fit collapsed is not a candidate. Its
  ## components are the same curve, so its score is the smaller model's
  ## score up to arithmetic, `gain` and `gain.se` are both numerical
  ## zero, and the ratio of two numerical zeros is whatever the last bit
  ## says. Measured on a structureless cohort: gain -2.4e-04 against a
  ## standard error of 2.3e-04, which is a p-value of 0.16 computed from
  ## nothing.
  ##
  ## This is the one diagnostic the rule reads, and it is not of a kind
  ## with `status.ok`. A convergence flag describes the optimizer.
  ## Collapse describes the estimate: it says the fitted K-component
  ## model *is* the model below it, which is a statement about the
  ## candidate itself.
  tab$blocked <- !is.na(tab$collapsed) & tab$collapsed >= 1 &
    tab$n.basis > min(n.basis)

  base <- min(n.basis)
  sel <- base
  ## Sequential, stopping at the first candidate that fails. Taking the
  ## largest passing K instead would let a candidate through a gap, and
  ## the components of a K whose predecessor is unsupported are not
  ## interpretable.
  for (K in n.basis[n.basis > base]) {
    r <- which(tab$n.basis == K)
    if (isTRUE(tab$p.value[r] <= alpha) && !tab$blocked[r]) sel <- K else break
  }
  tab$selected <- tab$n.basis == sel
  .stamp(tab, "select.k")
}

#' Say what was chosen and on what grounds
#'
#' @param out The decided table.
#' @param n.basis Candidates.
#' @param alpha Level.
#' @return `invisible(NULL)`.
#' @keywords internal
.selectKReport <- function(out, n.basis, alpha) {
  bad <- out$n.basis[!is.finite(out$delta)]
  if (length(bad)) {
    cli::cli_warn(c(
      "{length(bad)} candidate{?s} could not be scored on every fold.",
      x = "{.val {bad}}.",
      i = "A candidate missing a fold has no total comparable with the
           others, so it was left out of the rule rather than scored on
           the folds it managed."
    ))
  }
  blk <- out$n.basis[out$blocked]
  if (length(blk)) {
    cli::cli_inform(c(
      i = "{length(blk)} candidate{?s} gave every clone the same component
           weights on every fold and so could not be accepted:
           {.val {blk}}.",
      i = "A collapsed fit is the one-component model under another name,
           so its held-out score is the one-component score and the
           difference between them is arithmetic."
    ))
  }
  sel0 <- out$n.basis[out$selected]
  if (identical(sel0, max(n.basis)) && length(n.basis) > 1L) {
    cli::cli_warn(c(
      "The selected count is the largest one offered.",
      x = "{.arg n.basis} ran to {.val {max(n.basis)}}.",
      i = "The rule stopped because it ran out of candidates, not because
           the next one failed. Extend {.arg n.basis} upwards."
    ))
  }
  sel <- out$n.basis[out$selected]
  how <- "improved on the previous candidate over the held-out groups"
  if (identical(sel, min(n.basis))) {
    cli::cli_inform(c(
      v = "{.val {sel}} component{?s}. No larger candidate {how} at
           {.arg alpha} {.val {alpha}}."
    ))
  } else {
    cli::cli_inform(c(
      v = "{.val {sel}} components, the longest unbroken run of
           candidates that each {how} at {.arg alpha} {.val {alpha}}."
    ))
  }
  invisible(NULL)
}
