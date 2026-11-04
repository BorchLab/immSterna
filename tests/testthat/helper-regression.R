## The regression fixture: one recipe, used by the test and by the script
## that freezes it.
##
## Kept here rather than in `data-raw/` so there is exactly one copy. A
## frozen table and a test that regenerates it from a second, separately
## maintained recipe would eventually be comparing two different things
## and reporting it as a regression.

## Where the frozen tables live, relative to tests/testthat.
.REGRESSION_PATH <- file.path("testdata", "regression-tables.rds")

## Statistic families deliberately NOT in the frozen fixture, each with
## the reason. The test compares this against `.METHOD_VERSIONS`, so a
## family added to the package without either being frozen or appearing
## here breaks loudly. That is the point: "every output table" was a
## sentence in a roxygen block, and under it 6 of 23 families were
## covered, including none of the three `groupWeights()` aggregations
## added in the same round as the sentence.
.REGRESSION_UNFROZEN <- c(
  trajectory.set    = "stamped on the TrajectorySet, which is an input here",
  fit.decomptcr     = "frozen against the Pyro reference instead, which is a stronger check than a table of our own numbers",
  lineage.scoper    = "needs scoper, a Suggests; oracled in test-callLineages.R",
  lineage.immapex   = "needs immApex, a Suggests; oracled in test-callLineages.R",
  merge.decomptcr   = "the published merge, oracled against the dendrogram directly in test-mergeBases.R",
  test.mixed        = "needs lme4, a Suggests",
  test.clone        = "the published comparator; what matters about it is its level, which is N1's business",
  select.k          = "minutes per call, so it lives in tests/validation",
  stability         = "twenty refits per call, so it lives in tests/validation",
  recovery          = "a statistic about a simulation, not a table a fit returns",
  recovery.holdout  = "the same, and it refits on a training split, so it lives in tests/validation",
  conditioning      = "returned inside convergence diagnostics, not as a table",
  weight.collapse   = "returned inside convergence diagnostics, not as a table"
)

#' The cohort the regression fixture is frozen on
#'
#' Sixteen groups by seventy clones at six sampling days, which is the
#' smallest shape measured to give a healthy fit rather than a fast one:
#' 1058 clones, `nlminb` status 0, gradient 6.4e-04, dispersion 17.7
#' against a truth of 20, and a weight spread of 0.219 so the fit has not
#' collapsed onto one component. It costs about two seconds.
#'
#' Smaller cohorts were measured and rejected. At 695 clones the fit
#' reports status 1 with a gradient of 1.7e+09, which is the Laplace
#' positive-definite boundary, and at 225 clones the dispersion comes back
#' at 1.9 against a truth of 20. Freezing either would be freezing the
#' behavior of a failed optimization, where a change of 1e-12 anywhere
#' moves the answer and every comparison in the test becomes noise.
.regressionData <- function() {
  suppressWarnings(suppressMessages(
    simulateTrajectories(
      n.group = 16L, n.clone = 70L, K = 2L,
      times = c(0, 14, 30, 60, 90, 180), theta = 20,
      ragged = FALSE, seed = 1L,
      condition = rep(c("ctrl", "case"), 8L),
      condition.effect = c(2.5, 0)
    )
  ))
}

#' A four-component fit built from a two-component one
#'
#' The merge path needs redundant components, and on this cohort there is
#' no fit that supplies them honestly. The two real components correlate
#' negatively, so they never merge at any height, and fitting more
#' components than the data holds lands on the Laplace positive-definite
#' boundary: measured on this cohort, `K = 3` gives status 1 with a
#' gradient of 7.7e+07 and `K = 4` status 1 at 1.2e+11.
#'
#' So the input is constructed instead. Each fitted component is split
#' into two near-copies, one of them with its spline coefficients nudged,
#' and each clone's weight on that component is divided between them. The
#' frozen merge output then depends on the merge arithmetic and on a
#' converged fit, and on nothing that an optimizer decides.
#'
#' @param fit A converged two-component fit.
.regressionSplitFit <- function(fit) {
  bp <- fit@basisPar
  beta <- fit@beta
  ## A nudge big enough that the copies are not bit-identical, small
  ## enough that they stay the most correlated pair on the grid.
  nudge <- 0.02
  bp4 <- rbind(bp[1L, ], bp[1L, ] + nudge, bp[2L, ], bp[2L, ] - nudge)
  rownames(bp4) <- paste0("b", 1:4)
  ## Unequal splits, so a merge weighted by mean usage is distinguishable
  ## from an unweighted one.
  beta4 <- cbind(beta[, 1L] * 0.6, beta[, 1L] * 0.4,
                 beta[, 2L] * 0.3, beta[, 2L] * 0.7)
  dimnames(beta4) <- list(rownames(beta), paste0("b", 1:4))
  out <- fit
  out@basisPar <- bp4
  out@beta <- beta4
  out@K <- 4L
  methods::validObject(out)
  out
}

#' Every output table this package produces, on that cohort
#'
#' One list, so adding an export means adding it here and refreezing, and
#' a statistic that quietly stops carrying its stamp fails.
#'
#' "Every" is checked, not asserted: the test file compares the set of
#' `method_version` families appearing here against `.METHOD_VERSIONS`
#' and names any that are missing. It was a claim rather than a check,
#' and under it 6 of the then 23 families were covered, including none of
#' the three `groupWeights()` aggregations added in the same round as the
#' sentence saying they were.
.regressionTables <- function() {
  hush <- function(e) suppressWarnings(suppressMessages(e))
  tr <- .regressionData()
  fit <- hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L))
  ## The same cohort under the other observation model, so the
  ## beta-binomial path is behavior-frozen as well. It is a separate
  ## statistic family and carries its own stamp, so a change to one model
  ## cannot be mistaken for a change to the other.
  bbfit <- hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L,
                          control = sternaControl(likelihood = "beta-binomial")))
  split <- .regressionSplitFit(fit)
  merged <- hush(mergeBases(split, method = "correlation", height = 0.05))

  grid <- seq(0, 180, by = 15)
  out <- list(
    basis.curves = basisCurves(fit, times = grid, export.table = TRUE),
    clone.weights = cloneWeights(fit, export.table = TRUE),
    ## With intervals, so the conditional covariance and the delta method
    ## are frozen too. Without this, changing the Jacobian's evaluation
    ## point moved every per-clone standard error and no frozen table
    ## noticed.
    ##
    ## This cohort is two components, which bounds what the freeze can
    ## see. The expansion-point defect lived in the clones whose inner
    ## Newton does not settle, and at `K = 2` there are none: moving the
    ## expansion point off the re-solve and onto the fit's own estimates
    ## left every number in this table bit-identical and changed only its
    ## stamp. So a frozen table is not the guard for that path. The guard
    ## is the exact-Jacobian oracle in test-cloneIntervals.R, which runs
    ## at two, three and four components against `numDeriv` and is a
    ## stronger check than a frozen number anywhere.
    clone.intervals = cloneWeights(fit, intervals = TRUE,
                                   export.table = TRUE),
    group.mean = groupWeights(fit, group.by = ".block", method = "mean",
                              export.table = TRUE),
    group.amplitude = groupWeights(fit, group.by = ".block",
                                   method = "amplitude",
                                   export.table = TRUE),
    group.median = groupWeights(fit, group.by = ".block",
                                method = "median", export.table = TRUE),
    assign.dominant = assignClones(fit, method = "dominant"),
    assign.quantile = hush(assignClones(fit, method = "quantile", q = 0.75)),
    assign.knee = hush(assignClones(fit, method = "knee")),
    assign.posterior = hush(assignClones(fit, method = "posterior")),
    test.permutation = hush(testEnrichment(
      fit, condition = "condition", nest.by = ".block",
      method = "permutation", seed = 1L, n.perm = 999L)),
    test.summary = hush(testEnrichment(
      fit, condition = "condition", nest.by = ".block",
      method = "summary", seed = 1L)),
    bb.curves = basisCurves(bbfit, times = grid, export.table = TRUE),
    bb.weights = cloneWeights(bbfit, export.table = TRUE),
    merged.curves = basisCurves(merged, times = grid, export.table = TRUE),
    merged.weights = cloneWeights(merged, export.table = TRUE)
  )

  ## The attributes are part of the contract. `assignClones()` reports the
  ## cutoff it used and how far from a partition the answer is, and a
  ## refactor that dropped either would leave the table itself unchanged.
  out$assign.attr <- list(
    dominant = attributes(out$assign.dominant)[c("cutoff", "multiplicity",
                                                 "n.clone")],
    quantile = attributes(out$assign.quantile)[c("cutoff", "multiplicity",
                                                 "n.clone")]
  )

  ## The shared parameters, which no exported table reports in full and
  ## which every table above is a function of. A refactor that moved the
  ## optimum but left the post-processing alone would otherwise show up
  ## seven times over with no indication of where it started.
  ##
  ## `nlminb`'s status code and the gradient at stopping are recorded here
  ## and excluded from the comparison. See `.SHARED_NOT_COMPARED`.
  out$shared <- list(
    K = fit@K,
    dispersion = fit@dispersion,
    basis.par = fit@basisPar,
    objective = fit@convergence$objective,
    status = fit@convergence$status,
    gradient.norm = fit@convergence$gradient.norm,
    method.version = fit@methodVersion,
    merge.k = merged@K,
    merge.error = mergeError(merged),
    merge.version = merged@methodVersion,
    bb.dispersion = bbfit@dispersion,
    bb.status = bbfit@convergence$status,
    bb.gradient.norm = bbfit@convergence$gradient.norm,
    bb.version = bbfit@methodVersion
  )

  ## What the numbers were computed on. A tight comparison is only valid
  ## against the same linear algebra; see test-regression.R.
  out$platform <- c(platform = R.version$platform,
                    blas = unname(extSoftVersion()[["BLAS"]]))
  out
}

#' Compare a frozen fixture against a freshly computed one
#'
#' Returns one complaint per difference, so a run reports everything that
#' moved rather than only the first thing. Four kinds of difference are
#' distinguished, because the right response to each is different:
#'
#' \describe{
#'   \item{the set of tables}{An export appeared or disappeared. Refreeze
#'     deliberately.}
#'   \item{a table's shape}{A column was renamed, retyped, or the row
#'     count changed. Almost always unintended.}
#'   \item{a stamp}{`method_version` moved. Then the numbers are not
#'     comparable, by this package's own rule, so they are not compared
#'     and the refreeze is named instead.}
#'   \item{a number}{Same statistic, same shape, different answer. This is
#'     the regression the fixture exists for.}
#' }
#'
#' @param old The frozen list.
#' @param new The freshly computed list.
#' @param tolerance Relative band for numeric comparison.
#' Frozen `shared` fields that are recorded but never compared
#'
#' They describe how the optimizer stopped rather than the optimum it
#' stopped at, and they do not reproduce across linear algebra. Measured:
#' on aarch64-apple-darwin23 under R 4.6.2 the beta-binomial fit returns
#' `bb.dispersion` identical to darwin20's 46434.14 while `nlminb` reports
#' status 1 against darwin20's 0, with the gradient 0.023 higher. Comparing
#' them turns a platform into a regression.
#'
#' They stay in the fixture because "the fixture was frozen on a converged
#' fit" reads them, and that check is the reason this cohort was chosen.
.SHARED_NOT_COMPARED <- c("status", "gradient.norm",
                          "bb.status", "bb.gradient.norm")

.regressionCompare <- function(old, new, tolerance) {
  bad <- character(0L)
  if (!identical(sort(names(old)), sort(names(new)))) {
    return(sprintf(
      "the set of frozen tables changed: frozen only {%s}, current only {%s}",
      paste(setdiff(names(old), names(new)), collapse = ", "),
      paste(setdiff(names(new), names(old)), collapse = ", ")))
  }
  for (nm in setdiff(names(old), "platform")) {
    o <- old[[nm]]
    n <- new[[nm]]
    if (!is.data.frame(o)) {
      if (identical(nm, "shared")) {
        keep <- setdiff(names(o), .SHARED_NOT_COMPARED)
        o <- o[keep]
        n <- n[intersect(keep, names(n))]
      }
      cmp <- all.equal(o, n, tolerance = tolerance)
      if (!isTRUE(cmp)) {
        bad <- c(bad, sprintf("%s: %s", nm, paste(cmp, collapse = "; ")))
      }
      next
    }
    if (!identical(names(o), names(n))) {
      bad <- c(bad, sprintf("%s: columns were {%s}, are {%s}", nm,
                            paste(names(o), collapse = ", "),
                            paste(names(n), collapse = ", ")))
      next
    }
    if (!identical(nrow(o), nrow(n))) {
      bad <- c(bad, sprintf("%s: %d rows became %d", nm, nrow(o), nrow(n)))
      next
    }
    cls <- function(d) vapply(d, function(z) class(z)[1L], character(1L))
    if (!identical(cls(o), cls(n))) {
      moved <- names(o)[cls(o) != cls(n)]
      bad <- c(bad, sprintf("%s: column type changed for {%s}", nm,
                            paste(moved, collapse = ", ")))
      next
    }
    if ("method_version" %in% names(o) &&
        !identical(unique(o$method_version), unique(n$method_version))) {
      bad <- c(bad, sprintf(
        "%s: stamp was %s, is %s. The numbers are not comparable across
         stamps, so they were not compared. Refreeze.", nm,
        paste(unique(o$method_version), collapse = ","),
        paste(unique(n$method_version), collapse = ",")))
      next
    }
    for (col in names(o)) {
      cmp <- all.equal(o[[col]], n[[col]], tolerance = tolerance)
      if (!isTRUE(cmp)) {
        bad <- c(bad, sprintf("%s$%s: %s", nm, col,
                              paste(cmp, collapse = "; ")))
      }
    }
  }
  bad
}
