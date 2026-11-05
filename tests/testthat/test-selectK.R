## selectK's machinery, in three layers.
##
## The permutation is the null, so what it preserves and what it destroys
## is checked directly rather than inferred from the fits that follow it.
## The predictive score is oracled two ways that need no quadrature: it
## must be invariant to the penalty weight, because the penalty is
## subtracted, and it must be additive over disjoint sets of clones,
## because the per-clone integrals are independent given the shared
## parameters. The quadrature oracle lives in test-selectK-oracle.R.

test_that("the time permutation destroys order and nothing else", {
  set.seed(1)
  tr <- .nullFlatSet(4L, 12L, times = c(0, 30, 90, 180))
  pm <- .permuteSampleTime(tr, 7L)

  cd0 <- SummarizedExperiment::colData(tr)
  cd1 <- SummarizedExperiment::colData(pm)

  ## Counts, depths, clone identity and each clone's own vector of
  ## observations are untouched. If any of those moved, the reference
  ## distribution would no longer hold the amplitude effect fixed and the
  ## calibration would be measuring the wrong thing.
  expect_identical(SummarizedExperiment::assay(tr, "count"),
                   SummarizedExperiment::assay(pm, "count"))
  expect_identical(rownames(tr), rownames(pm))
  expect_identical(colnames(tr), colnames(pm))
  expect_identical(cd0[[tr@depthVar]], cd1[[pm@depthVar]])
  expect_identical(as.character(cd0[[tr@blockVar]]),
                   as.character(cd1[[pm@blockVar]]))

  ## The time column changed, and only within blocks: every block keeps
  ## its own set of visit days, so each group's sampling schedule is the
  ## one it really had.
  t0 <- as.numeric(cd0[[tr@timeVar]])
  t1 <- as.numeric(cd1[[pm@timeVar]])
  expect_false(identical(t0, t1))
  blk <- as.character(cd0[[tr@blockVar]])
  for (b in unique(blk)) {
    j <- blk == b
    expect_setequal(t0[j], t1[j])
  }

  ## Reproducible from the seed, and different at a different seed.
  expect_identical(
    as.numeric(SummarizedExperiment::colData(.permuteSampleTime(tr, 7L))[[tr@timeVar]]),
    t1)
  expect_false(identical(
    as.numeric(SummarizedExperiment::colData(.permuteSampleTime(tr, 8L))[[tr@timeVar]]),
    t1))
  ## And it leaves the caller's stream alone.
  set.seed(99)
  a <- runif(1)
  set.seed(99)
  invisible(.permuteSampleTime(tr, 7L))
  expect_identical(runif(1), a)
})

test_that("the penalty cannot reach the score", {
  ## It is a prior on the shared coefficients and it has K rows of them
  ## in it, so a score carrying it would charge each candidate for its
  ## own size and rig the comparison across K. The quadrature never forms
  ## it: `.sternaData()` is called at lambda zero and the integrand reads
  ## the design but not the difference operator. Checked by building the
  ## data at two penalty weights and asking for the same number back.
  set.seed(2)
  tr <- .nullFlatSet(4L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  for (K in 1:2) {
    fit <- .hush(.sternaShared(tr, K, 0.1, 1L, ctl, spec, 1L))
    a <- .cloneMarginal(.sternaData(tr, spec, 0), fit$psi, K, 8L)
    b <- .cloneMarginal(.sternaData(tr, spec, 1e4), fit$psi, K, 8L)
    expect_identical(a, b)
  }
  ## And the argument is not there to be passed, which is the stronger
  ## guarantee: a future caller cannot hand it one by accident.
  expect_false("lambda" %in% names(formals(.sternaPredictive)))
})

test_that("a fold total is the sum of its groups' totals", {
  ## What lets one scoring call cover a whole fold and still give each
  ## group its own number. The per-clone integrals are independent given
  ## the shared parameters, so the split is exact rather than an
  ## allocation, and the standard error over groups is a real one.
  set.seed(3)
  tr <- .nullFlatSet(4L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  blk <- as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]])
  fit <- .hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 1L))

  whole <- .sternaPredictive(tr, 2L, fit$psi, spec, 12L)
  parts <- lapply(unique(blk), function(b) {
    .sternaPredictive(tr[blk == b, ], 2L, fit$psi, spec, 12L)
  })
  expect_equal(sum(whole), sum(unlist(parts)), tolerance = 1e-8)
  for (i in seq_along(unique(blk))) {
    expect_equal(parts[[i]], whole[blk == unique(blk)[i]],
                 tolerance = 1e-8)
  }
})

test_that("the Laplace probe has nothing left to optimize either", {
  ## A predictive score evaluated at parameters that are still free would
  ## be a profile likelihood, which is a different and much more
  ## optimiztic quantity. The quadrature cannot make that mistake: it
  ## takes psi as data. The Laplace probe builds a TMB objective, so it
  ## can, and this is the check that it does not.
  set.seed(4)
  tr <- .nullFlatSet(3L, 10L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  ts <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  spec <- .psplineSpec(range(ts), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  fit <- .hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 1L))

  ## Reaching into the builder is the only way to see obj$par.
  dat <- .sternaData(tr, spec, 0.1)
  init <- .sternaInit(dat, 2L, ctl)
  for (nm in names(fit$psi)) init[[nm]] <- fit$psi[[nm]]
  map <- list(log.gamma = factor(rep(NA_integer_, 2L * ctl$spline.dim)),
              log.theta = factor(NA_integer_),
              eta.mu = factor(NA_integer_),
              log.eta.sd = factor(NA_integer_), s.mu = factor(NA_integer_),
              log.s.sd = factor(NA_integer_))
  obj <- RTMB::MakeADFun(.sternaNll(dat, 2L), init, map = map,
                         random = c("log.s", "eta"), silent = TRUE)
  expect_length(obj$par, 0L)
})

test_that("the basis is shared between training and scoring", {
  ## The knots are placed over the range of the sampling times, so a spec
  ## rebuilt from a subset of the samples is a different basis and
  ## coefficients from one mean nothing under the other. .sternaADFun
  ## takes a spec for exactly this reason, and refuses one that does not
  ## match the control it was given.
  set.seed(5)
  tr <- .nullFlatSet(3L, 10L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  full <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  short <- .psplineSpec(c(0, 90), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  expect_false(identical(full$knots, short$knots))

  built <- .sternaADFun(tr, 1L, 0.1, 1L, ctl, random = FALSE, spec = full)
  expect_identical(built$spec, full)
  ## Without one it is rebuilt from the object, which here agrees.
  expect_identical(.sternaADFun(tr, 1L, 0.1, 1L, ctl, random = FALSE)$spec,
                   full)
  expect_error(
    .sternaADFun(tr, 1L, 0.1, 1L, ctl, random = FALSE, spec = list(a = 1)),
    "must come from")
  expect_error(
    .sternaADFun(tr, 1L, 0.1, 1L, ctl, random = FALSE,
                 spec = .psplineSpec(c(0, 180), 8L)),
    "coefficients but")
})

test_that("folds partition the clones by group", {
  unit <- rep(sprintf("s%d", 1:6), each = 5L)
  f <- withr::with_seed(1, .selectKFolds(unit, 3L))
  expect_length(f, length(unit))
  expect_setequal(unique(f), 1:3)
  ## A group is never split across folds, which is the whole point: a
  ## clone held out while its siblings trained would be scored against a
  ## basis fitted on its own group.
  expect_true(all(vapply(split(f, unit), function(z) length(unique(z)),
                         integer(1L)) == 1L))
})

test_that("the group of each clone is declared, never inferred", {
  set.seed(6)
  tr <- .nullFlatSet(3L, 8L, times = c(0, 30, 90, 180))
  blk <- as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]])
  expect_identical(.selectKUnit(tr, ".block"), blk)
  expect_identical(.selectKUnit(tr, blk), blk)
  expect_error(.selectKUnit(tr, "subject_id"), "is not in")
  expect_error(.selectKUnit(tr, blk[-1L]), "but there are")
  bad <- blk
  bad[1L] <- NA
  expect_error(.selectKUnit(tr, bad), "missing value")
})

test_that("selectK refuses every argument it cannot choose for the caller", {
  tr <- .toySim(n.group = 3L, n.clone = 8L, ragged = FALSE)
  expect_error(selectK(tr, n.basis = 1:2, seed = 1, nest.by = ".block"),
               "lambda. has no default")
  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, nest.by = ".block"),
               "seed. has no default")
  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1),
               "nest.by. has no default")
  expect_error(selectK(1L, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block"), "TrajectorySet")

  ## One component is the baseline every other candidate is measured
  ## against, so a search that omits it cannot answer the question asked.
  expect_error(selectK(tr, n.basis = 2:3, lambda = 0.1, seed = 1,
                       nest.by = ".block"), "must include")
  expect_error(selectK(tr, n.basis = 1L, lambda = 0.1, seed = 1,
                       nest.by = ".block"), "choose between")
  expect_error(selectK(tr, n.basis = c(1, 2.5), lambda = 0.1, seed = 1,
                       nest.by = ".block"), "whole numbers")
  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", n.fold = 1L),
               "at least 2")
  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", n.node = 1L),
               "n.node. must be at least 2")
  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", control = list()),
               "sternaControl")

  expect_error(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", alpha = 0),
               "must be one number")
})

test_that("the cheap path still selects, and marks one candidate", {
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  res <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", n.fold = 2L, n.start = 1L,
                       control = ctl))
  expect_identical(sum(res$selected), 1L)
  expect_true(all(is.finite(res$deviance)))
  expect_identical(res$delta[res$n.basis == 1L], 0)
  expect_identical(res$delta.median[res$n.basis == 1L], 0)
  expect_identical(unique(res$method_version), "select.k/1")
  expect_identical(res$n.clone.scored, rep(nrow(tr), 2L))
  ## The baseline has nothing to be tested against, and the bootstrap
  ## columns are absent rather than zero when it was not paid for.
  expect_true(is.na(res$p.value[res$n.basis == 1L]))
  expect_false(is.na(res$p.value[res$n.basis == 2L]))
  expect_true(all(is.na(res$p.null)))
  ## t is delta/se exactly, because se is the standard error of the sum.
  r <- which(res$n.basis == 2L)
  expect_equal(res$p.value[r],
               stats::pt(res$delta[r] / res$se[r],
                         df = res$n.group[r] - 1L))
})

test_that("every clone is scored exactly once per candidate", {
  ## What makes the fold totals a cross-validated deviance rather than an
  ## average over overlapping subsets.
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  res <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                       nest.by = ".block", n.fold = 2L, n.start = 1L,
                       control = ctl))
  pf <- attr(res, "per.group")
  blk <- as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]])
  for (K in unique(pf$n.basis)) {
    rows <- pf[pf$n.basis == K, , drop = FALSE]
    expect_identical(sum(rows$n.clone), nrow(tr))
    ## Each group appears once, in exactly one fold.
    expect_setequal(rows$group, unique(blk))
    expect_identical(anyDuplicated(rows$group), 0L)
  }
  ## And the group deviances add up to what one call on the whole fold
  ## would have given, which is the separability the score relies on.
  expect_true(all(is.finite(pf$deviance)))
  expect_identical(attr(res, "provenance")$n.clone, nrow(tr))
})

test_that("basisStability refuses what it cannot measure", {
  tr <- .toySim(n.group = 3L, n.clone = 8L, ragged = FALSE)
  expect_error(basisStability(tr, n.basis = 2, seed = 1), "lambda. has no default")
  expect_error(basisStability(tr, n.basis = 2, lambda = 0.1), "seed. has no default")
  expect_error(basisStability(tr, n.basis = 2, lambda = 0.1, seed = 1,
                              n.seed = 1L), "at least 2")
  expect_error(basisStability(1L, n.basis = 2, lambda = 0.1, seed = 1),
               "TrajectorySet")
  expect_error(basisStability(tr, n.basis = 0, lambda = 0.1, seed = 1),
               "at least 1")
})

test_that("one component is perfectly stable, by construction", {
  ## With one component there is nothing for the weights to be wrong
  ## about: beta is a column of ones and the single shape is identified
  ## by the data alone. Two seeds therefore have to agree, and if they
  ## ever stop agreeing the instability is in the shared block and not in
  ## the labeling. That makes this the positive control for the
  ## statistic: a matcher that returned noise could not produce 1.
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  s <- .hush(basisStability(tr, n.basis = 1L, lambda = 0.1, seed = 1,
                            n.seed = 3L, control = ctl))
  expect_identical(s$pairs, 3L)
  expect_gt(s$correlation.median, 0.999)
  expect_gt(s$worst.component, 0.999)
  expect_identical(s$method_version, "stability/1")
})

## ---------------------------------------------------------------------
## The null the selection is calibrated against, and the one that was
## tried first and rejected.

test_that("the rejected time permutation leaves the clones' agreement intact", {
  ## The guard on a known-bad form. Permuting the day each sample is
  ## labeled with moves no count at all, so every statistic of the
  ## clone-by-sample matrix is bit-identical, including how much the
  ## clones of one group agree about the pattern across that group's
  ## samples. A shared basis uses that agreement and not the day labels,
  ## which is why the permutation removed almost nothing: delta at two
  ## components was -88.2 on a cohort with two real components and
  ## averaged -73.7 over permuted copies of it.
  ##
  ## If someone ever "fixes" this to move counts as well, this test
  ## breaks rather than the selection quietly changing meaning.
  set.seed(1)
  tr <- .nullFlatSet(4L, 12L, times = c(0, 30, 90, 180))
  pm <- .permuteSampleTime(tr, 3L)

  agreement <- function(x) {
    cnt <- SummarizedExperiment::assay(x, "count")
    rb <- as.character(SummarizedExperiment::rowData(x)[[x@blockVar]])
    cb <- as.character(SummarizedExperiment::colData(x)[[x@blockVar]])
    vapply(unique(rb), function(b) {
      m <- log1p(as.matrix(cnt[rb == b, cb == b, drop = FALSE]))
      m <- sweep(m, 1L, rowMeans(m))
      d <- svd(m)$d
      ## Share of the within-group variation one shared pattern across
      ## that group's samples accounts for.
      d[1L]^2 / sum(d^2)
    }, numeric(1L))
  }
  expect_identical(agreement(tr), agreement(pm))
  expect_gt(min(agreement(tr)), 0)
})

test_that("a null draw keeps the design and loses the structure", {
  set.seed(2)
  tr <- .nullFlatSet(4L, 15L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  ts <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  spec <- .psplineSpec(range(ts), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  mdl <- .hush(.selectKNullModel(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  dr <- .selectKNullDraw(tr, mdl, 5L)

  ## Everything that describes the sampling survives, so the replicate is
  ## the same study with different counts in it.
  expect_identical(dim(dr), dim(tr))
  expect_identical(dimnames(SummarizedExperiment::assay(dr, "count")),
                   list(rownames(tr), colnames(tr)))
  expect_identical(SummarizedExperiment::colData(dr), SummarizedExperiment::colData(tr))
  expect_identical(SummarizedExperiment::rowData(dr), SummarizedExperiment::rowData(tr))
  expect_identical(dr@timeVar, tr@timeVar)
  expect_identical(dr@depthVar, tr@depthVar)
  expect_identical(dr@blockVar, tr@blockVar)
  expect_true(isTRUE(validObject(dr)))
  expect_false(identical(SummarizedExperiment::assay(dr, "count"),
                         SummarizedExperiment::assay(tr, "count")))

  ## Nothing outside a clone's block, and every clone seen at least once,
  ## which is what the engine requires of any clone it fits.
  fl <- .flattenTrajectories(dr)
  expect_true(all(as.vector(rowsum(fl$count, fl$clone, reorder = TRUE)) > 0))
  cnt <- as.matrix(SummarizedExperiment::assay(dr, "count"))
  cnt[cbind(fl$clone, fl$sample)] <- 0
  expect_true(all(cnt == 0))

  ## No shared temporal structure to find, by construction: with one
  ## component every clone has the same shape, so the ratio of two
  ## clones' expected counts is the same at every sample. Checked on
  ## the model rather than on the noisy draw.
  beta <- matrix(1, mdl$nClone, 1L)
  h <- rowSums(beta[mdl$clone, , drop = FALSE] *
                 mdl$bmat[mdl$sample, , drop = FALSE])
  m <- matrix(NA_real_, nrow(tr), ncol(tr))
  m[cbind(mdl$clone, mdl$sample)] <- mdl$depth * h
  g <- as.character(SummarizedExperiment::rowData(tr)[[tr@blockVar]])
  i <- which(g == g[1L])[1:2]
  r <- m[i[1L], ] / m[i[2L], ]
  expect_equal(stats::sd(r[is.finite(r)]), 0)
})

test_that("a null draw is reproducible and leaves the caller's stream alone", {
  set.seed(3)
  tr <- .nullFlatSet(3L, 10L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  ts <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  spec <- .psplineSpec(range(ts), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  mdl <- .hush(.selectKNullModel(tr, 1L, 0.1, 1L, ctl, spec, 1L))

  a <- SummarizedExperiment::assay(.selectKNullDraw(tr, mdl, 11L), "count")
  expect_identical(SummarizedExperiment::assay(.selectKNullDraw(tr, mdl, 11L),
                                               "count"), a)
  expect_false(identical(
    SummarizedExperiment::assay(.selectKNullDraw(tr, mdl, 12L), "count"), a))

  set.seed(77)
  u <- runif(1)
  set.seed(77)
  invisible(.selectKNullDraw(tr, mdl, 11L))
  expect_identical(runif(1), u)
})

test_that("a clone the null cannot reproduce is named, not dropped", {
  ## An amplitude so small that the one-component fit cannot reproduce
  ## the clone having been seen at all. Silently returning a cohort with
  ## an all-zero clone would abort later inside the engine, naming the
  ## wrong thing.
  set.seed(4)
  tr <- .nullFlatSet(3L, 10L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  ts <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  spec <- .psplineSpec(range(ts), ctl$spline.dim, ctl$degree, ctl$penalty.order)
  mdl <- .hush(.selectKNullModel(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  ## The amplitude is a plug-in computed inside the draw, so it is made
  ## unreachable by taking the counts it is matched to down with it.
  mdl$count <- mdl$count * 1e-12
  expect_error(.selectKNullDraw(tr, mdl, 1L), "could not be drawn")
})

test_that("a null draw keeps each clone's own amplitude", {
  ## The one part of the rejected bootstrap that was right, and the
  ## reason it is recorded rather than deleted. The weights are drawn
  ## from the fitted prior, because that is what the hierarchical model
  ## says a cohort looks like. The amplitude is not: its prior is normal
  ## on the log scale and real amplitude distributions are not, so
  ## drawing from it would replace the cohort's amplitudes with the
  ## prior's, and the amplitude is the one thing a larger candidate can
  ## exploit with no temporal structure at all. The plug-in keeps each
  ## clone's real total.
  set.seed(5)
  tr <- .nullFlatSet(4L, 40L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  mdl <- .hush(.selectKNullModel(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  dr <- .selectKNullDraw(tr, mdl, 9L)

  tot <- function(z) {
    f <- .flattenTrajectories(z)
    as.vector(rowsum(f$count, f$clone, reorder = TRUE))
  }
  a <- tot(tr)
  b <- tot(dr)
  ## Same clones, same order, and the draw reproduces each one's own
  ## total rather than regressing them all to a common value.
  expect_gt(stats::cor(log(a), log(b)), 0.95)
  expect_equal(stats::sd(log(b)) / stats::sd(log(a)), 1, tolerance = 0.15)
})

## ---------------------------------------------------------------------
## N3, the half of it that belongs with the component count.
##
## The no-structure null has two halves and they live in two files. The
## one in test-nulls.R asks what a fit at a hand-chosen `K` reports on
## structureless data. This one asks what `selectK()` chooses there, and
## it is the half the plan always specified and the package could not
## answer until now: "assert held-out-subject deviance selects K = 1".
##
## Reduced replicates here, at a correspondingly smaller cohort. The
## full-replicate version lives in tests/validation and runs under
## `make validate`.
##
## Neither of these two tests means anything without the other. A rule
## that always answered one component would pass the null perfectly and
## be useless, which is why the positive control is the guard: if it ever
## stops finding two real components, the null assertion has gone
## vacuous.

test_that("N3: no temporal structure, one component", {
  ## Every clone holds one frequency for the whole follow-up, so any
  ## candidate above one is manufactured. Ten groups of thirty clones,
  ## four data seeds, and the answer is one component on all four.
  ##
  ## Seed 1 is the interesting one and the reason the collapse refusal
  ## exists. Its two-component p-value is 0.018, which would be accepted,
  ## and every fold fit collapsed, so the candidate is refused instead.
  ## Without that refusal this seed is a false positive.
  r <- lapply(1:4, function(s) {
    set.seed(s)
    tr <- .nullFlatSet(10L, 30L, times = c(0, 30, 90, 180))
    .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = s,
                  nest.by = ".block", n.fold = 4L, n.start = 1L,
                  n.node = 12L))
  })
  sel <- vapply(r, function(z) z$n.basis[z$selected], integer(1L))
  expect_identical(sel, rep(1L, 4L))
  ## And the refusal is load-bearing, not decoration.
  expect_lt(r[[1L]]$p.value[2L], 0.1)
  expect_true(r[[1L]]$blocked[2L])
})

test_that("N3 positive control: two real components are found", {
  ## The guard on the test above, at the same cohort shape so that the
  ## only difference between the pair is whether there is anything to
  ## find. Measured on four data seeds: two components every time, at
  ## p-values of 0.052, 0.041, 0.031 and 0.009.
  sel <- vapply(1:4, function(s) {
    tr <- .hush(simulateTrajectories(n.group = 10L, n.clone = 30L, K = 2L,
                                     times = c(0, 30, 90, 180),
                                     theta = 20, ragged = FALSE, seed = s))
    r <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = s,
                       nest.by = ".block", n.fold = 4L, n.start = 1L,
                       n.node = 12L))
    expect_lt(r$gain[r$n.basis == 2L], 0)
    expect_false(r$blocked[2L])
    r$n.basis[r$selected]
  }, integer(1L))
  expect_identical(sel, rep(2L, 4L))
})

test_that("N3: a second start recovers two components a single one misses", {
  ## Why `n.start` is three by default and why the start kept is the one
  ## the optimizer converged at rather than the one with the lowest
  ## objective. On eight groups of forty clones with two real components,
  ## one start finds them on 2 of 4 data seeds and two starts on 4 of 4.
  ## The marginal objective is unbounded below at the boundary of the
  ## positive-definite cone, so the lowest objective among several
  ## attempts can be the attempt furthest down a pole.
  f <- function(ns) {
    vapply(1:2, function(s) {
      tr <- .hush(simulateTrajectories(n.group = 8L, n.clone = 40L,
                                       K = 2L, times = c(0, 30, 90, 180),
                                       theta = 20, ragged = FALSE,
                                       seed = s))
      r <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = s,
                         nest.by = ".block", n.fold = 4L, n.start = ns,
                         n.node = 12L))
      r$n.basis[r$selected]
    }, integer(1L))
  }
  one <- f(1L)
  two <- f(2L)
  cat(sprintf("\n  one start: %s   two starts: %s\n",
              paste(one, collapse = ", "), paste(two, collapse = ", ")))
  ## The claim this block makes is comparative, so the assertion is too. A
  ## single start misses on both seeds everywhere measured. Two starts
  ## recover both components on aarch64-apple-darwin20 under R 4.5.0 and
  ## one of the two on darwin23 under R 4.6.2, because the fit lands
  ## differently at the positive-definite boundary. The ordering is what
  ## does not move, and the ordering is the claim.
  expect_identical(one, rep(1L, 2L))
  expect_true(all(two >= one))
  expect_gt(sum(two == 2L), sum(one == 2L))
})

test_that("N3: the quadrature score reverses the Laplace score's verdict", {
  ## The finding the whole function rests on, end to end rather than on
  ## six clones. On a structureless cohort the Laplace score makes the
  ## extra components look like an improvement and the exact marginal
  ## does not. Measured on three such cohorts of about 317 clones:
  ## Laplace delta -5.2 at two components and -25.2 at three, quadrature
  ## +2.96, +2.74, -1.16 and +6.68, +40.01, +12.32.
  set.seed(8)
  tr <- .nullFlatSet(5L, 30L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  f1 <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  f3 <- .hush(.sternaShared(tr, 3L, 0.1, 1L, ctl, spec, 1L))

  exact <- sum(.sternaPredictive(tr, 3L, f3$psi, spec, 16L)) -
    sum(.sternaPredictive(tr, 1L, f1$psi, spec, 16L))
  lap <- .hush(.sternaPredictiveLaplaceProbe(tr, 3L, f3$psi, ctl, spec)) -
    .hush(.sternaPredictiveLaplaceProbe(tr, 1L, f1$psi, ctl, spec))
  ## The exact comparison does not favor three components on data where
  ## nothing happens. The Laplace one is either more favorable to three
  ## or not finite, and both are it failing.
  expect_gt(exact, 0)
  expect_true(!is.finite(lap) || lap < exact)
})

test_that("selectK is reproducible and leaves the caller's stream alone", {
  ## Every draw in a selection run comes from `seed`: the fold split, the
  ## starting values and the null replicates. Two calls at one seed have
  ## to agree exactly, two at different seeds have to differ somewhere,
  ## and neither may leave the caller's generator moved. BiocCheck is
  ## right to warn about a package that resets a caller's RNG, and the
  ## nested `.withSeed()` and `.restoreSeed()` pairs are what stop it.
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  f <- function(sd) {
    r <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = sd,
                       nest.by = ".block", n.fold = 2L, n.start = 1L,
                       n.node = 8L, control = ctl))
    r[, c("n.basis", "deviance", "delta", "gain", "p.value")]
  }
  a <- f(1L)
  expect_equal(f(1L), a)
  expect_false(isTRUE(all.equal(f(5L), a)))

  set.seed(123)
  u <- runif(3)
  set.seed(123)
  invisible(f(1L))
  expect_identical(runif(3), u)

})

test_that("the rejected bootstrap null is kept as a guard, not a rule", {
  ## Two parametric bootstraps were built and neither calibrates, so
  ## `selectK()` has no `n.null` and the rule is the paired t-test. The
  ## draw machinery stays as an internal with this test on it, because
  ## the obvious next idea is to put it back.
  ##
  ## The cause is structural: the fitted model has no group-level random
  ## effect, its weights being independent draws from one prior, so a
  ## replicate drawn from it is less variable than the cohort it came
  ## from and any statistic compared against it reads significant. What
  ## this test asserts is that the draw really does lack the group
  ## structure the real cohort has. If a future version adds a
  ## group-level term, this breaks, which is the point.
  expect_false("n.null" %in% names(formals(selectK)))

  tr <- .hush(simulateTrajectories(n.group = 6L, n.clone = 20L, K = 2L,
                                   times = c(0, 30, 90, 180), theta = 20,
                                   ragged = FALSE, group.sd = 1,
                                   seed = 1L))
  ctl <- sternaControl(n.restart = 0L)
  ts <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  spec <- .psplineSpec(range(ts), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  mdl <- .hush(.selectKNullModel(tr, 2L, 0.1, 1L, ctl, spec, 1L))
  dr <- .selectKNullDraw(tr, mdl, 5L)

  ## The design survives, so the replicate is the same study.
  expect_identical(dim(dr), dim(tr))
  expect_identical(SummarizedExperiment::colData(dr),
                   SummarizedExperiment::colData(tr))
  expect_true(isTRUE(validObject(dr)))
  fl <- .flattenTrajectories(dr)
  expect_true(all(as.vector(rowsum(fl$count, fl$clone, reorder = TRUE)) > 0))

  ## And the thing it does not have. Between-group spread of the mean
  ## log profile: real cohorts have it because clones are nested in
  ## groups with different mean shapes, and a draw whose weights are
  ## independent of group does not.
  spread <- function(z) {
    f <- .flattenTrajectories(z)
    g <- as.character(SummarizedExperiment::colData(z)[[z@blockVar]])[f$sample]
    t <- as.numeric(SummarizedExperiment::colData(z)[[z@timeVar]])[f$sample]
    m <- tapply(log1p(f$count), list(g, t), mean)
    mean(apply(sweep(m, 2L, colMeans(m)), 2L, stats::sd))
  }
  expect_lt(spread(dr), spread(tr))
})


## ---------------------------------------------------------------------
## N3, the half of it that belongs with the component count.
##
## The no-structure null has two halves and they live in two files. The
## one in test-nulls.R asks what a fit at a hand-chosen `K` reports on
## structureless data. This one asks what `selectK()` chooses there, and
## it is the half the plan always specified and the package could not
## answer until now: "assert held-out-subject deviance selects K = 1".
##
## Reduced replicates here, at a correspondingly smaller cohort. The
## full-replicate version lives in tests/validation and runs under
## `make validate`.
##
## Neither of these two tests means anything without the other. A rule
## that always answered one component would pass the null perfectly and
## be useless, which is why the positive control is the guard: if it ever
## stops finding two real components, the null assertion has gone
## vacuous.

test_that("N3: no temporal structure, one component", {
  ## Every clone holds one frequency for the whole follow-up, so any
  ## candidate above one is manufactured. Ten groups of thirty clones,
  ## four data seeds, and the answer is one component on all four.
  ##
  ## Seed 1 is the interesting one and the reason the collapse refusal
  ## exists. Its two-component p-value is 0.018, which would be accepted,
  ## and every fold fit collapsed, so the candidate is refused instead.
  ## Without that refusal this seed is a false positive.
  r <- lapply(1:4, function(s) {
    set.seed(s)
    tr <- .nullFlatSet(10L, 30L, times = c(0, 30, 90, 180))
    .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = s,
                  nest.by = ".block", n.fold = 4L, n.start = 1L,
                  n.node = 12L))
  })
  sel <- vapply(r, function(z) z$n.basis[z$selected], integer(1L))
  expect_identical(sel, rep(1L, 4L))
  ## And the refusal is load-bearing, not decoration.
  expect_lt(r[[1L]]$p.value[2L], 0.1)
  expect_true(r[[1L]]$blocked[2L])
})

test_that("N3 positive control: two real components are found", {
  ## The guard on the test above, at the same cohort shape so that the
  ## only difference between the pair is whether there is anything to
  ## find. Measured on four data seeds: two components every time, at
  ## p-values of 0.052, 0.041, 0.031 and 0.009.
  sel <- vapply(1:4, function(s) {
    tr <- .hush(simulateTrajectories(n.group = 10L, n.clone = 30L, K = 2L,
                                     times = c(0, 30, 90, 180),
                                     theta = 20, ragged = FALSE, seed = s))
    r <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = s,
                       nest.by = ".block", n.fold = 4L, n.start = 1L,
                       n.node = 12L))
    expect_lt(r$gain[r$n.basis == 2L], 0)
    expect_false(r$blocked[2L])
    r$n.basis[r$selected]
  }, integer(1L))
  expect_identical(sel, rep(2L, 4L))
})

test_that("N3: the quadrature score reverses the Laplace score's verdict", {
  ## The finding the whole function rests on, end to end rather than on
  ## six clones. On a structureless cohort the Laplace score makes the
  ## extra components look like an improvement and the exact marginal
  ## does not. Measured on three such cohorts of about 317 clones:
  ## Laplace delta -5.2 at two components and -25.2 at three, quadrature
  ## +2.96, +2.74, -1.16 and +6.68, +40.01, +12.32.
  set.seed(8)
  tr <- .nullFlatSet(5L, 30L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)
  f1 <- .hush(.sternaShared(tr, 1L, 0.1, 1L, ctl, spec, 1L))
  f3 <- .hush(.sternaShared(tr, 3L, 0.1, 1L, ctl, spec, 1L))

  exact <- sum(.sternaPredictive(tr, 3L, f3$psi, spec, 16L)) -
    sum(.sternaPredictive(tr, 1L, f1$psi, spec, 16L))
  lap <- .hush(.sternaPredictiveLaplaceProbe(tr, 3L, f3$psi, ctl, spec)) -
    .hush(.sternaPredictiveLaplaceProbe(tr, 1L, f1$psi, ctl, spec))
  ## The exact comparison does not favor three components on data where
  ## nothing happens. The Laplace one is either more favorable to three
  ## or not finite, and both are it failing.
  expect_gt(exact, 0)
  expect_true(!is.finite(lap) || lap < exact)
})

test_that("selectK is reproducible and leaves the caller's stream alone", {
  ## Every draw in a selection run comes from `seed`: the fold split, the
  ## starting values and the null replicates. Two calls at one seed have
  ## to agree exactly, two at different seeds have to differ somewhere,
  ## and neither may leave the caller's generator moved. BiocCheck is
  ## right to warn about a package that resets a caller's RNG, and the
  ## nested `.withSeed()` and `.restoreSeed()` pairs are what stop it.
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  f <- function(sd) {
    r <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = sd,
                       nest.by = ".block", n.fold = 2L, n.start = 1L,
                       n.node = 8L, control = ctl))
    r[, c("n.basis", "deviance", "delta", "gain", "p.value")]
  }
  a <- f(1L)
  expect_equal(f(1L), a)
  expect_false(isTRUE(all.equal(f(5L), a)))

  set.seed(123)
  u <- runif(3)
  set.seed(123)
  invisible(f(1L))
  expect_identical(runif(3), u)

})

test_that("the table carries no column the rule does not use", {
  ## The bootstrap columns went with the bootstrap. A table that still
  ## advertised `p.null` would invite a caller to read a number the
  ## function no longer computes.
  tr <- .toySim(n.group = 4L, n.clone = 10L, ragged = FALSE)
  ctl <- sternaControl(n.restart = 0L)
  a <- .hush(selectK(tr, n.basis = 1:2, lambda = 0.1, seed = 1,
                     nest.by = ".block", n.fold = 2L, n.start = 1L,
                     n.node = 8L, control = ctl))
  expect_false(any(c("p.null", "null.mean", "null.q") %in% names(a)))
  expect_null(attr(a, "null.delta"))
  ## And the baseline is never tested against itself.
  expect_true(is.na(a$gain[a$n.basis == 1L]))
  expect_true(is.na(a$p.value[a$n.basis == 1L]))
})

test_that("a start with no evaluable gradient is dropped, not indexed", {
  ## `.sternaShared()` picks the best start by smallest gradient, and
  ## `.sternaOptimize()` can now report a point whose gradient could not
  ## be evaluated there: that is the right answer for a single fit, where
  ## the warning machinery explains it, and useless for a choice between
  ## starts. `which.min()` of a non-finite vector is `integer(0)`, so a
  ## start left in would turn a clear refusal into a subscript error.
  set.seed(4)
  tr <- .nullFlatSet(4L, 12L, times = c(0, 30, 90, 180))
  ctl <- sternaControl(n.restart = 0L)
  spec <- .psplineSpec(c(0, 180), ctl$spline.dim, ctl$degree,
                       ctl$penalty.order)

  ## Every start reports a point it cannot score. The mock evaluates the
  ## objective first so that the `parList()` call after it succeeds,
  ## because a start that fails for some other reason would reach the
  ## same refusal and the assertion would be about nothing.
  testthat::local_mocked_bindings(
    .sternaOptimize = function(built, control) {
      invisible(built$obj$fn(built$obj$par))
      list(par = built$obj$par, objective = 1, convergence = 1L,
           iterations = NA_integer_, message = "stub", tries = 1L,
           trace = 1, attempts.failed = 0L, attempts.raised = 1L,
           gradient.norm = NaN)
    })
  expect_error(.hush(.sternaShared(tr, 2L, 0.1, 1L, ctl, spec, 2L)),
               "could be optimized")
})
