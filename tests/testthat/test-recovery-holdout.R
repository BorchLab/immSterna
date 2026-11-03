## Recovery on clones the shared basis never saw.
##
## The harness scored a fit on the clones it was fitted to, which answers
## "can this model describe these clones" rather than "does it recover the
## truth". A shared basis is built from every clone at once, so a clone's
## own data helped build the thing being scored against it.
##
## This file asserts the mechanics and the level. The measurement that
## justifies splitting by GROUP rather than by clone needs ten seeds and a
## sign test, so it lives in tests/validation/test-recovery-full.R; the
## numbers it produced are quoted below because they are the reason the
## default is `by = "group"`.

.holdoutSet <- function(seed = 1L, group.sd = 1.5, n.group = 8L,
                        n.clone = 30L) {
  .hush(simulateTrajectories(n.group = n.group, n.clone = n.clone, K = 2L,
                             times = c(0, 14, 30, 60, 90, 180), theta = 20,
                             ragged = FALSE, seed = seed,
                             group.sd = group.sd))
}

test_that("held-out recovery reports what it says it reports", {
  tr <- .holdoutSet(1L)
  got <- .hush(.recoveryHoldout(tr, K = 2L, lambda = 1, seed = 101L,
                                nest.by = ".block", holdout = 0.25))
  expect_s3_class(got, "data.frame")
  expect_identical(nrow(got), 1L)
  expect_identical(unique(got$method_version), "recovery.holdout/1")
  ## In-sample recovery and held-out recovery are not the same statistic,
  ## so they do not share a stamp.
  expect_false(identical(got$method_version, .methodVersion("recovery")))

  expect_identical(got$split, "group")
  expect_identical(got$K.fit, 2L)
  expect_identical(got$K.true, 2L)
  ## Whole groups, and not all of them.
  expect_gt(got$n.group.test, 0L)
  expect_lt(got$n.group.test, got$n.group)
  expect_identical(got$n.clone.train + got$n.clone.test, nrow(tr))
  ## At least the fraction asked for, since whole groups overshoot.
  expect_gte(got$n.clone.test / nrow(tr), 0.25)
})

test_that("the held-out clones really are held out of the basis", {
  ## The property the whole file rests on. Two runs that differ only in
  ## which groups are held out must give different shared parameters,
  ## because the basis is fitted on the complement.
  tr <- .holdoutSet(1L)
  a <- .hush(.recoveryHoldout(tr, 2L, 1, 101L, ".block", holdout = 0.25))
  b <- .hush(.recoveryHoldout(tr, 2L, 1, 999L, ".block", holdout = 0.25))
  ## Different seed, so a different draw of groups, so a different
  ## training set and a different basis.
  expect_false(isTRUE(all.equal(a$basis.cor.min, b$basis.cor.min)))

  ## And the same seed is the same split, so the harness is reproducible.
  a2 <- .hush(.recoveryHoldout(tr, 2L, 1, 101L, ".block", holdout = 0.25))
  expect_equal(a$mu.cor, a2$mu.cor)
  expect_identical(a$n.clone.test, a2$n.clone.test)

  ## The caller's random stream is left alone, as everywhere in this
  ## package.
  set.seed(99)
  want <- stats::runif(3L)
  set.seed(99)
  invisible(.hush(.recoveryHoldout(tr, 2L, 1, 101L, ".block",
                                   holdout = 0.25)))
  expect_identical(stats::runif(3L), want)
})

test_that("what recovers out of sample is the mean trajectory", {
  ## The same answer as the in-sample test, and it has to be: the
  ## components are only weakly identified by the convex-hull result in
  ## test-identifiability.R, so the mean trajectory is the number to read
  ## whether or not the clones were held out.
  ##
  ## Measured over ten seeds at two levels of between-group variation:
  ## mean-trajectory correlation 0.976 at `group.sd = 0` and 0.932 at
  ## 1.5, amplitude correlation 0.971 and 0.967. The components run from
  ## -0.14 to 0.80 on the worst-matched pair across the same runs.
  skip_on_cran()
  for (sd in 1:2) {
    tr <- .holdoutSet(sd)
    got <- .hush(.recoveryHoldout(tr, 2L, 1, 100L + sd, ".block",
                                  holdout = 0.25))
    lab <- sprintf("seed %d", sd)
    expect_gt(got$mu.cor, 0.85, label = lab)
    expect_gt(got$amplitude.cor, 0.85, label = lab)
    ## And the gap is still there out of sample. If the components ever
    ## recover as well as the means, the model changed and somebody has
    ## to find out why rather than absorb it.
    expect_lt(got$basis.cor.min, got$mu.cor, label = lab)
    expect_identical(got$n.unmatched, 0L, label = lab)
    cat(sprintf("\n  seed %d: mu.cor %.4f  amplitude.cor %.4f  basis.cor.min %+.4f  (%d of %d clones held out)\n",
                sd, got$mu.cor, got$amplitude.cor, got$basis.cor.min,
                got$n.clone.test, nrow(tr)))
  }
})

test_that("a clone split can be sized to match a group split exactly", {
  ## The comparison in the validation file depends on this. An unmatched
  ## comparison is what the first version of that measurement did, and it
  ## reported a leak of -0.134 that was the test-set size talking: taking
  ## whole groups overshot 25 percent and held out 84 clones against the
  ## clone split's 56, so the group split also had a smaller training set
  ## and therefore a worse basis, which is the thing being scored.
  tr <- .holdoutSet(1L)
  g <- .hush(.recoveryHoldout(tr, 2L, 1, 101L, ".block", holdout = 0.25,
                              by = "group"))
  c0 <- .hush(.recoveryHoldout(tr, 2L, 1, 101L, ".block",
                               holdout = g$n.clone.test / nrow(tr),
                               by = "clone"))
  expect_identical(c0$n.clone.test, g$n.clone.test)
  expect_identical(c0$split, "clone")
  ## A clone split has no group count to report, because it did not use
  ## one, and saying NA beats saying something true of another split.
  expect_true(is.na(c0$n.group.test))
  expect_identical(c0$n.group, g$n.group)
})

test_that("held-out recovery refuses what it cannot score", {
  tr <- .holdoutSet(1L)
  expect_error(.recoveryHoldout("not a set", 2L, 1, 1L, ".block"),
               "TrajectorySet")
  ## A set with no truth has nothing to recover.
  bare <- tr
  S4Vectors::metadata(bare) <- list()
  expect_error(.recoveryHoldout(bare, 2L, 1, 1L, ".block"),
               "carries no truth")
  ## Two groups leave one to fit a basis on.
  small <- .hush(simulateTrajectories(n.group = 2L, n.clone = 20L, K = 2L,
                                      times = c(0, 30, 90, 180), seed = 1L,
                                      ragged = FALSE))
  expect_error(.recoveryHoldout(small, 2L, 1, 1L, ".block"),
               "at least three groups")
  ## A fraction outside the unit interval, and one that would take
  ## everything.
  expect_error(.recoveryHoldout(tr, 2L, 1, 1L, ".block", holdout = 0),
               "strictly between")
  expect_error(.recoveryHoldout(tr, 2L, 1, 1L, ".block", holdout = 1),
               "strictly between")
  expect_error(.recoveryHoldout(tr, 2L, 1, 1L, ".block", holdout = 0.99),
               "every group")
  ## A column that is not there is named, never inferred.
  expect_error(.recoveryHoldout(tr, 2L, 1, 1L, "subject"), "is not in")
  ## And the beta-binomial path has no conditional score of its own here.
  expect_error(
    .recoveryHoldout(tr, 2L, 1, 1L, ".block",
                     control = sternaControl(likelihood = "beta-binomial")),
    "not implemented")
})
