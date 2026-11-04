## The measurement that decides how recovery is split.
##
## The plan said to report recovery on a held-out-SUBJECT split rather
## than the random split the paper used. That is an assertion about a
## leak, so it gets measured: `.recoveryHoldout(by = "clone")` exists for
## exactly this comparison and for nothing else.
##
## The comparison has to be paired and matched. An earlier version was
## neither and reported a leak of -0.134 in weight error that turned out
## to be the test-set size talking: taking whole groups overshoots the
## requested fraction, so the group split held out 84 clones against the
## clone split's 56 and therefore trained on fewer, which is a worse
## basis, which is the thing being scored. At the one seed where the
## sizes happened to match the gap collapsed to -0.022. So the clone
## split is sized to the group split's realized count exactly.
##
## The statistic is a sign test over seeds, not a t-test. Ten paired
## differences of a bounded quantity is not where a t-test is at its
## best, and the direction is what the claim is about.

## `test_dir()` does not put the package namespace on a test file's own
## search path, so an internal has to be named here even though
## `devtools::test()` resolves it without help. The first version of this
## file called `.recoveryHoldout()` unqualified: all twenty replicates
## errored inside their own `try()`, `d` came back NULL, and `max()` of
## nothing returned -Inf, so a harness that never ran reported itself as
## a measurement that had moved. Hence the alias, and the collector
## below.
.recoveryHoldout <- immSterna:::.recoveryHoldout

## A dropped replicate is a hole in the measurement, so it gets named
## instead of being silently absent. A hole the harness caused is not a
## dropped replicate at all, and that is the distinction `.reportDrops()`
## asserts: a fit that died is tolerated and printed, a name that does
## not resolve is a failure however many of them there are.
.collector <- function() new.env(parent = emptyenv())

.keep <- function(bag, expr, what) {
  r <- try(expr, silent = TRUE)
  if (inherits(r, "try-error")) {
    bag$msg <- c(bag$msg,
                 sprintf("%s: %s", what,
                         conditionMessage(attr(r, "condition"))))
    return(NULL)
  }
  r
}

.reportDrops <- function(bag, n.allowed) {
  msg <- if (is.null(bag$msg)) character() else bag$msg
  if (length(msg)) {
    cat(sprintf("\n  %d replicate(s) dropped: %s\n", length(msg),
                paste(msg, collapse = " | ")))
  }
  expect_false(any(grepl("could not find function|object '.*' not found",
                         msg)))
  expect_lte(length(msg), n.allowed)
}

.holdoutSet <- function(gsd, sd) {
  .hush(simulateTrajectories(n.group = 8L, n.clone = 30L, K = 2L,
                             times = c(0, 14, 30, 60, 90, 180),
                             theta = 20, ragged = FALSE, seed = sd,
                             group.sd = gsd))
}

test_that("a clone split leaks, in the weights, and only when groups differ", {
  one <- function(bag, gsd, sd) {
    tr <- .holdoutSet(gsd, sd)
    nC <- nrow(tr)
    tag <- sprintf("gsd=%.1f seed=%d", gsd, sd)
    g <- .keep(bag, .hush(.recoveryHoldout(tr, 2L, 1, 100L + sd, ".block",
                                           holdout = 0.25, by = "group")),
               paste("group", tag))
    if (is.null(g)) return(NULL)
    cl <- .keep(bag, .hush(.recoveryHoldout(tr, 2L, 1, 100L + sd, ".block",
                                            holdout = g$n.clone.test / nC,
                                            by = "clone")),
                paste("clone", tag))
    if (is.null(cl)) return(NULL)
    data.frame(group.sd = gsd, seed = sd,
               n.test.g = g$n.clone.test, n.test.c = cl$n.clone.test,
               mu.g = g$mu.cor, mu.c = cl$mu.cor,
               tv.g = g$weight.tv, tv.c = cl$weight.tv,
               amp.g = g$amplitude.cor, amp.c = cl$amplitude.cor,
               st.g = g$train.status, st.c = cl$train.status)
  }
  bag <- .collector()
  d <- do.call(rbind, lapply(c(0, 1.5), function(gsd) {
    do.call(rbind, lapply(1:10, function(sd) one(bag, gsd, sd)))
  }))

  ## Before any band: did the measurement happen at all.
  .reportDrops(bag, 2L)
  expect_s3_class(d, "data.frame")
  expect_gte(nrow(d), 18L)
  expect_gte(sum(d$group.sd == 0), 8L)
  expect_gte(sum(d$group.sd == 1.5), 8L)

  ## The comparison is matched, which is the whole point.
  expect_identical(max(abs(d$n.test.g - d$n.test.c)), 0L)

  for (gsd in unique(d$group.sd)) {
    k <- d[d$group.sd == gsd, ]
    n.tv <- sum(k$tv.c < k$tv.g)
    n.mu <- sum(k$mu.c > k$mu.g)
    cat(sprintf("\n  group.sd %.1f (n=%d, both converged on %d): clone favored by weight.tv %d/%d (sign p %.3f), by mu.cor %d/%d\n",
                gsd, nrow(k), sum(k$st.g == 0 & k$st.c == 0),
                n.tv, nrow(k),
                stats::binom.test(n.tv, nrow(k))$p.value, n.mu, nrow(k)))
    cat(sprintf("    weight.tv  group %.4f  clone %.4f  (difference %+.4f)\n",
                mean(k$tv.g), mean(k$tv.c), mean(k$tv.c - k$tv.g)))
    cat(sprintf("    mu.cor     group %.4f  clone %.4f  (difference %+.4f)\n",
                mean(k$mu.g), mean(k$mu.c), mean(k$mu.c - k$mu.g)))
  }

  hi <- d[d$group.sd == 1.5, ]
  lo <- d[d$group.sd == 0, ]

  ## The claim, in the direction the nesting predicts: with groups that
  ## differ, holding out clones at random leaves near replicates of the
  ## held-out clones in the training set, so the weights score better
  ## than they should. Measured 9 of 10 seeds, sign test p = 0.021, with
  ## the clone split's weight error 0.079 lower.
  expect_gte(sum(hi$tv.c < hi$tv.g), 8L)
  expect_lt(mean(hi$tv.c - hi$tv.g), 0)

  ## And the mechanism, which is what makes it a leak rather than a
  ## coincidence: with no between-group variation there is nothing to
  ## leak, and the direction becomes a coin flip. Measured 6 of 9.
  expect_lte(sum(lo$tv.c < lo$tv.g), ceiling(0.8 * nrow(lo)))
  expect_gt(mean(lo$tv.c - lo$tv.g), -0.05)

  ## The mean trajectory does NOT leak, at either level. A held-out
  ## clone's mean is driven by its own counts; only its weights depend on
  ## the basis matching its group's shape. Measured differences +0.0013
  ## and -0.0006, both well inside noise, with the direction splitting
  ## 6/9 and 6/10.
  expect_lt(abs(mean(hi$mu.c - hi$mu.g)), 0.02)
  expect_lt(abs(mean(lo$mu.c - lo$mu.g)), 0.02)
})

test_that("held-out recovery holds its level across seeds", {
  ## What the harness reports, at the sizes the numbers on record were
  ## measured at. The components are not expected to recover; see the
  ## convex-hull result in test-identifiability.R.
  bag <- .collector()
  d <- do.call(rbind, lapply(c(0, 1.5), function(gsd) {
    do.call(rbind, lapply(1:10, function(sd) {
      tr <- .holdoutSet(gsd, sd)
      r <- .keep(bag, .hush(.recoveryHoldout(tr, 2L, 1, 100L + sd, ".block",
                                             holdout = 0.25)),
                 sprintf("gsd=%.1f seed=%d", gsd, sd))
      if (is.null(r)) return(NULL)
      data.frame(group.sd = gsd, seed = sd, mu = r$mu.cor,
                 amp = r$amplitude.cor, bmin = r$basis.cor.min,
                 unmatched = r$n.unmatched, status = r$train.status)
    }))
  }))
  .reportDrops(bag, 2L)
  expect_s3_class(d, "data.frame")
  expect_gte(sum(d$group.sd == 0), 8L)
  expect_gte(sum(d$group.sd == 1.5), 8L)

  for (gsd in unique(d$group.sd)) {
    k <- d[d$group.sd == gsd, ]
    cat(sprintf("\n  group.sd %.1f : mu.cor %.4f [%.4f, %.4f]  amplitude.cor %.4f  basis.cor.min %+.4f [%+.4f, %+.4f]  status 0 on %d/%d\n",
                gsd, mean(k$mu), min(k$mu), max(k$mu), mean(k$amp),
                mean(k$bmin), min(k$bmin), max(k$bmin),
                sum(k$status == 0), nrow(k)))
  }
  ## Measured 0.976 and 0.932 for the mean trajectory, 0.971 and 0.967
  ## for the amplitude.
  expect_gt(mean(d$mu[d$group.sd == 0]), 0.93)
  expect_gt(mean(d$mu[d$group.sd == 1.5]), 0.88)
  expect_gt(mean(d$amp), 0.90)
  ## Every true component matched, or no other number in the row means
  ## anything.
  expect_identical(sum(d$unmatched), 0L)
  ## And the components do not recover, out of sample as in.
  expect_lt(mean(d$bmin), mean(d$mu))
})
