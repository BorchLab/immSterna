## `test_dir()` does not put the package namespace on a test file's own
## search path, so an internal has to be named. Skipping this is how
## test-recovery-full.R came to run zero replicates while reporting a
## band that had moved.
.matchBases <- immSterna:::.matchBases

test_that("N1 full: the published design, at the published scale", {
  skip_if_not_installed("withr")
  ## 54 subjects and 200 clones each, which is the cohort the published
  ## analysis tested on, over 400 replicates. 1200 individual tests, so
  ## the per-test standard error at 0.05 is 0.0063.
  perm <- .nullRate("permutation", n.rep = 400L, n.unit = 54L,
                    n.clone = 200L, K = 3L, n.perm = 999L)
  summ <- .nullRate("summary", n.rep = 400L, n.unit = 54L,
                    n.clone = 200L, K = 3L)
  clone <- .nullRate("clone", n.rep = 400L, n.unit = 54L, n.clone = 200L,
                     K = 3L)

  cat(sprintf("\n  permutation %.4f | summary %.4f | clone %.4f\n",
              perm$per.test, summ$per.test, clone$per.test))

  ## Four standard errors either side of nominal.
  expect_gt(perm$per.test, 0.025)
  expect_lt(perm$per.test, 0.075)
  expect_gt(summ$per.test, 0.025)
  expect_lt(summ$per.test, 0.075)

  ## The positive control, at the published scale. Recorded: 0.805.
  expect_gt(clone$per.test, 0.7)
})

test_that("N1 full: the mixed model's inflation, measured", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("withr")
  mixed <- .nullRate("mixed", n.rep = 200L, n.unit = 54L, n.clone = 50L,
                     K = 3L)
  cat(sprintf("\n  mixed %.4f\n", mixed$per.test))
  ## Anti-conservative, and recorded rather than asserted away.
  expect_gt(mixed$per.test, 0.03)
  expect_lt(mixed$per.test, 0.20)
})

test_that("N2 full: depth ratios across three orders of magnitude", {
  for (ratio in c(10, 100, 1000)) {
    set.seed(11)
    tr <- .nullDepthSet(600L, depth = c(3e3, 3e3 * ratio), times = c(0, 180))
    fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 1L))
    b <- basisCurves(fit, times = c(0, 180))
    got <- unname(b[2L, 1L] / b[1L, 1L])
    cat(sprintf("\n  depth ratio %5.0f -> fitted ratio %.3f\n", ratio, got))
    expect_equal(got, 1, tolerance = 0.15)
  }
})

test_that("N3 full: twenty data seeds at each K and each cohort size", {
  ## The version of this test that stood here before varied cohort size
  ## at one fixed seed and asserted absolute thresholds on component
  ## flatness. It replicated nothing, which is why two of its three
  ## claims turned out to hold only at seed 12. This replicates over data
  ## seeds, which N1 and N2 have always done.
  ##
  ## Measured, twenty seeds per cell:
  ##
  ##   clones  K  status 0  collapsed  component flatness   fitted eta.sd
  ##      357  1     20/20        n/a       0.941 - 0.985             n/a
  ##      357  2     15/20      13/20       0.022 - 0.983   0.170 - 2.102
  ##      357  3      1/20       0/20       0.003 - 0.535   0.228 - 1.819
  ##      944  1     20/20        n/a       0.963 - 0.990             n/a
  ##      944  2     15/20      15/20       0.066 - 0.986   0.554 - 2.018
  ##      944  3      0/20       0/20       0.227 - 0.465   1.014 - 1.633
  seeds <- 1:20
  grid <- list(c(6L, 60L), c(8L, 120L))
  k2 <- list()

  for (cfg in grid) {
    for (K in 1:3) {
      r <- .nullFlatRuns(seeds, K = K, n.unit = cfg[1L], n.clone = cfg[2L])
      cat(sprintf(paste0("\n  %4d clones K=%d: status 0 %2d/%2d  ",
                         "collapsed %2d/%2d  component [%.3f, %.3f]  ",
                         "eta.sd [%.3f, %.3f]\n"),
                  r$n.clone[1L], K, sum(r$status == 0L), nrow(r),
                  sum(r$collapsed), nrow(r),
                  min(r$component), max(r$component),
                  if (K > 1L) min(r$eta.sd) else NA_real_,
                  if (K > 1L) max(r$eta.sd) else NA_real_))

      if (K == 1L) {
        ## The one unconditional claim. Every fit converges and nothing
        ## is invented, on every seed and both cohort sizes.
        expect_true(all(r$status == 0L))
        expect_gt(min(r$component), 0.9)
        expect_lt(max(r$trajectory), 1.15)
      }
      if (K == 2L) {
        ## A flat-looking fit is a collapsed fit, exactly, on all forty.
        expect_identical(r$component > 0.9, r$collapsed)
        ## Two optima, with nothing between them. Measured edges of the
        ## gap over the forty fits: 0.7279 below and 1.579988 above, so
        ## the bound sits inside it at both ends rather than on its lip.
        expect_false(any(r$eta.sd > 0.80 & r$eta.sd < 1.40))
        k2[[length(k2) + 1L]] <- r
      }
      if (K == 3L) {
        ## No usable fit, and the engine says so rather than returning a
        ## flatness number somebody could quote.
        expect_gt(mean(r$status != 0L), 0.8)
      }
    }
  }

  ## The claim the old test asserted, now measurable: does a smaller
  ## cohort manufacture structure at a K a larger one handles? Among the
  ## runs that converge, the small cohort reports structure on 2 of 15
  ## and the large on 0 of 15. That is the right direction and it is not
  ## significant, Fisher exact p = 0.48, so it is recorded and not
  ## asserted. The old test asserted it from a single seed.
  bad <- vapply(k2, function(r) sum(r$status == 0L & !r$collapsed),
                integer(1L))
  ok <- vapply(k2, function(r) sum(r$status == 0L), integer(1L))
  cat(sprintf("\n  converged fits reporting structure at K=2: %s\n",
              paste(sprintf("%d/%d", bad, ok), collapse = ", ")))
  ## What is worth guarding is that the rate is low on both, not that
  ## one exceeds the other.
  expect_true(all(bad / ok < 0.35))
})

test_that("N1 full: power at full replication, and the summary comparator", {
  ## The other arm of N1, at the same 400 replicates. A level is only
  ## half a statement about a test.
  ##
  ## Not quite the obvious half, though. N1's band is two-sided, so a
  ## `testEnrichment()` returning 1 unconditionally gives a per-test rate
  ## of 0 and already fails `expect_gt(perm$per.test, 0.025)` here and
  ## the same assertion in test-nulls.R. What nothing ruled out was a
  ## test whose power at a real effect was no better than its level, one
  ## whose direction was reversed, and one sensitive to a component other
  ## than the one that moved. Those are what this block closes.
  ##
  ## Measured at 1999 permutations on 16 units by 40 clones, three
  ## components, the shift on the first:
  ##
  ##   effect  method       moved  other   family  direction
  ##   0       permutation  0.065  0.0525  0.0425  0.465
  ##   0       summary      0.055  0.0437  0.0350  n/a
  ##   1       permutation  0.333  0.2175  0.3075  0.950
  ##   1       summary      0.340  0.2200  0.2950  n/a
  ##   2       permutation  0.930  0.6963  0.8750  1.000
  ##   2       summary      0.925  0.7075  0.8850  n/a
  ##
  ## `direction` is not applicable to the summary method and is not
  ## asserted for it: that method reports the Wilcoxon `W`, which is
  ## non-negative, so a sign test on it reads 0.000 at every effect size.
  ## See the `@return` section of `testEnrichment()`.
  d <- do.call(rbind, lapply(c(0, 1, 2), function(e) {
    do.call(rbind, lapply(c("permutation", "summary"), function(m) {
      r <- .altRate(m, n.rep = 400L, n.perm = 1999L, seed = 11L,
                    n.unit = 16L, n.clone = 40L, K = 3L, effect = e)
      data.frame(effect = e, method = m, moved = r$moved, other = r$other,
                 family = r$family, direction = r$direction)
    }))
  }))
  cat("\n")
  print(d, row.names = FALSE, digits = 3)

  perm <- d[d$method == "permutation", ]
  summ <- d[d$method == "summary", ]

  ## 1200 tests per cell, so the per-test standard error at 0.05 is
  ## 0.0063. The null arm has to stay at the level, or the power numbers
  ## below are being read off a broken null.
  expect_lt(perm$moved[perm$effect == 0], 0.10)
  expect_lt(summ$moved[summ$effect == 0], 0.10)

  ## Monotone in the effect, for both methods.
  expect_true(all(diff(perm$moved) > 0.2))
  expect_true(all(diff(summ$moved) > 0.2))

  ## And the level of power, at the top of the range.
  expect_gt(perm$moved[perm$effect == 2], 0.85)
  expect_gt(perm$family[perm$effect == 2], 0.80)

  ## The permutation test is not paying for its level in power. The
  ## largest gap to the aggregate Mann-Whitney over the three effect
  ## sizes is 0.010 (0.065 against 0.055, 0.333 against 0.340, 0.930
  ## against 0.925), while N1 shows both hold 0.05 and the clone-level
  ## test rejects at 0.805.
  expect_true(all(abs(perm$moved - summ$moved) < 0.10))

  ## The direction, which no rate can see, and its own null: a test that
  ## found the association with the sign reversed would pass everything
  ## above.
  expect_gt(perm$direction[perm$effect == 2], 0.95)
  expect_gt(perm$direction[perm$effect == 0], 0.30)
  expect_lt(perm$direction[perm$effect == 0], 0.70)

  ## The simplex drags the other components along, less than the one
  ## that moved. Asserting they stay at the level would be asserting
  ## against the model.
  ##
  ## Only on the rows that carry an effect. At effect 0 the shifted
  ## component and the other two are the same test at the same nominal
  ## level, so which is larger is a coin flip: `all(other < moved)` over
  ## every row passed here only because run seed 11 landed that way, and
  ## fails on three of five other run seeds.
  expect_gt(perm$other[perm$effect == 2], 0.50)
  real <- perm[perm$effect > 0, ]
  expect_true(all(real$other < real$moved))
})

test_that("N1 full: power end to end over forty seeds", {
  ## Counts, a fit, canonicalization, then the test, which is the only
  ## arrangement that can answer whether the component called is the one
  ## that moved. The fit orders components by peak time, so the truth's
  ## first component is matched by correlation rather than by label.
  one <- function(effect, sd) {
    tr <- .hush(simulateTrajectories(
      n.group = 14L, n.clone = 15L, K = 3L, times = c(0, 30, 90, 180),
      seed = sd, theta = 20, ragged = FALSE,
      condition = rep(c("a", "b"), length.out = 14L),
      condition.effect = c(effect, 0, 0)))
    fit <- .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 500L + sd))
    r <- .hush(testEnrichment(fit, condition = "condition",
                              nest.by = ".block", seed = sd,
                              n.perm = 1999L))
    tru <- S4Vectors::metadata(tr)$truth
    mm <- .matchBases(as.matrix(basisCurves(fit, times = tru$grid)), tru$b)
    w <- which(mm$map == 1L)
    data.frame(effect = effect, seed = sd,
               called = any(r$p.adjusted <= 0.05),
               moved = r$p.adjusted[w] <= 0.05,
               top = which.max(abs(r$statistic)) == w,
               neg = r$statistic[w] < 0,
               status = fit@convergence$status, cor = mm$correlation[w])
  }
  d <- do.call(rbind, lapply(c(0, 2), function(e) {
    do.call(rbind, lapply(1:40, function(sd) one(e, sd)))
  }))
  ## Forty fits per arm, and every one of them has to have happened. A
  ## dropped replicate here would make a rate out of whatever survived.
  expect_identical(nrow(d), 80L)

  for (e in unique(d$effect)) {
    k <- d[d$effect == e, ]
    cat(sprintf("\n  effect %.0f (n=%d): called %.3f  moved %.3f  top %.3f  neg %.3f  status 0 on %d/%d  match.cor %.3f [%.3f, %.3f]\n",
                e, nrow(k), mean(k$called), mean(k$moved), mean(k$top),
                mean(k$neg), sum(k$status == 0L), nrow(k), mean(k$cor),
                min(k$cor), max(k$cor)))
  }
  hi <- d[d$effect == 2, ]
  lo <- d[d$effect == 0, ]
  cat(sprintf("\n  at effect 2 the test called on %d/%d status-0 fits and %d/%d status-1 fits\n",
              sum(hi$called & hi$status == 0L), sum(hi$status == 0L),
              sum(hi$called & hi$status != 0L), sum(hi$status != 0L)))

  ## Measured: called 1.000 with the effect against 0.025 without.
  expect_gt(mean(hi$called), 0.90)
  expect_lt(mean(lo$called), 0.15)
  ## The component called is the one that moved, on 39 of 40, and it
  ## carries the largest absolute statistic on 33 of 40. Without the
  ## effect the latter sits at 0.325, which is chance at three
  ## components and is the control on the number above.
  expect_gt(mean(hi$moved), 0.90)
  expect_gt(mean(hi$top), 0.65)
  expect_lt(mean(lo$top), 0.60)
  ## Direction, 40 of 40 with the effect and 0.575 without.
  expect_gt(mean(hi$neg), 0.95)
  expect_lt(mean(lo$neg), 0.80)

  ## The call does not need the outer optimizer to have converged, which
  ## matters because most of these fits do not: 6 of 40 report status 0
  ## and the test called on 6 of 6 of those and 34 of 34 of the rest.
  ## A fit at the positive-definite boundary has suspect shared
  ## parameters and per-clone weights that are still conditional modes.
  expect_lt(sum(hi$status == 0L), nrow(hi))
  expect_true(all(hi$called))

  ## And the condition effect makes the component it moves better
  ## identified, not worse: the between-group contrast is information
  ## about that component's shape. Measured 0.953 against 0.510.
  expect_gt(mean(hi$cor), mean(lo$cor) + 0.2)
})
