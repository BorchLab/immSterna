## The null simulations. These are the acceptance criterion for this
## package: a green R CMD check with a suite that only checks formulas
## against their own closed forms proves nothing about whether a formula is
## a p-value.
##
## Reduced replicates here, at correspondingly wider bands. The
## full-replicate versions live in tests/validation and run under
## `make validate`.
##
## Every one of these carries a positive control. If the biased comparator
## ever stops failing, the simulation stopped generating the thing it was
## supposed to generate and every other assertion in the file went vacuous.

test_that("N1: the subject-level tests hold their level under nesting", {
  skip_if_not_installed("withr")
  ## Real between-subject variation in mean shape, condition assigned to
  ## subjects AT RANDOM. Every rejection is a false positive.
  perm <- .nullRate("permutation", n.rep = 120L, n.unit = 16L,
                    n.clone = 40L, K = 3L)
  summ <- .nullRate("summary", n.rep = 120L, n.unit = 16L,
                    n.clone = 40L, K = 3L)

  ## 360 tests, so the per-test standard error at 0.05 is 0.0115. These
  ## bands are about three and a half of those either side.
  expect_gt(perm$per.test, 0.015)
  expect_lt(perm$per.test, 0.095)
  expect_gt(summ$per.test, 0.015)
  expect_lt(summ$per.test, 0.095)
})

test_that("N1 positive control: the clone-level test does not", {
  skip_if_not_installed("withr")
  ## The guard. This is the published test, and it has to keep failing or
  ## the simulation above is not generating nesting any more.
  clone <- .nullRate("clone", n.rep = 120L, n.unit = 16L, n.clone = 40L,
                     K = 3L)
  expect_gt(clone$per.test, 0.5)
  ## Measured 0.761 here and 0.811 at 30 units by 60 clones, against the
  ## 0.805 recorded for the published design.
  expect_gt(clone$family, 0.8)
})

test_that("N1 mechanism: the nesting is what breaks it", {
  skip_if_not_installed("withr")
  ## Stronger than asserting the comparator fails: with the between-unit
  ## variation removed the clone-level test recovers, so the inflation
  ## comes from the nesting and not from something else in the generator.
  flat <- .nullRate("clone", n.rep = 120L, n.unit = 16L, n.clone = 40L,
                    K = 3L, unit.sd = 0)
  expect_lt(flat$per.test, 0.095)
  ## And it degrades as the nesting is turned up. Measured 0.058, 0.514,
  ## 0.761 at unit.sd 0, 0.25 and 1.
  mid <- .nullRate("clone", n.rep = 120L, n.unit = 16L, n.clone = 40L,
                   K = 3L, unit.sd = 0.25)
  expect_gt(mid$per.test, flat$per.test)
})

test_that("N1: the mixed model is anti-conservative, measured not assumed", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("withr")
  ## A likelihood ratio against a chi-square with this many units is known
  ## to reject too often. Measured 0.075 at 16 units and 0.081 at 30,
  ## against a nominal 0.05. Recorded rather than asserted away, and the
  ## reason the permutation test is the default.
  mixed <- .nullRate("mixed", n.rep = 60L, n.unit = 16L, n.clone = 40L,
                     K = 3L)
  expect_gt(mixed$per.test, 0.03)
  expect_lt(mixed$per.test, 0.20)
})

test_that("N1 power: the test that holds its level also finds a real effect", {
  skip_if_not_installed("withr")
  ## N1 above says the subject-level tests hold 0.05 under a random
  ## label, and a level is only half a statement about a test.
  ##
  ## Not the half it first looks like. N1's band is two-sided, so a
  ## `testEnrichment()` returning 1 unconditionally gives a per-test rate
  ## of 0 and fails `expect_gt(perm$per.test, 0.015)` above. Measured
  ## with the stub in place: per-test 0.0000, family 0.0000, and both
  ## N1's lower band and its clone-level positive control fail. What
  ## nothing in the suite ruled out was a test whose power at a real
  ## effect was no better than its level, one whose direction was
  ## reversed, and one sensitive to a component other than the one that
  ## moved. Every other assertion on this function was about its level or
  ## its contract.
  ##
  ## Same generator, same cohort shape as N1, same statistic. The only
  ## change is that the condition label now carries a shift on component
  ## 1's logit instead of being assigned at random. The pair is one
  ## comparison, which is why both arms run here rather than relying on
  ## N1 for the null.
  lo <- .altRate("permutation", n.rep = 120L, seed = 5L, n.unit = 16L,
                 n.clone = 40L, K = 3L, effect = 0)
  mid <- .altRate("permutation", n.rep = 120L, seed = 5L, n.unit = 16L,
                  n.clone = 40L, K = 3L, effect = 1)
  hi <- .altRate("permutation", n.rep = 120L, seed = 5L, n.unit = 16L,
                 n.clone = 40L, K = 3L, effect = 2)
  summ <- .altRate("summary", n.rep = 120L, seed = 5L, n.unit = 16L,
                   n.clone = 40L, K = 3L, effect = 2)
  cat(sprintf("\n  effect 0: moved %.3f  other %.4f  family %.4f  direction %.3f\n",
              lo$moved, lo$other, lo$family, lo$direction))
  cat(sprintf("  effect 1: moved %.3f  other %.4f  family %.4f  direction %.3f\n",
              mid$moved, mid$other, mid$family, mid$direction))
  cat(sprintf("  effect 2: moved %.3f  other %.4f  family %.4f  direction %.3f  (summary %.3f)\n",
              hi$moved, hi$other, hi$family, hi$direction, summ$moved))

  ## The null arm, which is N1 restated through this generator. If it
  ## ever drifts, the two arms are no longer one comparison and the power
  ## number below means nothing.
  ## Measured 0.050 here, and 0.042 to 0.075 over five run seeds.
  expect_lt(lo$moved, 0.15)

  ## The power arm. Measured 0.908 at this seed, 0.850 to 0.908 over
  ## five run seeds, so the band is about four standard errors below the
  ## lowest of those at 120 replicates.
  expect_gt(hi$moved, 0.70)

  ## The gap is the claim, not either number alone.
  expect_gt(hi$moved - lo$moved, 0.5)

  ## And it scales with the evidence rather than switching on. A test
  ## that rejected above some threshold of its own would pass the two
  ## assertions above and fail this one. Measured 0.050, 0.333, 0.908.
  expect_lt(lo$moved, mid$moved)
  expect_lt(mid$moved, hi$moved)

  ## The direction, which a rate cannot see. `testEnrichment()` compares
  ## the sorted levels, so it reports mean("a") - mean("b") and the shift
  ## is on "b": the statistic must come out negative. A test that found
  ## the association with the sign reversed would pass every rate
  ## assertion in this file. Measured 1.000 at effect 2, and 0.517 at
  ## effect 0 where there is no direction to find.
  expect_gt(hi$direction, 0.90)
  expect_gt(lo$direction, 0.20)
  expect_lt(lo$direction, 0.80)

  ## The other components move too, and asserting otherwise would be
  ## asserting against the model: weights are on the simplex, so raising
  ## component 1 lowers the rest. Measured 0.688 against the shifted
  ## component's 0.908. The order is what carries information; the fact
  ## that they reject at all is the simplex.
  expect_gt(hi$other, 0.30)
  expect_lt(hi$other, hi$moved)

  ## The permutation test is not buying its level with power. The
  ## Mann-Whitney on unit aggregates also holds its level under N1, and
  ## the two are measured within 0.02 of each other here and never more
  ## than 0.010 apart at full replication. So the recommended test costs
  ## nothing, which is worth knowing because the published clone-level
  ## test is sometimes defended on sensitivity.
  expect_gt(summ$moved, 0.70)
  expect_lt(abs(hi$moved - summ$moved), 0.15)
})

test_that("N1 power: a small cohort runs out of permutations, not of effect", {
  skip_if_not_installed("withr")
  ## A trap worth leaving a marker on, because the obvious fixture walks
  ## into it. With `n` units split evenly there are only
  ## `choose(n, n/2)/2` distinct label assignments.
  ##
  ## That does NOT bound the p-value. `.enrichmentOne()` samples `n.perm`
  ## shuffles rather than enumerating them, so the attainable minimum is
  ## `1/(n.perm + 1)` at any cohort size. What a small label space does
  ## is give each draw a high chance of reproducing the observed split,
  ## so ties accumulate and the distribution shifts up. Measured at 8
  ## against 16 units, effect 2, 400 replicates at `n.perm = 199`:
  ## median raw p 0.0600 against 0.0100, with that floor reached on none
  ## of the replicates against 49.7 percent of them. BH over three
  ## components then turns the gap into the family-wise collapse, a raw
  ## p under 0.05 that the correction rejects on 0.295 of replicates
  ## against 0.085, so the per-test rate 0.450 becomes a family-wise
  ## 0.183 at 8 units while 0.908 stays 0.908 at 16.
  ##
  ## An earlier version of this comment called 0.033 and 0.005 "floors".
  ## The first is an expected p-value, and 0.0100 was observed below it;
  ## the second is just `1/(1 + 199)`. A sampled permutation test does
  ## not inherit the enumerated support's bound.
  ##
  ## `.enrichFit()` in test-testEnrichment.R defaults to 8 units. A power
  ## test written on it would have read near-zero family-wise power and
  ## looked like a broken statistic rather than a design too small to
  ## have one.
  small <- .altRate("permutation", n.rep = 120L, seed = 5L, n.unit = 8L,
                    n.clone = 40L, K = 3L, effect = 2)
  big <- .altRate("permutation", n.rep = 120L, seed = 5L, n.unit = 16L,
                  n.clone = 40L, K = 3L, effect = 2)
  cat(sprintf("\n   8 units: moved %.3f  family %.3f  (%.0f label sets)\n",
              small$moved, small$family, choose(8, 4) / 2))
  cat(sprintf("  16 units: moved %.3f  family %.3f  (%.0f label sets)\n",
              big$moved, big$family, choose(16, 8) / 2))

  ## The signature of the bound: the effect is visible per test and lost
  ## after correction. Not the signature of a test without power, where
  ## both numbers sit at the nominal level.
  expect_gt(small$moved, 0.25)
  expect_lt(small$family, small$moved / 1.5)
  ## And it is the cohort, not the statistic. Doubling the units takes
  ## the label space from 35 sets to 6435, a factor of 184, and the gap
  ## closes.
  expect_gt(big$family, 0.70)
  expect_gt(big$family / big$moved, 0.8)
})

test_that("N1 power end to end: the fit, then the test, calls what moved", {
  skip_on_cran()
  skip_if_not_installed("clue")
  ## The whole pipeline rather than the statistic on generated weights:
  ## simulate counts carrying a condition effect, fit, canonicalize, then
  ## test the fitted weights. This is the one that answers whether the
  ## right component is called, because the fit reorders components by
  ## peak time and "component 1" in the truth is not component 1 in the
  ## fit.
  ##
  ## Paired on the data seed, so the only difference between the two arms
  ## is `condition.effect`. Measured over 40 seeds at 14 groups: the
  ## family-wise call rate is 1.000 with the effect and 0.025 without,
  ## the matched component is called on 39 of 40, it carries the largest
  ## absolute statistic on 33 of 40, and the sign is right on 40 of 40.
  ## Only the two numbers that were 40 of 40 are asserted here; the rates
  ## are in tests/validation.
  ##
  ## Also measured there and worth knowing: the call does not need the
  ## outer optimizer. At effect 2 the test called on 6 of 6 fits
  ## reporting status 0 and 34 of 34 reporting status 1, which is the
  ## positive-definite boundary and not a statement about the weights.
  one <- function(effect, sd) {
    tr <- .hush(simulateTrajectories(
      n.group = 14L, n.clone = 15L, K = 3L, times = c(0, 30, 90, 180),
      seed = sd, theta = 20, ragged = FALSE,
      condition = rep(c("a", "b"), length.out = 14L),
      condition.effect = c(effect, 0, 0)))
    fit <- .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 500L + sd))
    r <- .hush(testEnrichment(fit, condition = "condition",
                              nest.by = ".block", seed = sd, n.perm = 1999L))
    tru <- S4Vectors::metadata(tr)$truth
    mm <- .matchBases(as.matrix(basisCurves(fit, times = tru$grid)), tru$b)
    w <- which(mm$map == 1L)
    expect_length(w, 1L)
    list(called = any(r$p.adjusted <= 0.05), p = r$p.adjusted[w],
         stat = r$statistic[w], cor = mm$correlation[w])
  }
  for (sd in c(2L, 7L)) {
    real <- one(2, sd)
    null <- one(0, sd)
    lab <- sprintf("seed %d", sd)
    cat(sprintf("\n  seed %d: with the effect p %.4f (stat %+.4f, match %.3f), without it p %.4f\n",
                sd, real$p, real$stat, real$cor, null$p))
    ## Something is called, and it is the component that moved.
    expect_true(real$called, label = lab)
    ## The sign says which group carries it, and "b" is the shifted one.
    expect_lt(real$stat, 0, label = lab)
    ## The within-seed control: same counts, same fit seed, no effect.
    ## A comparison and not a threshold, deliberately. At seed 2 the
    ## control arm is itself a borderline false positive, p = 0.0275,
    ## which is the one of forty the rate in tests/validation reports.
    ## An absolute `expect_gt(null$p, 0.05)` would fail there while
    ## nothing was wrong, and the quantity the claim is about is the gap:
    ## 0.0010 against 0.0275 at seed 2 and 0.0015 against 0.6475 at
    ## seed 7.
    expect_lt(real$p, null$p, label = lab)
  }
})

test_that("N2: a depth difference alone is not an expansion", {
  ## One unchanging repertoire observed at 3e3 and 3e5 templates. The true
  ## frequency is identical at both times, so a flat basis is the right
  ## answer and anything else is manufactured.
  set.seed(11)
  tr <- .nullDepthSet(400L, depth = c(3e3, 3e5), times = c(0, 180))
  fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 1L))
  b <- basisCurves(fit, times = c(0, 180))
  expect_equal(unname(b[2L, 1L] / b[1L, 1L]), 1, tolerance = 0.1)
})

test_that("N2 positive control: ignoring depth invents the expansion", {
  ## The same counts, with the mean depth declared for both samples. A
  ## model that does not carry depth reads the deep sample as a hundredfold
  ## expansion, which is the contrast the test is for.
  set.seed(11)
  tr <- .nullDepthSet(400L, depth = c(3e3, 3e5), times = c(0, 180),
                      declared.depth = FALSE)
  fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 1L))
  b <- basisCurves(fit, times = c(0, 180))
  ## Measured 97.6 against a true depth ratio of 100.
  expect_gt(unname(b[2L, 1L] / b[1L, 1L]), 20)
})

## N3 has two halves and they live in two files. This one asks what a fit
## at a hand-chosen `K` reports on structureless data. The other asks
## what `selectK()` chooses there, which is the half the plan always
## specified, and it is in test-selectK.R because it belongs with the
## statistic it tests.
##
## N3 replicates over data seeds, which the other two nulls have always
## done and this one did not. Every N3 assertion that used to stand here
## was an absolute threshold on component flatness read off a single
## fit at seed 12. Measured over twenty seeds at each of 357 and 944
## clones, two of the three did not hold on the median seed, and the
## cohort-size claim did not replicate at all: component flatness at
## K = 2 on 357 clones has a median of 0.9547 across seeds, not the
## 0.253 the old test recorded and asserted against. Those tests passed
## because seed 12 happened to land where they said.

test_that("N3: at one component the fit invents nothing, on every seed", {
  r <- .nullFlatRuns(1:6, K = 1L, n.unit = 6L, n.clone = 60L)
  ## Measured over twenty seeds at each of 357 and 944 clones: every one
  ## of the forty fits converged, the worst component flatness was
  ## 0.9414 and the worst per-clone trajectory swing 1.0623.
  ##
  ## This is the only unconditional flatness claim the package can make,
  ## and the next test is why. At one component there is nothing for the
  ## weights to be wrong about: beta is a column of ones, the single
  ## shape is identified by the data alone, and flat data gives a flat
  ## shape.
  expect_true(all(r$status == 0L))
  expect_gt(min(r$component), 0.9)
  expect_lt(max(r$trajectory), 1.15)
})

test_that("N3: a flat-looking fit at two components is a collapsed one", {
  r <- .nullFlatRuns(1:8, K = 2L, n.unit = 6L, n.clone = 60L)

  ## The finding this null exists to surface, and it is not the one the
  ## old tests reported. Over forty fits at K = 2 on structureless data,
  ## component flatness above 0.9 and a weight spread below the collapse
  ## tolerance happen on exactly the same runs. Not nearly: 40 of 40.
  ##
  ## So the threshold that used to stand here was not measuring whether
  ## the fit invented temporal structure. It was measuring whether the
  ## fit had put every clone at the prior mean, which leaves the two
  ## components identified only through their mixture and the penalty
  ## free to flatten both.
  expect_identical(r$component > 0.9, r$collapsed)
  ## Both sides have to occur or the identity above says nothing.
  ## Measured 28 collapsed and 12 not, over the forty.
  expect_gt(sum(r$collapsed), 0L)
  expect_gt(sum(!r$collapsed), 0L)

  ## And the two outcomes are two optima, not one optimum found badly.
  ## The fitted weight prior lands in [0.1701, 0.7279] on thirty of the
  ## forty runs and in [1.5800, 2.1024] on the other ten, and never
  ## between. The interval asserted below sits inside that gap with
  ## margin at both ends rather than on its edges, which is where it was
  ## first placed: the lowest wide-mode value is 1.579988, so a bound
  ## written at 1.58 off a four-decimal print fires on it.
  ##
  ## Neither side is an optimizer failure. The wide one sits at the
  ## exact marginal's own optimum on this data, eta.sd 1.98 and eta.mu
  ## 1.35, measured by adaptive Gauss-Hermite in
  ## data-raw/spikes/hybrid. At two components the likelihood itself
  ## prefers a structured answer on structureless data, so the narrow
  ## mode passes a flatness test by being wrong about the likelihood
  ## while being right about the data.
  expect_false(any(r$eta.sd > 0.80 & r$eta.sd < 1.40))
})

test_that("N3 positive control: real programs spread the weights", {
  ## Without this the collapse statistic could be reading nothing at
  ## all. Measured on data simulated with two real temporal programs,
  ## over eighteen settings of amplitude and cohort size: spread 2.5e-02
  ## to 2.6e-01, against 1.9e-06 to 3.1e-05 on the null. Three orders of
  ## magnitude, and the tolerance sits in the middle.
  tr <- .hush(simulateTrajectories(n.group = 6L, n.clone = 40L, K = 2L,
                                   times = c(0, 30, 90, 180), theta = 20,
                                   ragged = FALSE, seed = 1L))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  expect_false(fit@convergence$collapse$collapsed)
  expect_gt(fit@convergence$collapse$spread, 1e-2)
})

test_that("N3: at three components there is no fit to read anything off", {
  r <- .nullFlatRuns(1:5, K = 3L, n.unit = 6L, n.clone = 60L)
  ## The test that used to stand here read component flatness off these
  ## fits and reported the number as a property of K. It is not a
  ## property of anything: 39 of 40 fits at K = 3 on structureless data,
  ## over twenty seeds at each of 357 and 944 clones, stop with status 1
  ## and a gradient between 5.1e+03 and 1.5e+10. That is a finite
  ## difference across the positive-definite boundary, not a distance
  ## from a solution, and nothing should be read off a point there,
  ## flatness included.
  ##
  ## The honest statement about too many components is this one. At
  ## three components on structureless data the package does not return
  ## a usable fit, and it says so.
  expect_gt(mean(r$status != 0L), 0.5)
  expect_gt(min(r$gradient[r$status != 0L]), 1e3)
})

test_that("N3 end to end: random labels on fitted weights call nothing", {
  ## The whole pipeline rather than the statistic on its own: simulate
  ## structureless data, fit it, then test fitted weights against a
  ## condition assigned to subjects at random.
  set.seed(13)
  tr <- .nullFlatSet(10L, 40L, times = c(0, 30, 90, 180))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  unit <- as.character(SummarizedExperiment::rowData(fit@data)$.block)
  lev <- sort(unique(unit))
  hit <- vapply(1:40, function(i) {
    cond <- withr::with_seed(i, stats::setNames(
      sample(rep(c("a", "b"), length.out = length(lev))), lev))
    r <- .hush(testEnrichment(fit, condition = cond, nest.by = unit,
                              seed = i, n.perm = 199L))
    any(r$p.adjusted <= 0.05)
  }, logical(1L))
  ## 40 replicates, so the standard error at 0.05 is 0.034. A band this
  ## wide is what that buys; the full-replicate version is tighter.
  ##
  ## Measured across six data seeds at twenty label draws each: a
  ## family-wise hit rate of 0.083, against the 0.0975 that two
  ## components at a nominal 0.05 give even when the per-test level is
  ## exactly right. Checked on purpose, because where the weights have
  ## collapsed every clone carries the same row and the test could have
  ## been passing by degeneracy. It is not: the minimum adjusted p-value
  ## ranges over [0.010, 1.000] with a median near 0.6 on collapsed fits
  ## as well, so the permutation is ranking real variation and the level
  ## is the level.
  expect_lt(mean(hit), 0.25)
})
