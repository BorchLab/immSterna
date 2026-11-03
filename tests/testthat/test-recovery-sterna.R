## What the sterna engine recovers, and what it does not.
##
## Measured on this fixture over six seeds: the per-observation log mean
## correlates with the truth at 0.93 (worst seed 0.92) and the clone
## amplitudes at 0.96, while the individual basis components correlate at
## 0.34 on the worst-matched pair and are sometimes anti-correlated. That
## gap is not a bug and not an optimizer failure. It is the convex hull
## result held in test-identifiability.R: the mean trajectories are
## identified and the components are not.
##
## So these tests assert the means and the amplitudes, and guard the gap.
## If basis recovery ever becomes good, the model changed and somebody has
## to look at why rather than absorb it quietly.

.fittedMu <- function(fit) {
  fl <- .flattenTrajectories(fit@data)
  tt <- as.numeric(SummarizedExperiment::colData(fit@data)[[fit@data@timeVar]])
  b <- basisCurves(fit, times = tt)
  lin <- rowSums(fit@beta[fl$clone, , drop = FALSE] *
                   b[fl$sample, , drop = FALSE])
  list(mu = fl$depth * fit@scale[fl$clone] * lin, flat = fl)
}

.truthMu <- function(tr, fl) {
  tru <- S4Vectors::metadata(tr)$truth
  fl$depth * tru$scale[fl$clone] *
    rowSums(tru$beta[fl$clone, , drop = FALSE] *
              tru$bAtSample[fl$sample, , drop = FALSE])
}

test_that("fitted mean trajectories and amplitudes recover", {
  for (sd in 1:2) {
    tr <- .hush(simulateTrajectories(n.group = 5L, n.clone = 25L, K = 3L,
                                     times = c(0, 30, 90, 180, 365),
                                     seed = sd, theta = 20))
    fit <- .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 50L + sd))
    fm <- .fittedMu(fit)
    tm <- .truthMu(tr, fm$flat)

    expect_gt(stats::cor(log(fm$mu), log(tm)), 0.85)
    expect_gt(stats::cor(log(fit@scale),
                         log(S4Vectors::metadata(tr)$truth$scale)), 0.85)
  }
})

test_that("the basis does not recover, and the gap is the point", {
  tr <- .hush(simulateTrajectories(n.group = 5L, n.clone = 25L, K = 3L,
                                   times = c(0, 30, 90, 180, 365),
                                   seed = 1L, theta = 20))
  tru <- S4Vectors::metadata(tr)$truth
  fit <- .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 51L))
  m <- .matchBases(basisCurves(fit, times = tru$grid), tru$b)
  fm <- .fittedMu(fit)

  mu.cor <- stats::cor(log(fm$mu), log(.truthMu(tr, fm$flat)))
  expect_gt(mu.cor, 0.85)
  ## The guard. If this ever fails, the components became identifiable and
  ## the reason needs finding before anything downstream is believed.
  expect_lt(m$min, mu.cor)
  expect_lt(m$min, 0.9)
})

test_that("clone-specific phase shifts degrade the fit, as they must", {
  one <- function(phase, sd) {
    tr <- .hush(simulateTrajectories(n.group = 5L, n.clone = 25L, K = 3L,
                                     times = c(0, 30, 90, 180, 365),
                                     seed = sd, theta = 20, phase.sd = phase))
    fit <- .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 50L + sd))
    fm <- .fittedMu(fit)
    stats::cor(log(fm$mu), log(.truthMu(tr, fm$flat)))
  }
  ## A shared basis cannot express a per-clone time shift, so a simulation
  ## that has one must fit worse. A recovery simulation that can only pass
  ## is not a validation.
  ##
  ## Averaged over seeds, not compared seed by seed. Changing phase.sd
  ## changes the whole simulation, so a single pair differs by more noise
  ## than signal: measured over five seeds the means run 0.935, 0.921,
  ## 0.905 and 0.892 at phase.sd 0, 40, 80 and 150, while individual seeds
  ## overlap.
  flat <- mean(vapply(1:3, function(sd) one(0, sd), numeric(1L)))
  shifted <- mean(vapply(1:3, function(sd) one(150, sd), numeric(1L)))
  expect_gt(flat, shifted)
})

test_that("anchor clones are near a vertex and stay on the simplex", {
  tr <- .hush(simulateTrajectories(n.group = 3L, n.clone = 12L, K = 3L,
                                   times = c(0, 90, 180), seed = 1L,
                                   anchor = 2L, anchor.purity = 0.95))
  tru <- S4Vectors::metadata(tr)$truth
  expect_equal(rowSums(tru$beta), rep(1, nrow(tru$beta)), ignore_attr = TRUE)
  expect_equal(max(tru$beta), 0.95)
  ## Each component gets its own anchors, so every vertex is approached.
  expect_equal(sum(apply(tru$beta, 2L, function(z) any(z > 0.94))), 3L)
  expect_identical(tru$anchor, 2L)

  expect_error(simulateTrajectories(n.group = 2L, n.clone = 4L, K = 3L,
                                    times = c(0, 90, 180), seed = 1L,
                                    anchor = 2L),
               "clones per group")
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 12L, K = 3L,
                                    times = c(0, 90, 180), seed = 1L,
                                    anchor = 1L, anchor.purity = 1),
               "strictly between")
})
