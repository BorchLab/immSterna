.sim <- function(...) .quiet(simulateTrajectories(...))

## Reconstruct the mean that generated the data, from the truth alone, for
## every clone-sample pair whether or not it is in block. This is the
## quantity the engine has to recover, so a test that it is the quantity
## that generated the counts is the foundation everything else rests on.
.trueMu <- function(tr) {
  tt <- S4Vectors::metadata(tr)$truth
  time <- as.numeric(SummarizedExperiment::colData(tr)[[tr@timeVar]])
  out <- vapply(seq_len(nrow(tr)), function(i) {
    b <- .evalTrueBasis(tt$basisSpec, time + tt$phase[i])
    tt$scale[i] * as.vector(b %*% tt$beta[i, ])
  }, numeric(length(time)))
  t(out)
}

test_that("the truth basis is non-negative and peaks at one", {
  for (ty in c("beta", "monotone")) {
    sp <- .trueBasisSpec(4L, c(0, 365), ty)
    b <- .evalTrueBasis(sp, seq(0, 365, length.out = 2000L))
    expect_true(min(b) >= 0)
    expect_equal(apply(b, 2L, max), rep(1, 4L), tolerance = 1e-3,
                 ignore_attr = TRUE)
  }
})

test_that("a seed is required and makes the simulation reproducible", {
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 5L), "no default")
  a <- .sim(n.group = 3L, n.clone = 20L, K = 2L, seed = 7)
  b <- .sim(n.group = 3L, n.clone = 20L, K = 2L, seed = 7)
  cc <- .sim(n.group = 3L, n.clone = 20L, K = 2L, seed = 8)
  expect_identical(as.matrix(SummarizedExperiment::assay(a, "count")),
                   as.matrix(SummarizedExperiment::assay(b, "count")))
  expect_false(identical(dim(a), dim(cc)) &&
                 identical(as.matrix(SummarizedExperiment::assay(a, "count")),
                           as.matrix(SummarizedExperiment::assay(cc, "count"))))
})

test_that("simulating does not disturb the caller's random stream", {
  set.seed(99)
  want <- stats::runif(3L)
  set.seed(99)
  invisible(.sim(n.group = 2L, n.clone = 10L, K = 2L, seed = 1))
  expect_identical(stats::runif(3L), want)

  ## reason: with no stream of their own, the caller must be left with none,
  ## or their later draws would depend on whether they had simulated.
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }
  invisible(.sim(n.group = 2L, n.clone = 10L, K = 2L, seed = 1))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("truth stays aligned with the clones that survived the filter", {
  tr <- .sim(n.group = 4L, n.clone = 60L, K = 3L, seed = 2, min.timepoints = 2L)
  tt <- S4Vectors::metadata(tr)$truth
  expect_identical(rownames(tt$beta), rownames(tr))
  expect_identical(length(tt$scale), nrow(tr))
  expect_identical(length(tt$phase), nrow(tr))
  expect_equal(rowSums(tt$beta), rep(1, nrow(tr)), ignore_attr = TRUE)
  expect_true(min(tt$beta) >= 0)
  expect_true(nrow(tr) < 4L * 60L)
  ## The scope in the clone key is what separates one identity in two groups.
  expect_identical(tt$group, as.character(SummarizedExperiment::rowData(tr)$.block))
})

test_that("the counts have the mean and dispersion the model states", {
  tr <- .sim(n.group = 12L, n.clone = 300L, K = 3L, theta = 20, seed = 3,
             amplitude = c(1e-4, 1e-2), ragged = FALSE)
  fl <- .flattenTrajectories(tr)
  mu <- .trueMu(tr)[cbind(fl$clone, fl$sample)]
  m <- fl$depth * mu
  expect_gt(length(m), 5000L)

  ## Mean: the total observed count matches the total expected count.
  expect_equal(sum(fl$count) / sum(m), 1, tolerance = 0.05)

  ## Dispersion: under NegBin(mu, theta) the variance is mu + mu^2/theta,
  ## so the mean squared Pearson residual is 1. A size-for-mu mix-up in the
  ## generating call would fail this and pass the mean check.
  ## Restricted to means above one template. The identity holds pointwise
  ## for any mean, but at m much below one the statistic is almost a
  ## scaled Bernoulli and its Monte Carlo error swamps the signal.
  ok <- m > 1
  expect_gt(sum(ok), 1000L)
  pear <- (fl$count[ok] - m[ok])^2 / (m[ok] + m[ok]^2 / 20)
  expect_equal(mean(pear), 1, tolerance = 0.15)
})

test_that("a group effect of zero leaves the condition out of the model", {
  args <- list(n.group = 6L, n.clone = 20L, K = 3L, seed = 4)
  none <- do.call(.sim, args)
  with.cond <- do.call(.sim, c(args, list(
    condition = rep(c("ctrl", "case"), 3L), condition.effect = 0
  )))
  ## Identical group shapes, so the label entered nothing.
  expect_identical(S4Vectors::metadata(none)$truth$w,
                   S4Vectors::metadata(with.cond)$truth$w)

  shifted <- do.call(.sim, c(args, list(
    condition = rep(c("ctrl", "case"), 3L), condition.effect = c(3, 0, 0)
  )))
  expect_false(identical(S4Vectors::metadata(none)$truth$w,
                         S4Vectors::metadata(shifted)$truth$w))
})

test_that("a condition effect moves the stated component in the stated direction", {
  tr <- .sim(n.group = 40L, n.clone = 10L, K = 3L, seed = 5, group.sd = 0.5,
             condition = rep(c("ctrl", "case"), 20L),
             condition.effect = c(2.5, 0, 0))
  tt <- S4Vectors::metadata(tr)$truth
  case <- tt$condition == "case"
  expect_gt(mean(tt$w[case, 1L]), mean(tt$w[!case, 1L]))
  expect_gt(mean(tt$w[case, 1L]) - mean(tt$w[!case, 1L]), 0.15)
})

test_that("between-group variation is what group.sd controls", {
  flat <- .sim(n.group = 8L, n.clone = 10L, K = 3L, seed = 6, group.sd = 0)
  w <- S4Vectors::metadata(flat)$truth$w
  expect_equal(apply(w, 2L, stats::sd), rep(0, 3L), ignore_attr = TRUE)

  varied <- .sim(n.group = 8L, n.clone = 10L, K = 3L, seed = 6, group.sd = 1)
  expect_true(all(apply(S4Vectors::metadata(varied)$truth$w, 2L, stats::sd) > 0.05))
})

test_that("the design is ragged only when asked", {
  reg <- .sim(n.group = 6L, n.clone = 10L, K = 2L, seed = 11, ragged = FALSE)
  n.per <- table(as.character(SummarizedExperiment::colData(reg)$group))
  expect_true(all(n.per == 5L))

  rag <- .sim(n.group = 10L, n.clone = 10L, K = 2L, seed = 11, ragged = TRUE,
              min.times = 3L)
  n.per <- table(as.character(SummarizedExperiment::colData(rag)$group))
  expect_gt(length(unique(as.integer(n.per))), 1L)
  expect_true(all(n.per >= 3L))
})

test_that("depth may be a range, and it reaches the likelihood", {
  tr <- .sim(n.group = 10L, n.clone = 20L, K = 2L, seed = 12, depth = c(1e3, 1e5))
  d <- as.numeric(SummarizedExperiment::colData(tr)$.depth)
  expect_true(all(d >= 1e3 & d <= 1e5))
  expect_gt(max(d) / min(d), 10)
  expect_identical(.flattenTrajectories(tr)$depth,
                   d[.flattenTrajectories(tr)$sample])
})

test_that("a clone-specific phase shift is something a shared basis cannot express", {
  rank.of <- function(phase.sd) {
    tr <- .sim(n.group = 6L, n.clone = 40L, K = 3L, seed = 13,
               phase.sd = phase.sd, ragged = FALSE)
    sv <- svd(.trueMu(tr))$d
    sum(sv > 1e-8 * sv[1L])
  }
  ## Shared basis: the matrix of true means is exactly rank K.
  expect_identical(rank.of(0), 3L)
  ## Per-clone time shifts break that, which is why recovery must degrade.
  expect_gt(rank.of(20), 3L)
})

test_that("the simulator refuses an incoherent request", {
  e <- function(...) expect_error(simulateTrajectories(..., seed = 1))
  e(n.group = 0L)
  e(times = 5)
  e(times = c(1, 1))
  e(amplitude = c(1e-2, 1e-5))
  e(amplitude = 1e-3)
  e(depth = -1)
  e(theta = 0)
  e(conc = 0)
  e(K = 3L, condition.effect = c(1, 2))
  e(n.group = 4L, condition = c("a", "b"))
  e(times = c(0, 30), min.times = 5L)
  expect_error(.withSeed("one"), "single number")
})

test_that("a one-component cohort can be simulated at all", {
  ## It could not. `anchor.purity` was checked against `1/K`
  ## unconditionally, and at one component that is 1, so the default
  ## argument refused its own default and every no-structure null and
  ## every component-count control that needs a true `K = 1` cohort was
  ## unreachable.
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 10L, K = 1L,
                                    times = c(0, 30, 90, 180),
                                    ragged = FALSE, seed = 1))
  expect_s4_class(tr, "TrajectorySet")
  expect_gt(nrow(tr), 0L)
  truth <- S4Vectors::metadata(tr)$truth
  expect_identical(ncol(truth$beta), 1L)
  expect_equal(unname(truth$beta[, 1L]), rep(1, nrow(truth$beta)))

  ## The floor is a property of being an anchor, so it is checked where
  ## anchors are used. An anchor at one component is an error rather than
  ## an argument accepted and ignored.
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 4L, K = 1L,
                                    anchor = 1L, seed = 1),
               "does not apply at one component")
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 6L, K = 3L,
                                    anchor = 1L, anchor.purity = 0.3,
                                    seed = 1),
               "must exceed")
  ## And a purity outside the unit interval is still refused, whatever K.
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 6L, K = 2L,
                                    anchor.purity = 1.5, seed = 1),
               "strictly between 0 and 1")
  expect_error(simulateTrajectories(n.group = 2L, n.clone = 6L, K = 1L,
                                    anchor.purity = 0, seed = 1),
               "strictly between 0 and 1")
})
