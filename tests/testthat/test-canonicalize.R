test_that("canonicalization leaves every mean trajectory unchanged", {
  set.seed(7)
  spec <- .psplineSpec(c(0, 365), spline.dim = 10L)
  K <- 4L
  lg <- matrix(stats::rnorm(K * 10L, 0, 0.8), K, 10L)
  beta <- matrix(stats::rgamma(60L * K, 2), 60L, K)
  beta <- beta / rowSums(beta)
  scale <- exp(stats::rnorm(60L, -7))

  g <- seq(0, 365, length.out = 211L)
  before <- (scale * beta) %*% t(.evalBasis(spec, lg, g))

  can <- .canonicalizeFit(lg, beta, scale, spec)
  after <- (can$scale * can$beta) %*% t(.evalBasis(spec, can$basis.par, g))

  ## Exact, not approximate: this is a reparameterization, so the only
  ## difference permitted is floating-point rounding.
  expect_lt(max(abs(before - after)) / max(before), 1e-12)
  expect_equal(rowSums(can$beta), rep(1, 60L))
  expect_gte(min(can$beta), 0)
})

test_that("every component peaks at exactly one on the defining grid", {
  set.seed(8)
  spec <- .psplineSpec(c(0, 100), spline.dim = 9L)
  lg <- matrix(stats::rnorm(27L), 3L, 9L)
  beta <- matrix(1 / 3, 5L, 3L)
  can <- .canonicalizeFit(lg, beta, rep(1, 5L), spec, grid.size = 512L)
  grid <- seq(spec$raw.range[1L], spec$raw.range[2L], length.out = 512L)
  expect_equal(apply(.evalBasis(spec, can$basis.par, grid), 2L, max),
               rep(1, 3L))
})

test_that("components come back ordered by peak time", {
  set.seed(9)
  spec <- .psplineSpec(c(0, 365), spline.dim = 10L)
  lg <- matrix(stats::rnorm(50L), 5L, 10L)
  can <- .canonicalizeFit(lg, matrix(0.2, 8L, 5L), rep(1, 8L), spec)
  expect_false(is.unsorted(can$peak))
  expect_setequal(can$order, seq_len(5L))
  ## The permutation reported is the permutation applied.
  expect_equal(can$basis.par, (lg - log(apply(
    .evalBasis(spec, lg, seq(0, 365, length.out = 512L)), 2L, max
  )))[can$order, , drop = FALSE])
})

test_that("mismatched shapes are refused", {
  spec <- .psplineSpec(c(0, 10), spline.dim = 6L)
  lg <- matrix(0, 3L, 6L)
  expect_error(.canonicalizeFit(lg, matrix(0.5, 4L, 2L), rep(1, 4L), spec),
               "components")
  expect_error(.canonicalizeFit(lg, matrix(1 / 3, 4L, 3L), rep(1, 2L), spec),
               "length")
})
