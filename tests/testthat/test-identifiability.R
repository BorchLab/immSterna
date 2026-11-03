## Guards against a known-bad belief rather than a known-bad form.
##
## It is tempting to say that because beta lies on the simplex and b_k is
## non-negative, the decomposition is identified up to a permutation. It
## is not. These tests hold the counterexample, so that any future claim
## to the contrary breaks loudly.

test_that("a different basis reproduces every mean trajectory exactly", {
  set.seed(4)
  t <- seq(0, 365, length.out = 60L)
  b <- cbind(exp(-t / 80), exp(-(t - 200)^2 / 8000))
  beta <- matrix(stats::rgamma(200L, 2), 100L, 2L)
  beta <- beta / rowSums(beta)

  ## b1' = a b1 + (1 - a) b2 stays non-negative, and the reweighting
  ## stays on the simplex, for any a at or above max_i beta_i1.
  a <- max(beta[, 1L]) + 1e-9
  b2 <- cbind(a * b[, 1L] + (1 - a) * b[, 2L], b[, 2L])
  beta2 <- cbind(beta[, 1L] / a, beta[, 2L] - beta[, 1L] * (1 - a) / a)

  expect_equal(rowSums(beta2), rep(1, 100L))
  expect_gte(min(beta2), 0)
  expect_gte(min(b2), 0)
  ## Every clone, every time, to machine precision.
  expect_lt(max(abs(beta %*% t(b) - beta2 %*% t(b2))), 1e-15)
  ## And the two bases are genuinely different.
  expect_lt(stats::cor(b[, 1L], b2[, 1L]), 0.999)
})

test_that("the equivalence stops exactly where non-negativity does", {
  set.seed(5)
  t <- seq(0, 1, length.out = 30L)
  b <- cbind(1 - t, t)
  beta <- matrix(stats::rgamma(100L, 3), 50L, 2L)
  beta <- beta / rowSums(beta)
  mx <- max(beta[, 1L])
  ## Below the threshold some clone needs a negative weight, so the
  ## reparameterization leaves the model rather than relabeling it.
  a <- mx * 0.9
  beta2 <- cbind(beta[, 1L] / a, beta[, 2L] - beta[, 1L] * (1 - a) / a)
  expect_lt(min(beta2), 0)
})

test_that("a fit is reported with the convex hull caveat in its gradient", {
  ## Not an assertion about the number, only that the diagnostic exists
  ## and is carried, so a caller can see when the Laplace term is strained.
  tr <- .toySim(K = 2L)
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 3L))
  expect_true(is.finite(fit@convergence$gradient.norm))
  expect_true(all(is.finite(fit@convergence$trace)))
  expect_gte(fit@convergence$tries, 1L)
  ## The best objective is kept, never the last.
  expect_equal(fit@convergence$objective, min(fit@convergence$trace))
})
