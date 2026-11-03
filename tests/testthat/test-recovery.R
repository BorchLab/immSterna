.simTruth <- function(K = 3L, seed = 21L, ...) {
  tr <- .quiet(simulateTrajectories(n.group = 5L, n.clone = 40L, K = K,
                                    seed = seed, ...))
  S4Vectors::metadata(tr)$truth
}

test_that("the permutation oracle really is every permutation", {
  for (n in 2:5) {
    p <- .allPerms(n)
    expect_identical(nrow(p), as.integer(factorial(n)))
    expect_identical(nrow(unique(p)), as.integer(factorial(n)))
    expect_true(all(apply(p, 1L, function(r) identical(sort(as.integer(r)), seq_len(n)))))
  }
})

test_that("feeding the truth back in scores a perfect recovery", {
  tt <- .simTruth(3L)
  perm <- c(3L, 1L, 2L)
  r <- .recoveryReport(tt$b[, perm], tt$beta[, perm], tt$scale, tt)
  expect_identical(r$n.unmatched, 0L)
  expect_equal(r$basis.cor.mean, 1, tolerance = 1e-12)
  expect_equal(r$basis.cor.min, 1, tolerance = 1e-12)
  expect_equal(r$weight.rmse, 0, tolerance = 1e-12)
  expect_equal(r$weight.tv, 0, tolerance = 1e-12)
  expect_equal(r$amplitude.cor, 1, tolerance = 1e-12)
  expect_identical(r$method_version, .methodVersion("recovery"))
})

test_that("weight error grows with the noise added to the weights", {
  set.seed(22)
  tt <- .simTruth(3L)
  degrade <- function(sd) {
    b <- tt$beta + matrix(abs(stats::rnorm(length(tt$beta), sd = sd)), nrow(tt$beta))
    b <- b / rowSums(b)
    .recoveryReport(tt$b, b, tt$scale, tt)
  }
  r <- lapply(c(0, 0.05, 0.3), degrade)
  rmse <- vapply(r, function(z) z$weight.rmse, numeric(1L))
  tv <- vapply(r, function(z) z$weight.tv, numeric(1L))
  expect_true(all(diff(rmse) > 0))
  expect_true(all(diff(tv) > 0))
  ## Total variation is a fraction of a clone's weight, so it stays in [0, 1].
  expect_true(all(tv >= 0 & tv <= 1))
})

test_that("amplitude is scored apart from shape", {
  set.seed(23)
  tt <- .simTruth(3L)
  ## Shape exactly right, amplitude scrambled.
  r <- .recoveryReport(tt$b, tt$beta, tt$scale[sample(length(tt$scale))], tt)
  expect_equal(r$weight.rmse, 0, tolerance = 1e-12)
  expect_lt(abs(r$amplitude.cor), 0.5)
})

test_that("too few components is reported rather than hidden", {
  tt <- .simTruth(3L)
  r <- .recoveryReport(tt$b[, 1:2], tt$beta[, 1:2], tt$scale, tt)
  expect_identical(r$n.unmatched, 1L)
  expect_identical(r$K.fit, 2L)
  expect_identical(r$K.true, 3L)
})

test_that("a fit scored against the wrong truth is refused", {
  tt <- .simTruth(3L, seed = 24L)
  other <- .simTruth(3L, seed = 25L)
  expect_error(.recoveryReport(tt$b, tt$beta, tt$scale, other), "the truth has")
  expect_error(.recoveryReport(tt$b, tt$beta, tt$scale[-1L], tt), "has length")
  expect_error(.recoveryReport(tt$b[, 1:2], tt$beta, tt$scale, tt), "components and")
})
