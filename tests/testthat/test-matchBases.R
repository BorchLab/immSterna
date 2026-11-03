.truthB <- function(K = 4L, n = 60L, type = "beta") {
  .evalTrueBasis(.trueBasisSpec(K, c(0, 365), type), seq(0, 365, length.out = n))
}

test_that("a permuted basis is matched back exactly", {
  b <- .truthB(4L)
  perm <- c(3L, 1L, 4L, 2L)
  res <- .matchBases(b[, perm], b)
  expect_identical(res$map, perm)
  expect_equal(res$correlation, rep(1, 4L), tolerance = 1e-12)
  expect_identical(res$unmatched, integer(0L))
})

test_that("a noisy permuted basis is still matched back", {
  set.seed(4)
  b <- .truthB(4L)
  perm <- c(2L, 4L, 1L, 3L)
  noisy <- b[, perm] + matrix(stats::rnorm(length(b), sd = 0.05), nrow(b))
  res <- .matchBases(noisy, b)
  expect_identical(res$map, perm)
  expect_gt(res$min, 0.9)
})

test_that("the assignment is the best one, checked against every permutation", {
  set.seed(5)
  b <- .truthB(5L, n = 40L)
  ## A deliberately confusable fit: shifted, mixed and noisy, so the greedy
  ## answer and the optimal answer need not agree.
  mixed <- b[, c(2L, 3L, 1L, 5L, 4L)] * 0.7 +
    b[, c(1L, 2L, 3L, 4L, 5L)] * 0.3 +
    matrix(stats::rnorm(length(b), sd = 0.2), nrow(b))
  res <- .matchBases(mixed, b)
  cm <- stats::cor(mixed, b)

  ## Independent oracle: enumerate all 120 assignments.
  perms <- .allPerms(5L)
  scores <- apply(perms, 1L, function(p) .assignmentScore(cm, p))
  expect_equal(.assignmentScore(cm, res$map), max(scores), tolerance = 1e-12)
})

test_that("an unrelated basis matches poorly rather than failing", {
  set.seed(6)
  b <- .truthB(3L)
  junk <- matrix(stats::rnorm(nrow(b) * 3L), nrow(b))
  res <- .matchBases(junk, b)
  expect_length(res$map, 3L)
  expect_lt(abs(res$mean), 0.6)
})

test_that("fewer fitted components than true ones leaves truth unmatched", {
  b <- .truthB(4L)
  res <- .matchBases(b[, c(1L, 3L)], b)
  expect_identical(res$map, c(1L, 3L))
  expect_identical(res$unmatched, c(2L, 4L))
})

test_that("more fitted components than true ones leaves some fitted unmatched", {
  b <- .truthB(2L)
  extra <- cbind(b, b[, 1L] * 0.5)
  res <- .matchBases(extra, b)
  expect_identical(sum(is.na(res$map)), 1L)
  expect_identical(sort(res$map[!is.na(res$map)]), 1:2)
  expect_true(is.na(res$correlation[is.na(res$map)]))
})

test_that("a collapsed component scores zero rather than breaking the match", {
  b <- .truthB(3L)
  flat <- b
  flat[, 2L] <- 1
  res <- .matchBases(flat, b)
  expect_length(res$map, 3L)
  expect_equal(res$correlation[2L], 0)
})

test_that("mismatched grids are refused", {
  expect_error(.matchBases(.truthB(3L, 60L), .truthB(3L, 50L)), "same times")
  expect_error(.matchBases(1:3, .truthB(3L)), "must both be matrices")
})
