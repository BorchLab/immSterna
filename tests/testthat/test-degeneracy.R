## The weight-collapse diagnostic.
##
## Oracled on matrices whose spread is known by construction, not only
## through a fit. Reaching the statistic only through `runSterna()` would
## make the tolerance indistinguishable from whatever the engine happens
## to land on, and a fit cannot be made to produce an arbitrary spread.

test_that("the spread is the widest per-component standard deviation", {
  ## Known by construction. Column 2 is constant, column 1 is not, so the
  ## maximum has to come from column 1 and the mean of the two would not.
  b <- cbind(c(0.1, 0.2, 0.3, 0.4), 0.5)
  expect_equal(.weightCollapse(b)$spread, stats::sd(c(0.1, 0.2, 0.3, 0.4)))

  ## And the other way round, so the max is not simply reading column 1.
  expect_equal(.weightCollapse(b[, 2:1])$spread,
               stats::sd(c(0.1, 0.2, 0.3, 0.4)))
})

test_that("identical rows collapse and separated rows do not", {
  same <- matrix(rep(c(0.3, 0.7), each = 50L), ncol = 2L)
  expect_equal(.weightCollapse(same)$spread, 0)
  expect_true(.weightCollapse(same)$collapsed)

  ## One component that separates the clones is enough, even when every
  ## other component is constant. Averaging the per-component spreads
  ## instead of taking the widest would hide this.
  mixed <- cbind(rep(c(0.2, 0.4), length.out = 100L),
                 rep(c(0.8, 0.6), length.out = 100L))
  expect_false(.weightCollapse(mixed)$collapsed)
})

test_that("the tolerance is a threshold on the spread, either side", {
  ## Two clones at +/- d from 0.5 give a spread of exactly d * sqrt(2),
  ## so the crossing point is placeable to machine precision rather than
  ## bracketed.
  spreadAt <- function(d) {
    b <- cbind(c(0.5 - d, 0.5 + d), c(0.5 + d, 0.5 - d))
    .weightCollapse(b, tol = 1e-3)
  }
  d <- 1e-3 / sqrt(2)
  expect_true(spreadAt(d * 0.99)$collapsed)
  expect_false(spreadAt(d * 1.01)$collapsed)
  expect_equal(spreadAt(d)$spread, 1e-3)
})

test_that("one component is never a collapse", {
  ## beta is a column of ones by construction at K = 1, so the spread is
  ## zero and always will be. Nothing downstream claims the clones differ
  ## in their component usage, so reporting it would be a warning no
  ## caller could act on.
  one <- matrix(1, nrow = 20L, ncol = 1L)
  expect_equal(.weightCollapse(one)$spread, 0)
  expect_false(.weightCollapse(one)$collapsed)
})

test_that("the diagnostic refuses what it cannot measure", {
  expect_error(.weightCollapse(c(0.3, 0.7)), "numeric matrix")
  expect_error(.weightCollapse(matrix("a", 2L, 2L)), "numeric matrix")
  expect_error(.weightCollapse(matrix(0.5, 2L, 2L), tol = 0),
               "positive finite")
  expect_error(.weightCollapse(matrix(0.5, 2L, 2L), tol = c(1e-3, 1e-2)),
               "positive finite")
})

test_that("a collapsed fit warns and records what it found", {
  ## Through the engine, so that the field the warning reads is the field
  ## the fit stores and the two cannot drift apart.
  set.seed(1)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  expect_warning(fit <- suppressMessages(
    runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L)),
    "same component weights")

  ## cli does not re-interpolate inside a `{?a/b}` alternative, so a
  ## brace surviving into a rendered message means R source reached the
  ## user. The blanket check in test-conditioning.R cannot cover this
  ## one: the cohort it fits lands in the wide mode and does not
  ## collapse, so this warning never reaches it.
  txt <- character(0)
  withCallingHandlers(
    suppressMessages(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L)),
    warning = function(w) {
      txt <<- c(txt, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(grepl("{", paste(txt, collapse = " "), fixed = TRUE))

  cl <- fit@convergence$collapse
  expect_true(cl$collapsed)
  expect_lt(cl$spread, cl$tol)
  expect_identical(cl$method_version, "weight.collapse/1")
  ## The stored spread is the one a caller can recompute from the weights
  ## the fit handed back.
  expect_equal(cl$spread, max(apply(fit@beta, 2L, stats::sd)))
})

test_that("a one-component fit on the same data does not warn", {
  ## The contrast. Same cohort, same seed, and the warning is specific to
  ## having components the clones cannot be told apart on.
  set.seed(1)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  expect_no_warning(fit <- suppressMessages(
    runSterna(tr, n.basis = 1L, lambda = 0.1, seed = 1L)))
  expect_false(fit@convergence$collapse$collapsed)
})
