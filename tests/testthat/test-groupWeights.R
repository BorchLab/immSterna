## A fit carrying a known weight matrix and known amplitudes, so every
## aggregation has an answer that can be written down by hand. The three
## methods differ only in how clones are weighted, so a fixture where the
## clones differ in both shape and size is what separates them.
.gwFit <- function() {
  beta <- rbind(
    c(0.9, 0.1),
    c(0.8, 0.2),
    c(0.1, 0.9),
    c(0.2, 0.8),
    c(0.5, 0.5)
  )
  dimnames(beta) <- list(paste0("c", 1:5), c("b1", "b2"))
  fit <- .nullFit(beta)
  ## One clone a hundred times the size of the others, in the group whose
  ## clones disagree. An unweighted mean and an amplitude-weighted mean
  ## then give visibly different answers.
  fit@scale <- c(1, 1, 100, 1, 1)
  fit
}

## Two groups: the first three clones, then the last two.
.gwGroup <- c("A", "A", "A", "B", "B")

test_that("the unweighted mean is the mean", {
  fit <- .gwFit()
  w <- groupWeights(fit, group.by = .gwGroup, method = "mean")
  expect_identical(dim(w), c(2L, 2L))
  expect_identical(rownames(w), c("A", "B"))
  expect_identical(colnames(w), c("b1", "b2"))
  expect_equal(w["A", ], c(b1 = mean(c(0.9, 0.8, 0.1)),
                           b2 = mean(c(0.1, 0.2, 0.9))))
  expect_equal(w["B", ], c(b1 = 0.35, b2 = 0.65))
  expect_identical(attr(w, "n.clone"), c(A = 3L, B = 2L))
  expect_identical(attr(w, "method"), "mean")
})

test_that("amplitude weighting lets one large clone dominate", {
  fit <- .gwFit()
  w <- groupWeights(fit, group.by = .gwGroup, method = "amplitude")
  ## Group A: weights 1, 1, 100 on shapes 0.9, 0.8, 0.1.
  expect_equal(unname(w["A", "b1"]), (0.9 + 0.8 + 100 * 0.1) / 102)
  ## Which is near the big clone's own shape and far from the plain mean.
  expect_lt(abs(w["A", "b1"] - 0.1), 0.02)
  expect_gt(abs(w["A", "b1"] - mean(c(0.9, 0.8, 0.1))), 0.4)
  ## Group B's clones are the same size, so the two agree exactly there.
  m <- groupWeights(fit, group.by = .gwGroup, method = "mean")
  expect_equal(unname(w["B", ]), unname(m["B", ]))
})

test_that("equal amplitudes make amplitude weighting the plain mean", {
  ## The identity that says the weighting is the only difference between
  ## the two methods.
  fit <- .gwFit()
  fit@scale <- rep(3.7, 5L)
  a <- groupWeights(fit, group.by = .gwGroup, method = "amplitude")
  m <- groupWeights(fit, group.by = .gwGroup, method = "mean")
  expect_equal(as.vector(a), as.vector(m))
  expect_identical(dimnames(a), dimnames(m))
})

test_that("the median is renormalized and says by how much", {
  fit <- .gwFit()
  w <- groupWeights(fit, group.by = .gwGroup, method = "median")
  ## Group A's component medians are 0.8 and 0.2, which already sum to
  ## one, so that row is untouched.
  expect_equal(unname(w["A", ]), c(0.8, 0.2))
  expect_equal(unname(attr(w, "median.mass")[["A"]]), 1)

  ## A group whose clones disagree enough that the medians do not sum to
  ## one, which is the case the attribute exists to report.
  beta <- rbind(c(0.98, 0.01, 0.01), c(0.01, 0.98, 0.01),
                c(0.01, 0.01, 0.98))
  dimnames(beta) <- list(paste0("c", 1:3), c("b1", "b2", "b3"))
  f2 <- .nullFit(beta)
  w2 <- groupWeights(f2, group.by = rep("A", 3L), method = "median")
  expect_equal(unname(attr(w2, "median.mass")[["A"]]), 0.03)
  expect_equal(sum(w2["A", ]), 1)
  expect_equal(unname(w2["A", ]), rep(1 / 3, 3L))
})

test_that("every method returns rows on the simplex", {
  fit <- .gwFit()
  for (m in c("mean", "amplitude", "median")) {
    w <- groupWeights(fit, group.by = .gwGroup, method = m)
    expect_equal(rowSums(w), c(A = 1, B = 1), info = m)
    expect_true(min(w) >= 0, info = m)
  }
})

test_that("the table carries a stamp that names the aggregation", {
  fit <- .gwFit()
  v <- vapply(c("mean", "amplitude", "median"), function(m) {
    unique(groupWeights(fit, group.by = .gwGroup, method = m,
                        export.table = TRUE)$method_version)
  }, character(1L))
  ## Three aggregations of the same weights are three statistics, so a
  ## number computed under one cannot be read as a number computed under
  ## another.
  expect_identical(unname(v), c("group.mean/1", "group.amplitude/1",
                               "group.median/1"))
  expect_identical(length(unique(v)), 3L)

  tab <- groupWeights(fit, group.by = .gwGroup, export.table = TRUE)
  expect_identical(names(tab),
                   c("group", "b1", "b2", "n.clone", "method_version"))
  expect_identical(tab$group, c("A", "B"))
  expect_identical(tab$n.clone, c(3L, 2L))
  ## The median's extra column is only there when it means something.
  expect_true("median.mass" %in% names(
    groupWeights(fit, group.by = .gwGroup, method = "median",
                 export.table = TRUE)))
})

test_that("grouping is named, never guessed", {
  fit <- .gwFit()
  expect_error(groupWeights(fit), "no default")
  expect_error(groupWeights("not a fit", group.by = "g"), "SternaFit")
  ## A vector of the wrong length names the caller's own argument rather
  ## than the one the internal resolver calls it.
  e <- expect_error(groupWeights(fit, group.by = c("A", "B")))
  expect_match(conditionMessage(e), "group.by")
  expect_no_match(conditionMessage(e), "nest.by")
  ## A missing group is a refusal, not a level called NA.
  expect_error(groupWeights(fit, group.by = c("A", NA, "A", "B", "B")),
               "missing value")
  ## And a column name on a fit that carries no data cannot be resolved,
  ## which is said rather than silently treated as a vector.
  expect_error(groupWeights(fit, group.by = ".block"), "carries no data")
})

test_that("a column name resolves against the fitted data", {
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 12L, K = 2L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 1, seed = 1L))
  w <- groupWeights(fit, group.by = ".block")
  expect_identical(nrow(w), 4L)
  expect_equal(rowSums(w), stats::setNames(rep(1, 4L), rownames(w)))
  expect_identical(sum(attr(w, "n.clone")), nrow(fit@beta))
  ## Named column and equivalent vector are the same answer.
  g <- as.character(SummarizedExperiment::rowData(tr)$.block)
  expect_equal(unname(w), unname(groupWeights(fit, group.by = g)))
  expect_error(groupWeights(fit, group.by = "subject"), "is not in")
})

test_that("groups are matched to their own rows, whatever order they arrive in", {
  ## `rowsum(reorder = TRUE)` has to agree with `sort(unique(grp))`,
  ## because the group labels are attached positionally afterwards. Every
  ## other fixture here lists groups in sorted order already, so the
  ## alignment the argument exists to guarantee was never exercised:
  ## setting `reorder = FALSE` left all 42 assertions passing, while
  ## silently swapping one group's weights for another's.
  fit <- .gwFit()
  ## B first, so the labels do not arrive in sorted order: B is clones
  ## 1 and 2, A is clones 3 to 5.
  rev.grp <- c("B", "B", "A", "A", "A")
  w <- groupWeights(fit, group.by = rev.grp, method = "amplitude")
  b <- fit@beta
  s <- as.vector(fit@scale)
  hand <- function(i) sum(s[i] * b[i, 1L]) / sum(s[i])
  expect_equal(unname(w["B", "b1"]), hand(1:2))
  expect_equal(unname(w["A", "b1"]), hand(3:5))
  ## Group A holds the clone a hundred times the size of the others, so
  ## its amplitude-weighted answer sits near that clone's own shape. If
  ## the rows were misaligned, B would carry that signature instead.
  expect_lt(abs(w["A", "b1"] - b[3L, 1L]), 0.01)
  expect_gt(w["B", "b1"], 0.8)
  ## And the one that actually trips a sort-order mismatch: labels whose
  ## lexical order is not their numeric order, arriving out of order.
  num.grp <- c("10", "10", "9", "2", "2")
  w2 <- groupWeights(fit, group.by = num.grp, method = "amplitude")
  expect_identical(rownames(w2), sort(unique(num.grp)))
  expect_equal(unname(w2["10", "b1"]), hand(1:2))
  expect_equal(unname(w2["9", "b1"]), hand(3L))
  expect_equal(unname(w2["2", "b1"]), hand(4:5))
  expect_identical(attr(w2, "n.clone"), c(`10` = 2L, `2` = 2L, `9` = 1L))
})

test_that("one component works in every aggregation", {
  ## `vapply(FUN.VALUE = numeric(1))` returns a vector, and `t()` of a
  ## vector is a one-row matrix, so the per-group loop silently produced a
  ## 1 by n.group answer at one component. `"mean"` survived because every
  ## weight is exactly 1 there; `"median"` summed across groups instead of
  ## components, made every entry 1/n.group, and the simplex guard then
  ## aborted blaming the function.
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 15L, K = 1L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE))
  fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 1, seed = 1L))
  for (m in c("mean", "amplitude", "median")) {
    w <- groupWeights(fit, group.by = ".block", method = m)
    expect_identical(dim(w), c(4L, 1L), info = m)
    expect_equal(as.vector(w), rep(1, 4L), info = m)
    expect_identical(sum(attr(w, "n.clone")), nrow(fit@beta), info = m)
  }
})

test_that("a fit the class calls valid is not refused here", {
  ## The simplex guard used 1e-10 while the class accepts 1e-8, and a
  ## convex combination cannot amplify the input's deviation, so a valid
  ## fit was rejected by two of the three methods.
  fit <- .gwFit()
  b <- fit@beta
  b[, 1L] <- b[, 1L] + 5e-9
  fit@beta <- b
  expect_true(methods::validObject(fit))
  for (m in c("mean", "amplitude", "median")) {
    expect_no_error(groupWeights(fit, group.by = .gwGroup, method = m))
  }
})

test_that("every aggregation matches a hand loop at three components", {
  ## The guard for the reshape. `byGroup()` relies on `vapply()` filling a
  ## K by n.group matrix down its columns and on `byrow = TRUE` reading it
  ## back the other way, which is right but is not obvious, and the K = 2
  ## fixtures above are square enough that a transposition could survive
  ## them. Three components, five clones in two groups of different size,
  ## labels out of sorted order, amplitudes spanning fifty-fold.
  beta <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.8, 0.1), c(0.2, 0.2, 0.6),
                c(0.5, 0.3, 0.2), c(0.05, 0.05, 0.9))
  dimnames(beta) <- list(paste0("c", 1:5), c("b1", "b2", "b3"))
  fit <- .nullFit(beta)
  s <- c(1, 2, 50, 3, 4)
  fit@scale <- s
  g <- c("Z", "Z", "A", "A", "A")
  lev <- sort(unique(g))

  for (m in c("mean", "median", "amplitude")) {
    hand <- t(vapply(lev, function(l) {
      i <- which(g == l)
      b <- beta[i, , drop = FALSE]
      v <- switch(m,
        mean = colMeans(b),
        median = apply(b, 2L, stats::median),
        amplitude = colSums(s[i] * b) / sum(s[i]))
      if (identical(m, "median")) v / sum(v) else v
    }, numeric(3L)))
    got <- groupWeights(fit, group.by = g, method = m)
    expect_equal(as.vector(got), as.vector(hand), info = m)
    expect_identical(rownames(got), lev, info = m)
    expect_identical(colnames(got), c("b1", "b2", "b3"), info = m)
  }
})
