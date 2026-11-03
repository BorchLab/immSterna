.enrichFit <- function(n.unit = 8L, n.clone = 15L, K = 3L, effect = 0) {
  tr <- .hush(simulateTrajectories(
    n.group = n.unit, n.clone = n.clone, K = K,
    times = c(0, 30, 90, 180), seed = 1L,
    condition = rep(c("a", "b"), length.out = n.unit),
    condition.effect = c(effect, rep(0, K - 1L))
  ))
  .hush(runSterna(tr, n.basis = K, lambda = 0.1, seed = 1L))
}

test_that("the nesting unit has to be named", {
  fit <- .enrichFit()
  expect_error(testEnrichment(fit, condition = "condition"), "no default")
  expect_error(testEnrichment(fit, nest.by = ".block"), "condition")
  expect_error(testEnrichment("not a fit", condition = "condition",
                              nest.by = ".block"), "SternaFit")
  ## A permutation p-value from an unseeded run cannot be reproduced.
  expect_error(testEnrichment(fit, condition = "condition",
                              nest.by = ".block"), "seed")
})

test_that("the default method is the one that holds its level", {
  ## A guard. The clone-level test is the published one and it rejects at
  ## 0.873 under a pure null, so making it reachable by default would hand a
  ## caller that rate without their asking.
  expect_identical(eval(formals(testEnrichment)$method)[[1L]], "permutation")
})

test_that("the clone-level test says what it is", {
  fit <- .enrichFit()
  expect_warning(
    testEnrichment(fit, condition = "condition", nest.by = ".block",
                   method = "clone"),
    "0.873"
  )
})

test_that("a result table carries its unit, its method and its correction", {
  fit <- .enrichFit()
  r <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                            seed = 1L, n.perm = 199L))
  expect_s3_class(r, "data.frame")
  expect_identical(nrow(r), fit@K)          # one unordered pair, K components
  expect_setequal(colnames(r),
                  c("component", "group1", "group2", "statistic", "p.value",
                    "n.unit1", "n.unit2", "p.adjusted", "method_version"))
  expect_identical(unique(r$method_version), .methodVersion("test.permutation"))
  expect_identical(attr(r, "n.unit"), 8L)
  expect_identical(attr(r, "n.clone"), nrow(fit@beta))
  expect_identical(attr(r, "adjust"), "BH")
  expect_true(all(r$p.adjusted >= r$p.value - 1e-12))
  expect_identical(r$n.unit1 + r$n.unit2, rep(8L, fit@K))
})

test_that("an add-one permutation p-value is never zero", {
  ## Without the added one a permutation p-value can be exactly zero,
  ## which is not a p-value: it claims more evidence than the number of
  ## permutations can supply.
  fit <- .enrichFit(effect = 6)
  r <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                            seed = 1L, n.perm = 99L))
  expect_gte(min(r$p.value), 1 / 100)
  expect_true(all(r$p.value <= 1))
})

test_that("the permutation statistic sums to zero across components", {
  ## An algebraic oracle on the aggregation, with no simulation in it.
  ## Each clone's weights sum to one, so a unit's column mean sums to
  ## one, so the difference between two groups of units sums to exactly
  ## zero over components. Transposing the aggregate or summing instead
  ## of averaging break it.
  ##
  ## Dropping the per-pair unit restriction does not, and an earlier
  ## version of this comment claimed it did. With two condition levels
  ## the restriction selects everything, so deleting it is a
  ## bit-identical no-op here and everywhere else in the package. The
  ## three-level block below is what covers it.
  ##
  ## It is specific to `aggregate = "mean"`. Component-wise medians do
  ## not sum to one, which is the same reason
  ## `groupWeights(method = "median")` has to renormalize, and the
  ## measured departure on this fixture is the control showing the
  ## assertion is not vacuous.
  fit <- .enrichFit(n.unit = 10L, effect = 3)
  r <- .hush(testEnrichment(fit, condition = "condition",
                            nest.by = ".block", seed = 1L, n.perm = 99L))
  expect_equal(sum(r$statistic), 0, tolerance = 1e-12)

  m <- .hush(testEnrichment(fit, condition = "condition",
                            nest.by = ".block", seed = 1L, n.perm = 99L,
                            aggregate = "median"))
  cat(sprintf("\n  sum of the statistic: mean %.2e, median %.2e\n",
              sum(r$statistic), sum(m$statistic)))
  expect_gt(abs(sum(m$statistic)), 1e-6)
})

test_that("a one-sided alternative tests every ordered pair", {
  fit <- .enrichFit()
  two <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                              seed = 1L, n.perm = 99L))
  one <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                              seed = 1L, n.perm = 99L, alternative = "greater"))
  ## Which is what the published analysis did, and it doubles the number
  ## of tests before the correction is applied.
  expect_identical(nrow(one), 2L * nrow(two))
  expect_setequal(paste(one$group1, one$group2), c("a b", "b a"))
})

test_that("a one-sided permutation p-value reads the direction it asked for", {
  ## The SHAPE of the one-sided table is asserted above. The number was
  ## not, anywhere, so deleting the `alternative` switch in the
  ## permutation branch and always applying the two-sided rule left the
  ## whole package green, this file and the power blocks in
  ## test-nulls.R included. Measured with that mutation in place on an
  ## eight-unit fixture: the component whose statistic is -0.4987 is
  ## reported at p = 0.033 for the hypothesis that its first group is
  ## HIGHER, which is the hypothesis the data contradicts most. That is
  ## the published ordered-pair comparison this argument exists to
  ## reproduce.
  fit <- .enrichFit(n.unit = 10L, effect = 4)
  run <- function(alt) {
    .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                         seed = 1L, n.perm = 199L, alternative = alt))
  }
  two <- run("two.sided")
  gt <- run("greater")
  lt <- run("less")

  ## Line up the ordered rows that share the two-sided orientation, so
  ## the statistic is the same number in all three tables.
  key <- function(x) paste(x$component, x$group1, x$group2)
  i <- match(key(two), key(gt))
  j <- match(key(two), key(lt))
  expect_false(anyNA(c(i, j)))
  expect_equal(gt$statistic[i], two$statistic)
  expect_equal(lt$statistic[j], two$statistic)

  ## The direction is the entire content of the argument. A positive
  ## statistic is evidence for "greater" and against "less".
  pos <- two$statistic > 0
  expect_true(any(pos))
  expect_true(any(!pos))
  expect_true(all(gt$p.value[i][pos] < lt$p.value[j][pos]))
  expect_true(all(lt$p.value[j][!pos] < gt$p.value[i][!pos]))

  ## And the two sides are different numbers, which is exactly what the
  ## mutation collapsed.
  expect_true(all(abs(gt$p.value[i] - lt$p.value[j]) > 1e-9))
})

test_that("a permutation p-value is reproducible and leaves the stream alone", {
  ## `seed` is a required argument and nothing asserted that it did
  ## anything, so `.withSeed()` and its `on.exit(.restoreSeed())` could
  ## both be deleted with every other assertion in the package still
  ## passing. Measured with that mutation in place: the same fit at the
  ## same seed returns p = 0.005, 0.005, 0.010, 0.005, 0.005, 0.005
  ## across six ambient RNG states, and the call leaves the caller's
  ## stream advanced. `runSterna()`, `selectK()` and
  ## `simulateTrajectories()` each already have this block; this
  ## function had only the error for the missing argument.
  fit <- .enrichFit(n.unit = 10L)
  run <- function(seed) {
    .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                         seed = seed, n.perm = 199L))
  }
  expect_identical(run(1L)$p.value, run(1L)$p.value)
  ## A different seed is a different draw. On this fixture the effect is
  ## zero, so every p-value sits in the interior rather than pinned at
  ## the add-one floor where any two draws would agree.
  expect_false(identical(run(1L)$p.value, run(99L)$p.value))

  set.seed(4)
  want <- stats::runif(3L)
  set.seed(4)
  invisible(run(1L))
  expect_identical(stats::runif(3L), want)
})

test_that("the add-one is in the p-value, exactly", {
  ## The floor assertion above can only fire when the extreme count is
  ## zero, and on its own fixture it is not, so dropping the add-one and
  ## returning `sum(extreme)/n.perm` passed it: measured 0.0505, 0.0101
  ## and 0.0909 against a floor of 0.01. It also passed the frozen
  ## regression table, because `all.equal(0.001, 0, tolerance = 1e-3)`
  ## is TRUE.
  ##
  ## The algebraic form fires whatever the count. With the add-one,
  ## `p * (1 + n.perm)` is the integer `1 + count`. Without it, it is
  ## `count * (1 + n.perm) / n.perm`, which is integral only when
  ## `n.perm` divides `count`, since `gcd(n.perm, n.perm + 1) = 1`. So
  ## the only counts that survive are 0 and `n.perm`, and the second
  ## assertion is what catches a count of 0.
  np <- 199L
  r <- .hush(testEnrichment(.enrichFit(n.unit = 10L, effect = 1),
                            condition = "condition", nest.by = ".block",
                            seed = 1L, n.perm = np))
  k <- r$p.value * (1 + np)
  expect_equal(k, round(k), tolerance = 1e-9)
  expect_gte(min(k), 1)

  ## And a fixture where the floor is genuinely attained, so the floor
  ## assertion itself has content rather than being satisfied by any
  ## small number.
  s <- .hush(testEnrichment(.enrichFit(n.unit = 16L, effect = 4),
                            condition = "condition", nest.by = ".block",
                            seed = 1L, n.perm = np))
  expect_equal(min(s$p.value), 1 / (1 + np))
})

test_that("a pairwise comparison uses only the pair's own units", {
  ## `keep.u` restricts both the statistic and the permutation null to
  ## the two levels being compared. Every fixture in this package has
  ## exactly two condition levels, where that restriction selects
  ## everything, so deleting it was a bit-identical no-op across the
  ## whole suite and the design this function documents reproducing, all
  ## ordered pairs of grades, had no numeric assertion on it at all.
  ## Measured with the restriction deleted on four 18-unit cohorts, the
  ## g1-against-g2 p-value moves 0.6635, 0.2165, 0.5915, 0.1030 to
  ## 0.7920, 0.1750, 0.5650, 0.0685 with the statistic unchanged.
  ##
  ## The invariant needs no reference implementation: changing a third
  ## group's weights cannot move a comparison between the other two.
  ## Without the restriction it does, because the permuted labels then
  ## draw on the third group's values.
  withr::with_seed(11L, {
    n.unit <- 18L
    unit <- paste0("s", rep(seq_len(n.unit), each = 20L))
    cond <- stats::setNames(rep(c("g1", "g2", "g3"), each = 6L),
                            paste0("s", seq_len(n.unit)))
    beta <- matrix(stats::rgamma(length(unit) * 3L, shape = 4), ncol = 3L)
    beta <- beta / rowSums(beta)

    ## Replace only the third group's clones, with something lopsided so
    ## the perturbation is not subtle.
    i3 <- cond[unit] == "g3"
    g <- matrix(stats::rgamma(sum(i3) * 3L,
                              shape = rep(c(20, 1, 1), sum(i3))),
                ncol = 3L, byrow = TRUE)
    moved <- beta
    moved[i3, ] <- g / rowSums(g)

    run <- function(b) {
      .hush(testEnrichment(.nullFit(b), condition = cond, nest.by = unit,
                           seed = 1L, n.perm = 199L))
    }
    a <- run(beta)
    b <- run(moved)
    expect_identical(nrow(a), 9L)

    ## The comparisons that do not involve g3. `p.adjusted` is excluded
    ## on purpose: BH runs over all nine rows, so it legitimately moves.
    ##
    ## The statistic half of this is seed-independent. The p-value half
    ## is not, and it is the load-bearing one, because deleting the
    ## restriction leaves the statistic unchanged and moves only the
    ## null. So this block also fails if `.withSeed()` is removed, and
    ## the block above is the one that names that cause.
    keep <- a$group1 != "g3" & a$group2 != "g3"
    expect_identical(sum(keep), 3L)
    expect_equal(a$statistic[keep], b$statistic[keep])
    expect_identical(a$p.value[keep], b$p.value[keep])

    ## And the g3 comparisons did move, or the perturbation did nothing
    ## and the assertion above is vacuous.
    expect_false(identical(a$p.value[!keep], b$p.value[!keep]))
  })
})

test_that("the condition can be a vector, and must cover every unit", {
  fit <- .enrichFit()
  unit <- as.character(SummarizedExperiment::rowData(fit@data)$.block)
  lev <- sort(unique(unit))
  cond <- stats::setNames(rep(c("x", "y"), length.out = length(lev)), lev)

  r <- .hush(testEnrichment(fit, condition = cond, nest.by = unit,
                            seed = 1L, n.perm = 99L))
  expect_identical(nrow(r), fit@K)
  expect_setequal(c(r$group1, r$group2), c("x", "y"))

  expect_error(testEnrichment(fit, condition = unname(cond), nest.by = unit,
                              seed = 1L), "named vector")
  expect_error(testEnrichment(fit, condition = cond[-1L], nest.by = unit,
                              seed = 1L), "absent from")
  expect_error(testEnrichment(fit, condition = cond, nest.by = unit[-1L],
                              seed = 1L), "nest.by.* value per clone")
})

test_that("a condition that varies inside a unit is refused", {
  fit <- .enrichFit()
  ## Clone-level, deliberately inconsistent within a block.
  rd <- SummarizedExperiment::rowData(fit@data)
  rd$bogus <- rep(c("a", "b"), length.out = nrow(rd))
  SummarizedExperiment::rowData(fit@data) <- rd
  expect_error(
    testEnrichment(fit, condition = "bogus", nest.by = ".block", seed = 1L),
    "not constant within"
  )
})

test_that("a sample-level condition needs the block as the nesting unit", {
  fit <- .enrichFit()
  unit <- as.character(SummarizedExperiment::rowData(fit@data)$.block)
  ## `condition` lives in colData, so it describes samples. Nesting by
  ## anything other than the observable block leaves no mapping.
  expect_error(
    testEnrichment(fit, condition = "condition", nest.by = unit, seed = 1L),
    "no data to look it up in|colData"
  )
  expect_silent(suppressMessages(
    testEnrichment(fit, condition = "condition", nest.by = ".block",
                   seed = 1L, n.perm = 99L)
  ))
})

test_that("unknown columns and single-level conditions are refused", {
  fit <- .enrichFit()
  expect_error(testEnrichment(fit, condition = "nope", nest.by = ".block",
                              seed = 1L), "was not found")
  expect_error(testEnrichment(fit, condition = "condition", nest.by = "nope",
                              seed = 1L), "not in")

  unit <- as.character(SummarizedExperiment::rowData(fit@data)$.block)
  lev <- sort(unique(unit))
  one <- stats::setNames(rep("only", length(lev)), lev)
  expect_error(testEnrichment(fit, condition = one, nest.by = unit, seed = 1L),
               "nothing to compare")
})

test_that("the mixed model is two-sided only and needs lme4", {
  skip_if_not_installed("lme4")
  fit <- .enrichFit()
  expect_error(
    testEnrichment(fit, condition = "condition", nest.by = ".block",
                   method = "mixed", alternative = "greater"),
    "only tests two-sided"
  )
  r <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                            method = "mixed"))
  expect_identical(unique(r$method_version), .methodVersion("test.mixed"))
  expect_true(all(r$statistic >= 0))
})

test_that("each method stamps its own version", {
  fit <- .enrichFit()
  for (m in c("permutation", "summary", "clone")) {
    r <- .hush(testEnrichment(fit, condition = "condition", nest.by = ".block",
                              method = m, seed = 1L, n.perm = 99L))
    expect_identical(unique(r$method_version), .methodVersion(paste0("test.", m)))
  }
})
