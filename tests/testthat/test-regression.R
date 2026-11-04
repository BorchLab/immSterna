## Behavior preservation. Every table this package hands back, frozen on
## one cohort, compared against a fresh run.
##
## This is the test that makes a refactor safe to do and an intentional
## change to a statistic impossible to do quietly. It is not an oracle:
## nothing here says the numbers are right. The oracles live in
## test-oracles-shaped files and the nulls say whether the statistics hold
## their level. This says only that today's answer is yesterday's answer,
## which is the one thing neither of those can see.
##
## Two bands, because they are valid under different conditions.
##
## The loose band always runs. A statistic that changed moves these
## numbers by percent, not by 1e-6, so a band of 1e-3 catches every change
## worth catching and is insensitive to which linear algebra library the
## run used.
##
## The tight band runs only when the fixture was frozen on this platform
## and this BLAS. There it is a real claim: the same code on the same
## machine gives the same answer to 1e-10, and anything less means
## something non-deterministic got into the fit. Elsewhere the optimizer
## takes a different path through the same objective and the claim is not
## this package's to make, so it is skipped and said out loud rather than
## loosened silently.

.frozen <- function() {
  skip_if_not(file.exists(.REGRESSION_PATH),
              "no frozen fixture; run `make refreeze`")
  readRDS(.REGRESSION_PATH)
}

test_that("the comparator can fail", {
  ## A regression test whose comparator has never fired is a regression
  ## test that passes whatever happens. So it is shown each kind of
  ## difference it claims to distinguish.
  base <- list(
    tab = data.frame(clone = c("a", "b"), value = c(1, 2),
                     method_version = "x/1", stringsAsFactors = FALSE),
    shared = list(theta = 10),
    platform = c(platform = "p", blas = "b")
  )
  expect_identical(.regressionCompare(base, base, 1e-10), character(0L))

  ## A number moved.
  m <- base
  m$tab$value <- c(1, 2.5)
  got <- .regressionCompare(base, m, 1e-10)
  expect_length(got, 1L)
  expect_match(got, "tab\\$value")

  ## Within the band it is not a regression.
  m2 <- base
  m2$tab$value <- c(1, 2 * (1 + 1e-12))
  expect_identical(.regressionCompare(base, m2, 1e-10), character(0L))

  ## The stamp moved, so the numbers are not compared at all.
  m3 <- base
  m3$tab$method_version <- "x/2"
  m3$tab$value <- c(99, 99)
  got <- .regressionCompare(base, m3, 1e-10)
  expect_length(got, 1L)
  expect_match(got, "stamp was x/1, is x/2")
  expect_no_match(got, "tab\\$value")

  ## A column was renamed, retyped, or lost.
  m4 <- base
  names(m4$tab)[2L] <- "val"
  expect_match(.regressionCompare(base, m4, 1e-10), "columns were")
  m5 <- base
  m5$tab$value <- as.character(m5$tab$value)
  expect_match(.regressionCompare(base, m5, 1e-10), "column type changed")
  m6 <- base
  m6$tab <- m6$tab[1L, , drop = FALSE]
  expect_match(.regressionCompare(base, m6, 1e-10), "2 rows became 1")

  ## An export appeared, which is one complaint and not a flood.
  m7 <- c(base, list(extra = data.frame(a = 1)))
  expect_length(.regressionCompare(base, m7, 1e-10), 1L)
  expect_match(.regressionCompare(base, m7, 1e-10), "current only \\{extra\\}")

  ## And a scalar outside the data frames.
  m8 <- base
  m8$shared$theta <- 11
  expect_match(.regressionCompare(base, m8, 1e-10), "^shared:")
})

test_that("every frozen table is still produced, with the same shape and stamp", {
  old <- .frozen()
  new <- .regressionTables()

  ## The loose band. Valid everywhere.
  bad <- .regressionCompare(old, new, tolerance = 1e-3)
  expect_identical(
    bad, character(0L),
    info = paste0(
      "a frozen output table changed. If the change was intended, bump ",
      "that statistic's entry in .METHOD_VERSIONS, run `make refreeze`, ",
      "and add a NEWS.md line. If it was not, this is the regression.\n",
      paste(" ", bad, collapse = "\n")
    )
  )
})

test_that("the same code on the same platform gives the same answer", {
  old <- .frozen()
  here <- c(platform = R.version$platform,
            blas = unname(extSoftVersion()[["BLAS"]]))
  skip_if_not(
    identical(old$platform, here),
    sprintf("fixture frozen on %s / %s, running on %s / %s",
            old$platform[["platform"]], basename(old$platform[["blas"]]),
            here[["platform"]], basename(here[["blas"]])))

  new <- .regressionTables()
  bad <- .regressionCompare(old, new, tolerance = 1e-10)
  expect_identical(
    bad, character(0L),
    info = paste0(
      "same platform, same BLAS, different answer to 1e-10. Something ",
      "non-deterministic is in the fit.\n",
      paste(" ", bad, collapse = "\n"))
  )
})

test_that("the fields excluded from the comparison are present and named", {
  ## An exclusion list that names nothing excludes nothing, and an
  ## exclusion list naming a field the fixture does not carry would hide a
  ## field disappearing. Both halves are asserted so the list cannot drift
  ## into being decorative.
  old <- .frozen()
  expect_gt(length(.SHARED_NOT_COMPARED), 0L)
  expect_true(all(.SHARED_NOT_COMPARED %in% names(old$shared)))
  ## And the exclusion is doing something: perturbing an excluded field
  ## passes the comparison while perturbing a compared one does not.
  bent <- old
  bent$shared$status <- old$shared$status + 1L
  expect_identical(.regressionCompare(old, bent, tolerance = 1e-3),
                   character(0L))
  bent2 <- old
  bent2$shared$objective <- old$shared$objective * 2
  expect_gt(length(.regressionCompare(old, bent2, tolerance = 1e-3)), 0L)
})

test_that("the fixture was frozen on a converged fit", {
  ## The reason this cohort and not a smaller one. If a future change to
  ## the engine makes this fit stop converging, the tables above go on
  ## matching each other while meaning nothing, so the property that made
  ## them worth freezing is asserted directly.
  old <- .frozen()
  expect_identical(old$shared$status, 0L)
  expect_lt(old$shared$gradient.norm, 1e-2)
  ## Dispersion near its truth of 20, and weights that have not collapsed
  ## onto one component.
  expect_gt(old$shared$dispersion, 10)
  expect_lt(old$shared$dispersion, 40)
  b <- as.matrix(old$clone.weights[, c("b1", "b2")])
  expect_gt(max(apply(b, 2L, stats::sd)), 1e-2)
})

test_that("the fixture covers every statistic family, or says why not", {
  ## "Every output table this package produces" was a claim in a comment.
  ## This is the check. A family added to `.METHOD_VERSIONS` has to be
  ## either frozen in the fixture or listed in `.REGRESSION_UNFROZEN`
  ## with a reason, so adding a statistic and forgetting to freeze it
  ## fails here rather than silently leaving it unguarded.
  old <- .frozen()
  stamps <- unique(unlist(lapply(old, function(z) {
    if (is.data.frame(z) && "method_version" %in% names(z)) {
      unique(z$method_version)
    } else NULL
  }), use.names = FALSE))
  ## The merged fit's tables carry the merge stamp, and `shared` records
  ## the two version strings directly.
  stamps <- unique(c(stamps, old$shared$method.version,
                     old$shared$merge.version, old$shared$bb.version))
  families <- names(immSterna:::.METHOD_VERSIONS)
  frozen <- families[immSterna:::.METHOD_VERSIONS %in% stamps]

  missing <- setdiff(families, c(frozen, names(.REGRESSION_UNFROZEN)))
  expect_identical(
    missing, character(0L),
    info = paste0(
      "these statistic families are neither frozen in the fixture nor ",
      "listed in .REGRESSION_UNFROZEN with a reason:\n  ",
      paste(missing, collapse = ", "),
      "\nFreeze them in .regressionTables() and run `make refreeze`, or ",
      "say in .REGRESSION_UNFROZEN why they are not frozen here."))

  ## And the other direction: a reason listed for a family that IS frozen
  ## is stale and should go, or the list stops meaning anything.
  stale <- intersect(names(.REGRESSION_UNFROZEN), frozen)
  expect_identical(
    stale, character(0L),
    info = paste0("frozen after all, so remove from .REGRESSION_UNFROZEN: ",
                  paste(stale, collapse = ", ")))

  ## A family that has been dropped from the package should not linger as
  ## an excuse either.
  orphan <- setdiff(names(.REGRESSION_UNFROZEN), families)
  expect_identical(orphan, character(0L))

  cat(sprintf("\n  %d of %d statistic families frozen; %d listed with a reason\n",
              length(frozen), length(families), length(.REGRESSION_UNFROZEN)))
})
