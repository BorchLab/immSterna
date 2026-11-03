## The two house rules this package states as greps over its own sources.
##
## Both are written down in CLAUDE.md, and a rule that is only written
## down drifts. The point of mechanizing them is that a future tidy-up
## has to break loudly rather than quietly remove the thing the rule was
## protecting.
##
## Where these run. `devtools::test()` has the sources two directories up
## and the greps run. `R CMD check` runs the same files against an
## installed copy with no `R/` beside them, so the source greps skip and
## say why. The checkers themselves are proven able to fail in every
## context, because the positive controls run against planted files in
## `tempdir()` and need no sources at all.

test_that("the suppression checker can fail", {
  ## A grep guard that has never fired is indistinguishable from a grep
  ## guard with a broken pattern. So before asking it about this package,
  ## ask it about a file whose answer is known.
  d <- withr::local_tempdir()
  ## The blocks are padded apart by more than the window, so each site's
  ## answer depends on its own annotation and not on the one above it.
  pad <- rep("", 8L)
  writeLines(c(
    "f <- function(x) {",
    "  ## reason: the caller is allowed to pass an unobserved day.",
    "  mean(x, na.rm = TRUE)",
    "}",
    pad,
    "g <- function(x) {",
    "  max(x, na.rm = TRUE)",
    "}",
    pad,
    "h <- function(e) {",
    "  ## reason: the inner solve signals rather than returning.",
    "  tryCatch(e, error = function(e) NULL)",
    "}",
    pad,
    "i <- function(e) suppressWarnings(e)",
    "j <- function(e) suppressMessages(e)",
    "## A comment that merely says tryCatch and na.rm = TRUE is prose.",
    "#' @param x Passed to suppressWarnings, in documentation."
  ), file.path(d, "planted.R"))

  got <- .suppressionSites(file.path(d, "planted.R"))
  ## Five calls, and neither of the two comment lines.
  expect_identical(nrow(got), 5L)
  expect_identical(got$line, c(3L, 14L, 26L, 36L, 37L))
  expect_identical(got$stated, c(TRUE, FALSE, TRUE, FALSE, FALSE))

  ## Every alternative the pattern claims, each on its own planted line,
  ## because four of these were added so that a future tidy-up breaks
  ## loudly and none of them was exercised: narrowing the pattern back to
  ## the original four left this whole file green.
  writeLines(c(
    "a <- function(e) try(e, silent = TRUE)",
    "b <- function(e) withCallingHandlers(e, warning = function(w) NULL)",
    "cc <- function(x) max(x, na.rm = T)",
    "dd <- function(x) max(x, na.rm=T)",
    "ee <- function() options(warn = -1)",
    "ff <- function() options(digits = getOption('digits'), warn = 2)",
    "gg <- function(e) tryCatch(e, error = function(e) NULL)",
    "hh <- function(x) mean(x, na.rm = TRUE)",
    "## try( and withCallingHandlers and na.rm = T in a comment",
    "ii <- function(x) sort(x, decreasing = TRUE)",
    "jj <- function() options(digits = 3)"
  ), file.path(d, "forms.R"))
  forms <- .suppressionSites(file.path(d, "forms.R"))
  ## Eight calls, and neither the comment nor the two lines that only
  ## look like one. `tryCatch(` is one site, not two, so the bare-`try`
  ## alternative must not also match it.
  expect_identical(forms$line, 1:8)
  expect_true(all(!forms$stated))

  ## And the window is a band, not a license: a reason far above the call
  ## does not cover it.
  writeLines(c(
    "## reason: stated once, a long way up.",
    "a <- 1", "b <- 2", "c <- 3", "d <- 4", "e <- 5", "f <- 6",
    "g <- mean(x, na.rm = TRUE)"
  ), file.path(d, "far.R"))
  expect_false(.suppressionSites(file.path(d, "far.R"))$stated)
})

test_that("every suppression in R/ states a reason", {
  src <- .pkgSource()
  skip_if(is.null(src), "package source tree not beside the tests")
  files <- list.files(file.path(src, "R"), pattern = "[.]R$", full.names = TRUE)
  expect_gt(length(files), 20L)

  got <- .suppressionSites(files)
  ## The scanner finding nothing would pass the assertion below without
  ## having looked at anything. This package silences conditions in a
  ## couple of dozen places on purpose, so a count far below that means
  ## the pattern broke, not that the sources got cleaner.
  expect_gt(nrow(got), 15L)
  expect_gt(length(unique(got$file)), 8L)

  bare <- got[!got$stated, , drop = FALSE]
  expect_identical(
    nrow(bare), 0L,
    info = paste0(
      "every tryCatch, suppressWarnings, suppressMessages and ",
      "na.rm = TRUE in R/ needs a `reason:` comment within six lines ",
      "above it. Missing at:\n",
      paste(sprintf("  %s:%d  %s", bare$file, bare$line, bare$code),
            collapse = "\n")
    )
  )
})

test_that("the boundary checker can fail", {
  d <- withr::local_tempdir()
  writeLines(c("#' Weights aggregated per patient.", "f <- function() NULL"),
             file.path(d, "bad.R"))
  writeLines(c("#' Weights aggregated per group.", "f <- function() NULL"),
             file.path(d, "good.R"))
  got <- .boundaryHits(file.path(d, c("bad.R", "good.R")))
  expect_identical(nrow(got), 1L)
  expect_identical(got$file, "bad.R")
  ## Case is not an escape.
  writeLines("## Patient-level evidence.", file.path(d, "caps.R"))
  expect_identical(nrow(.boundaryHits(file.path(d, "caps.R"))), 1L)
})

test_that("R/ and man/ do not know the word", {
  ## The package knows about clones and a user-named grouping column.
  ## Grouping is the caller's to name, and whether a group is a person,
  ## a mouse or a culture is a downstream claim.
  ##
  ## If a genuine citation ever needs the word, this test fails and
  ## somebody decides, which is the intent. It is not a lint to silence.
  src <- .pkgSource()
  skip_if(is.null(src), "package source tree not beside the tests")
  files <- c(
    list.files(file.path(src, "R"), pattern = "[.]R$", full.names = TRUE),
    list.files(file.path(src, "man"), pattern = "[.]Rd$", full.names = TRUE)
  )
  expect_gt(length(files), 40L)

  got <- .boundaryHits(files)
  expect_identical(
    nrow(got), 0L,
    info = paste0(
      "the package boundary is clones plus a user-named grouping ",
      "column. Found at:\n",
      paste(sprintf("  %s:%d  %s", got$file, got$line, got$text),
            collapse = "\n")
    )
  )
})

test_that("an installed package is not mistaken for the source tree", {
  ## The layout `covr::package_coverage()` and
  ## `tools::testInstalledPackage()` run the tests from. It has a
  ## DESCRIPTION naming this package and a directory called `R`, so a
  ## predicate that tests for the directory alone accepts it, and the
  ## greps then fail with zero files scanned rather than skipping. CI
  ## would have broken, not a developer run, which is why no local
  ## mutation test can see this and the predicate is checked directly.
  d <- withr::local_tempdir()

  src <- file.path(d, "source")
  dir.create(file.path(src, "R"), recursive = TRUE)
  writeLines(c("Package: immSterna", "Version: 0.99.0"),
             file.path(src, "DESCRIPTION"))
  writeLines("f <- function() NULL", file.path(src, "R", "utils.R"))
  expect_true(.isPkgSource(src))

  inst <- file.path(d, "installed")
  dir.create(file.path(inst, "R"), recursive = TRUE)
  writeLines(c("Package: immSterna", "Version: 0.99.0", "Built: R 4.5.0"),
             file.path(inst, "DESCRIPTION"))
  ## Exactly what R CMD INSTALL leaves there: a lazy-load database and no
  ## sources.
  for (f in c("immSterna", "immSterna.rdb", "immSterna.rdx")) {
    writeLines("", file.path(inst, "R", f))
  }
  expect_false(.isPkgSource(inst))

  ## And some other package's source tree is not ours either.
  other <- file.path(d, "other")
  dir.create(file.path(other, "R"), recursive = TRUE)
  writeLines("Package: immNephila", file.path(other, "DESCRIPTION"))
  writeLines("f <- function() NULL", file.path(other, "R", "utils.R"))
  expect_false(.isPkgSource(other))

  ## A directory with neither is plainly not it.
  expect_false(.isPkgSource(file.path(d, "nothing")))
})
