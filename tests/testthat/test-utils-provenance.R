test_that("provenance records only packages that can change a number", {
  p <- .provenance(call("someFit"), list(a = 1), 7L)
  expect_setequal(names(p$packages),
                  c("immSterna", "RTMB", "TMB", "Matrix", "splines"))
  ## A silent NA in a result's provenance is worse than no provenance at
  ## all, so every name in the list has to resolve where a fit can run.
  expect_false(anyNA(p$packages))
  ## mgcv is the oracle the P-spline construction is checked against, and
  ## is never called while fitting. If it reappears here, the basis
  ## started depending on a Suggests package and a fit can now differ
  ## depending on whether that package happens to be installed.
  expect_false("mgcv" %in% names(p$packages))
  ## Likewise for the two that were dropped.
  expect_false(any(c("data.table", "rlang") %in% names(p$packages)))

  expect_identical(p$seed, 7L)
  expect_true(is.call(p$call))
  expect_identical(p$config, list(a = 1))
  expect_identical(p$r_version, R.version.string)
  expect_s3_class(p$timestamp, "POSIXct")
})

test_that("extra provenance is carried through without being merged away", {
  p <- .provenance(call("f"), list(), 1L, list(n.clone = 12L, note = "x"))
  expect_identical(p$n.clone, 12L)
  expect_identical(p$note, "x")
})

test_that("a method version exists per statistic and unknown keys abort", {
  expect_identical(.methodVersion("fit.sterna"), "sterna.fit/1")
  expect_error(.methodVersion("fit.nonesuch"), "not a known statistic family")
  expect_error(.methodVersion(c("fit.sterna", "select.k")),
               "not a known statistic family")
  ## Every declared family is a single non-empty string, since it is what
  ## an output table carries and what a citation has to quote.
  v <- vapply(names(.METHOD_VERSIONS), .methodVersion, character(1L))
  expect_true(all(nzchar(v)))
  expect_identical(anyDuplicated(v), 0L)
})

test_that("stamping appends the version and refuses a non-table", {
  out <- .stamp(data.frame(x = 1:2), "fit.sterna")
  expect_identical(out$method_version, rep("sterna.fit/1", 2L))
  expect_error(.stamp(matrix(1), "fit.sterna"), "must be a data.frame")
  expect_error(.stamp(data.frame(x = 1), "nope"), "not a known statistic family")
})

test_that("an empty result still carries its stamp", {
  ## `x$col <- <scalar>` is a base R error on a zero-row data frame, so
  ## `.stamp()` killed any statistic that legitimately selected nothing.
  ## Nothing in the suite stamped an empty table, so reverting the fix to
  ## the obvious one-liner left all 1536 assertions green.
  empty <- data.frame(clone = character(0L), weight = numeric(0L),
                      stringsAsFactors = FALSE)
  got <- .stamp(empty, "assign.posterior")
  expect_identical(nrow(got), 0L)
  expect_identical(names(got), c("clone", "weight", "method_version"))
  expect_identical(got$method_version, character(0L))
  expect_s3_class(got, "data.frame")
  ## One row still gets one stamp, which is the case that always worked.
  one <- data.frame(clone = "c1", weight = 1, stringsAsFactors = FALSE)
  expect_identical(.stamp(one, "assign.posterior")$method_version,
                   "assign.posterior/1")
})
