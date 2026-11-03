.linBulk <- function(scoped = TRUE) {
  d <- .toyBulk()
  lin <- c(CASSL = "L1", CASSF = "L2", CASSY = "L3")[d$aa]
  d$lin <- if (scoped) paste0(d$subject, "_", lin) else unname(lin)
  d
}

.linKey <- function(mode = "column", scope.by = "subject") {
  cloneKey(mode, clone.call = "lin", scope.by = scope.by)
}

test_that("a called lineage column is accepted when it respects the scope", {
  tr <- .toyCombine(.linBulk(), clone.key = .linKey())
  expect_identical(rownames(tr)[1L], "A|A_L1")
  expect_identical(SummarizedExperiment::rowData(tr)$lin[1L], "A_L1")
  expect_identical(trajectoryDesign(tr)$cloneKey$mode, "column")
})

test_that("a lineage crossing a closed scope is refused", {
  expect_error(
    .toyCombine(.linBulk(scoped = FALSE), clone.key = .linKey()),
    "more than one scope"
  )
  ## The same ids are fine with no scope, where one id is one trajectory.
  tr <- .toyCombine(.linBulk(scoped = FALSE), clone.key = .linKey(scope.by = NULL))
  expect_identical(nrow(tr), 3L)
})

test_that("a missing lineage id is refused, while a missing sequence is dropped", {
  d <- .linBulk()
  d$lin[c(1L, 4L)] <- NA
  expect_error(.toyCombine(d, clone.key = .linKey()), "Refused under")
  expect_error(.toyCombine(d, clone.key = .linKey()), "singleton lineages")

  ## reason: the same two rows under exact mode are cells with no recovered
  ## receptor, which is not a clone and not an error.
  d2 <- .toyBulk()
  d2$aa[c(1L, 4L)] <- NA
  msgs <- testthat::capture_messages(tr <- combineTrajectories(
    d2, clone.key = .toyBulkKey(), time.by = "day", sample.by = "sample",
    depth.by = "total", count.by = "count", min.timepoints = 1L
  ))
  expect_match(msgs, "Dropping 2 rows", all = FALSE)
  expect_false("A|CASSL" %in% rownames(tr))
})

test_that("an empty identity counts as missing", {
  d <- .linBulk()
  d$lin[1L] <- ""
  expect_error(.toyCombine(d, clone.key = .linKey()), "no lineage id")
})

test_that("clone annotations join on identity plus whatever scope they carry", {
  ann <- data.frame(aa = c("CASSL", "CASSF"), subject = c("A", "A"),
                    drtc = c("CD4", "CD8"), stringsAsFactors = FALSE)
  tr <- .toyCombine(clone.annotations = ann)
  expect_identical(SummarizedExperiment::rowData(tr)$drtc,
                   c("CD4", "CD8", NA, NA, NA, NA))

  ## Without the scope column the annotation broadcasts across subjects.
  tr <- .toyCombine(clone.annotations = ann[, c("aa", "drtc")])
  expect_identical(SummarizedExperiment::rowData(tr)$drtc,
                   c("CD4", "CD8", NA, "CD4", "CD8", NA))
})

test_that("an ambiguous or useless annotation table is refused", {
  ann <- data.frame(aa = c("CASSL", "CASSL"), drtc = c("CD4", "CD8"),
                    stringsAsFactors = FALSE)
  expect_error(.toyCombine(clone.annotations = ann), "not unique")

  expect_error(.toyCombine(clone.annotations = data.frame(aa = "CASSL")),
               "carries nothing beyond")
  expect_error(
    .toyCombine(clone.annotations = data.frame(aa = "CASSL", nTimepoints = 1)),
    "would overwrite row data"
  )
  expect_error(.toyCombine(clone.annotations = data.frame(x = 1, y = 2)),
               "not in .clone.annotations")
})

test_that("an annotation table that matches nothing warns rather than passes quietly", {
  expect_warning(
    .toyCombine(clone.annotations = data.frame(aa = "ZZZ", drtc = "CD4")),
    "No clone matched"
  )
})
