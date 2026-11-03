test_that("a bulk cohort round trips to counts, depth and scope", {
  tr <- .toyCombine()
  expect_s4_class(tr, "TrajectorySet")
  expect_identical(dim(tr), c(6L, 4L))

  m <- as.matrix(SummarizedExperiment::assay(tr, "count"))
  expect_identical(m["A|CASSL", "a0"], 5)
  expect_identical(m["A|CASSL", "a30"], 9)
  ## Out of block, so never observed and never observable.
  expect_identical(m["B|CASSL", "a0"], 0)

  cd <- SummarizedExperiment::colData(tr)
  ## depth.by = "total" sums the supplied counts within a sample
  expect_identical(as.numeric(cd$.depth), c(7, 8, 10, 10))
  expect_identical(as.character(cd$.block), c("A", "B", "A", "B"))

  rd <- SummarizedExperiment::rowData(tr)
  expect_identical(as.integer(rd$nTimepoints), c(2L, 1L, 1L, 1L, 2L, 1L))
  expect_identical(as.numeric(rd$totalCount), c(14, 1, 2, 4, 11, 3))
  expect_identical(rd$aa, rep(c("CASSL", "CASSF", "CASSY"), 2L))
})

test_that("columns are ordered by time", {
  tr <- .toyCombine()
  expect_identical(colnames(tr), c("a0", "b0", "a30", "b30"))
  expect_true(!is.unsorted(SummarizedExperiment::colData(tr)[[tr@timeVar]]))
})

test_that("the three observation states are what the flat table enumerates", {
  tr <- .toyCombine()
  fl <- .flattenTrajectories(tr)

  ## 3 clones x 2 samples x 2 subjects, not 6 x 4. The 12 cross-subject
  ## pairs are not observations and are never enumerated.
  expect_identical(length(fl$count), 12L)
  expect_identical(sum(fl$count > 0), 8L)
  expect_identical(sum(fl$count == 0), 4L)

  ## Every enumerated pair is in block.
  rb <- as.character(SummarizedExperiment::rowData(tr)$.block)
  cb <- as.character(SummarizedExperiment::colData(tr)$.block)
  expect_true(all(rb[fl$clone] == cb[fl$sample]))

  ## Depth and time travel with the sample, not the clone.
  expect_identical(fl$depth, as.numeric(SummarizedExperiment::colData(tr)$.depth)[fl$sample])
  expect_identical(fl$time, as.numeric(SummarizedExperiment::colData(tr)$day)[fl$sample])
  expect_null(fl$floor)
})

test_that("no enumerated pair lies outside a clone's block, for any scope", {
  for (scope in list("subject", NULL)) {
    tr <- .toyCombine(clone.key = .toyBulkKey(scope.by = scope))
    fl <- .flattenTrajectories(tr)
    rb <- as.character(SummarizedExperiment::rowData(tr)$.block)
    cb <- as.character(SummarizedExperiment::colData(tr)$.block)
    expect_true(all(rb[fl$clone] == cb[fl$sample]))
    ## A global scope makes every sample observable for every clone.
    if (is.null(scope)) expect_identical(length(fl$count), 3L * 4L)
  }
})

test_that("a global scope pools identity across subjects", {
  tr <- .toyCombine(clone.key = .toyBulkKey(scope.by = NULL))
  expect_identical(nrow(tr), 3L)
  expect_identical(rownames(tr), c("CASSL", "CASSF", "CASSY"))
  m <- as.matrix(SummarizedExperiment::assay(tr, "count"))
  expect_identical(m["CASSL", "b0"], 4)
})

test_that("rows sharing a clone and a sample are summed", {
  d <- .toyBulk()
  extra <- d[d$sample == "a0" & d$aa == "CASSL", ]
  extra$count <- 11
  tr <- .toyCombine(rbind(d, extra))
  expect_identical(as.matrix(SummarizedExperiment::assay(tr, "count"))["A|CASSL", "a0"], 16)
  ## and the derived depth sees the added templates
  expect_identical(as.numeric(SummarizedExperiment::colData(tr)$.depth)[1L], 18)
})

test_that("the timepoint filter removes clones and says how many", {
  msgs <- testthat::capture_messages(
    tr <- combineTrajectories(
      .toyBulk(), clone.key = .toyBulkKey(), time.by = "day",
      sample.by = "sample", depth.by = "total", count.by = "count",
      min.timepoints = 2L
    )
  )
  expect_match(msgs, "4 removed", all = FALSE)
  expect_identical(rownames(tr), c("A|CASSL", "B|CASSF"))
  ## Depth is a property of the sample, so the filter does not change it.
  expect_identical(as.numeric(SummarizedExperiment::colData(tr)$.depth), c(7, 8, 10, 10))
  expect_error(.toyCombine(min.timepoints = 9L), "No clone reaches")
})

test_that("provenance records what was declared and what was dropped", {
  tr <- .toyCombine(min.timepoints = 2L)
  p <- S4Vectors::metadata(tr)$provenance
  expect_identical(p$config$depth.by, "total")
  expect_identical(p$config$min.timepoints, 2L)
  expect_identical(p$config$n.clone.in, 6L)
  expect_identical(p$config$n.clone.kept, 2L)
  expect_identical(p$config$source, "bulk long table")
  expect_identical(tr@methodVersion, .methodVersion("trajectory.set"))
})

test_that("sample metadata and row-level metadata must agree", {
  meta <- data.frame(row.names = c("a0", "a30", "b0", "b30"), day = c(0, 30, 0, 30))
  expect_s4_class(.toyCombine(sample.meta = meta), "TrajectorySet")

  meta$day <- c(0, 7, 0, 30)
  expect_error(.toyCombine(sample.meta = meta), "they disagree")
})

test_that("metadata may be keyed by row name or by a column", {
  meta <- data.frame(sample = c("a0", "a30", "b0", "b30"), visit = c(1, 2, 1, 2))
  tr <- .toyCombine(sample.meta = meta)
  expect_identical(as.numeric(SummarizedExperiment::colData(tr)$visit), c(1, 1, 2, 2))

  bad <- meta
  colnames(bad)[1L] <- "id"
  expect_error(.toyCombine(sample.meta = bad), "automatic row names")
})

test_that("a missing or incomplete contract fails loudly", {
  expect_error(.toyCombine(time.by = "visit_label"), "was not found")
  expect_error(.toyCombine(group.by = "center"), "was not found")
  expect_error(.toyCombine(count.by = NULL), "count.by. is required")
  expect_error(.toyCombine(sample.by = NULL), "sample.by. is required")
  expect_error(.toyCombine(depth.by = NULL), "depth.by. is required")
  expect_error(.toyCombine(input.data = 1:5), "not an accepted shape")
  expect_error(.toyCombine(input.data = .toyTrajectorySet()), "already a")

  d <- .toyBulk()
  d$day <- as.character(d$day)
  expect_error(.toyCombine(d), "not numeric")

  d <- .toyBulk()
  d$day[1L] <- 99
  expect_error(.toyCombine(d), "not constant within a sample")

  d <- .toyBulk()
  d$count[1L] <- -1
  expect_error(.toyCombine(d), "negative")

  d <- .toyBulk()
  d$count[1L] <- 1.5
  expect_error(.toyCombine(d), "not integral")

  d <- .toyBulk()
  d$count <- 0
  expect_error(.toyCombine(d), "Depth must be positive")
})

test_that("the key separator may not occur inside a key component", {
  d <- .toyBulk()
  d$aa <- paste0(d$aa, "|x")
  expect_error(.toyCombine(d), "separator")
  expect_s4_class(.toyCombine(d, clone.key = .toyBulkKey(sep = "@")), "TrajectorySet")
})

test_that("a sample absent from the metadata is named, not dropped", {
  meta <- data.frame(row.names = c("a0", "a30", "b0"), day = c(0, 30, 0))
  expect_error(.toyCombine(sample.meta = meta), "absent from")

  meta <- data.frame(sample = c("a0", "a0", "a30", "b0", "b30"), day = c(0, 0, 30, 0, 30))
  expect_error(.toyCombine(sample.meta = meta), "duplicated sample keys")
})

test_that("a reserved depth word may not collide with a column", {
  meta <- data.frame(row.names = c("a0", "a30", "b0", "b30"), total = c(1, 2, 3, 4))
  expect_error(.toyCombine(sample.meta = meta), "reserved depth specification")
})

test_that("a named depth column is read rather than derived", {
  meta <- data.frame(row.names = c("a0", "a30", "b0", "b30"),
                     templates = c(1e4, 2e4, 5e3, 3e4))
  tr <- .toyCombine(sample.meta = meta, depth.by = "templates")
  expect_identical(as.numeric(SummarizedExperiment::colData(tr)$.depth), c(1e4, 5e3, 2e4, 3e4))
  expect_identical(tr@depthVar, ".depth")

  meta$templates <- c(1e4, 0, 5e3, 3e4)
  expect_error(.toyCombine(sample.meta = meta, depth.by = "templates"), "must be positive")
})

test_that("a per-sample detection floor is carried", {
  meta <- data.frame(row.names = c("a0", "a30", "b0", "b30"), floor = c(1, 1, 2, 2))
  tr <- .toyCombine(sample.meta = meta, floor.by = "floor")
  expect_identical(tr@floorVar, "floor")
  expect_identical(.flattenTrajectories(tr)$floor,
                   as.numeric(SummarizedExperiment::colData(tr)$floor)[.flattenTrajectories(tr)$sample])
})
