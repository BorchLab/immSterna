test_that("exact matching is the comparator, and lineage calling beats it", {
  skip_if_not_installed("scoper")
  skip_if_not_installed("shazam")
  skip_if_not_installed("digest")
  ## Somatic hypermutation fragments one lineage into many exact
  ## sequences, which is the whole reason this step exists. Measured on a
  ## repertoire of 25 known lineages plus 300 unrelated background
  ## sequences: scoper recovers the truth exactly, exact matching does
  ## not come close.
  set.seed(1)
  d <- .lineageSim()
  called <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                                j.by = "j", scope.by = "subject",
                                method = "scoper"))
  exact <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                               j.by = "j", scope.by = "subject",
                               method = "identical"))

  expect_equal(.adjustedRand(d$truth, called$lineage), 1, tolerance = 0.05)
  ## The positive control. If exact matching ever stops failing, the
  ## simulation stopped generating hypermutation and the comparison above
  ## became vacuous.
  expect_lt(.adjustedRand(d$truth, exact$lineage), 0.3)
  expect_gt(length(unique(exact$lineage)), length(unique(called$lineage)))
  ## 25 lineages plus 300 singletons.
  expect_equal(length(unique(called$lineage)), 325L, tolerance = 5)
})

test_that("a lineage's name is a function of its membership and nothing else", {
  skip_if_not_installed("scoper")
  skip_if_not_installed("digest")
  set.seed(2)
  d <- .lineageSim(n.lineage = 10L, n.member = 8L, n.background = 60L)
  a <- .quiet(callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
                           scope.by = "subject", method = "scoper",
                           threshold = 0.2))
  set.seed(9)
  perm <- sample(nrow(d))
  b <- .quiet(callLineages(d[perm, ], junction.by = "junction", v.by = "v",
                           j.by = "j", scope.by = "subject",
                           method = "scoper", threshold = 0.2))
  ## Byte-identical, row for row, after permuting the input.
  expect_identical(a$lineage[perm], b$lineage)
})

test_that("identical sequences always land in the same lineage", {
  skip_if_not_installed("scoper")
  skip_if_not_installed("digest")
  ## A stronger invariant than order invariance, and the one that caught a
  ## real bug: scoper returns its rows grouped rather than in the order it
  ## was given, so reading clone_id positionally assigns one sequence's
  ## lineage to another. Order invariance alone does not notice, because
  ## the scrambling is deterministic.
  set.seed(3)
  d <- .lineageSim(n.lineage = 12L, n.member = 10L, n.background = 80L,
                   mut = 0.03)
  r <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                           j.by = "j", scope.by = "subject",
                           method = "scoper", threshold = 0.2))
  key <- paste(d$junction, d$v, d$j)
  expect_true(any(duplicated(key)))
  expect_true(all(tapply(r$lineage, key,
                         function(z) length(unique(z))) == 1L))
})

test_that("a singleton is a lineage, and a name carries what is constant", {
  skip_if_not_installed("digest")
  d <- data.frame(
    subject = "A",
    junction = c("TGTGCGAGAG", "TGTGCGAGAG", "TGTGCGAGAC", "TTTTTTTTTT"),
    v = c("IGHV1-2", "IGHV1-2", "IGHV1-2", "IGHV3-23"),
    j = "IGHJ4", stringsAsFactors = FALSE
  )
  r <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                           j.by = "j", scope.by = "subject",
                           method = "identical"))
  ## Three lineages: the duplicate pair, and two singletons. Never NA.
  expect_length(unique(r$lineage), 3L)
  expect_false(anyNA(r$lineage))
  expect_identical(r$lineage[1L], r$lineage[2L])
  ## The name says the scope, the V, the J, the length and a hash.
  expect_match(r$lineage[1L], "^A_IGHV1-2_IGHJ4_L10_[0-9a-f]{16}$")

  ## A lineage spanning two V genes says so, rather than picking one.
  nm <- .lineageNames(member = c(1L, 1L), scope = c("A", "A"),
                      junction = c("AAAA", "CCCC"), v = c("V1", "V2"),
                      j = c("J1", "J1"))
  expect_match(nm[1L], "^A_\\*_J1_L4_[0-9a-f]{16}$")
})

test_that("a hash collision is an error, not a risk", {
  skip_if_not_installed("digest")
  ## Eight hex characters, measured, collide four times in 200,000
  ## strings, which one subject's repertoire reaches. Rather than trust
  ## the width, two membership sets sharing a name is checked for.
  expect_error(
    .lineageNames(member = c(1L, 2L), scope = c("A", "A"),
                  junction = c("AAAA", "AAAA"), v = c("V1", "V1"),
                  j = c("J1", "J1")),
    "same name"
  )
})

test_that("single linkage is refused", {
  ## scoper's own default. It chains: one intermediate sequence merges two
  ## lineages that are nowhere near each other.
  d <- .lineageSim(n.lineage = 3L, n.member = 4L, n.background = 5L)
  expect_error(
    callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
                 linkage = "single"),
    "must not be"
  )
})

test_that("an old scRepertoire is refused by version, not by sniffing", {
  skip_if_not_installed("scRepertoire")
  d <- .lineageSim(n.lineage = 3L, n.member = 4L, n.background = 5L)
  v <- utils::packageVersion("scRepertoire")
  if (v <= package_version("2.6.2")) {
    ## In 2.6.2 clonalCluster() answers chain = "both" with a hardcoded
    ## c("TRA", "TRB"), which is combineBCR()'s default path, so BCR data
    ## reads D as J in the heavy slot.
    expect_error(
      callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
                   method = "scRepertoire"),
      "reads BCR chains wrongly"
    )
  } else {
    expect_error(
      callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
                   method = "scRepertoire"),
      "not wired up"
    )
  }
})

test_that("the declared columns are declared, and the shapes round trip", {
  skip_if_not_installed("digest")
  d <- .lineageSim(n.lineage = 4L, n.member = 5L, n.background = 10L)
  ok <- function(x, ...) .quiet(callLineages(x, junction.by = "junction",
                                             v.by = "v", j.by = "j",
                                             method = "identical", ...))

  expect_error(callLineages(d, junction.by = "nope", v.by = "v", j.by = "j",
                            method = "identical"), "not in")
  expect_error(callLineages(d, junction.by = "junction", v.by = "v"), "j.by")
  expect_error(ok(d, column = "subject"), "already exists")
  expect_error(ok(1:5), "not a shape")

  ## A list of data frames comes back a list, with each element extended.
  parts <- split(d, d$v)
  out <- ok(parts)
  expect_type(out, "list")
  expect_identical(lengths(lapply(out, rownames)), lengths(lapply(parts, rownames)))
  expect_true(all(vapply(out, function(z) "lineage" %in% colnames(z),
                         logical(1L))))
  ## And the answer is the same whichever shape it arrived in.
  flat <- ok(d)
  expect_setequal(unlist(lapply(out, `[[`, "lineage")), flat$lineage)
})

test_that("lineages are not called on a TrajectorySet", {
  tr <- .toyCombine()
  expect_error(
    callLineages(tr, junction.by = "junction", v.by = "v", j.by = "j"),
    "before trajectories are built"
  )
})

test_that("an estimated threshold is reported, and refused when unsupported", {
  skip_if_not_installed("shazam")
  skip_if_not_installed("scoper")
  set.seed(4)
  d <- .lineageSim(n.lineage = 20L, n.member = 10L, n.background = 200L)
  expect_message(
    callLineages(d, junction.by = "junction", v.by = "v", j.by = "j",
                 scope.by = "subject", method = "scoper"),
    "Threshold estimated at"
  )
  ## Too few sequences to estimate from is an error rather than a guess.
  tiny <- .lineageSim(n.lineage = 2L, n.member = 3L, n.background = 4L)
  expect_error(
    .quiet(callLineages(tiny, junction.by = "junction", v.by = "v",
                        j.by = "j", method = "scoper")),
    "too few|no threshold"
  )
})

test_that("pooling across timepoints is what keeps a lineage one lineage", {
  skip_if_not_installed("scoper")
  skip_if_not_installed("digest")
  ## Calling per sample gives the same lineage a different identity at
  ## every visit, which is the one thing a longitudinal analysis cannot
  ## survive. callLineages pools every timepoint inside a scope.
  set.seed(5)
  d <- .lineageSim(n.lineage = 12L, n.member = 12L, n.background = 100L)
  pooled <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                                j.by = "j", scope.by = "subject",
                                method = "scoper", threshold = 0.2))
  per.day <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                                 j.by = "j", scope.by = c("subject", "day"),
                                 method = "scoper", threshold = 0.2))
  expect_gt(length(unique(per.day$lineage)), length(unique(pooled$lineage)))
  ## And the fragmentation is specifically across time: a pooled lineage
  ## seen at several days becomes several per-day lineages.
  n.per <- tapply(per.day$lineage, pooled$lineage, function(z) length(unique(z)))
  expect_gt(max(n.per), 1L)
})

test_that("a called lineage drives a trajectory fit end to end", {
  skip_if_not_installed("scoper")
  skip_if_not_installed("digest")
  ## The milestone's point: lineage column in, trajectories out.
  set.seed(6)
  d <- .lineageSim(n.lineage = 20L, n.member = 20L, n.background = 60L)
  d$count <- stats::rpois(nrow(d), 12L) + 1L
  d$sample <- paste0(d$subject, "_t", d$day)
  called <- .quiet(callLineages(d, junction.by = "junction", v.by = "v",
                                j.by = "j", scope.by = "subject",
                                method = "scoper", threshold = 0.2))

  meta <- unique(called[, c("sample", "day", "subject")])
  rownames(meta) <- meta$sample
  meta$depth <- 5e4
  tr <- .quiet(combineTrajectories(
    called, sample.meta = meta,
    clone.key = cloneKey("column", clone.call = "lineage",
                         scope.by = "subject"),
    time.by = "day", sample.by = "sample", depth.by = "depth",
    count.by = "count", group.by = "subject", min.timepoints = 2L
  ))
  expect_gt(nrow(tr), 5L)
  ## Row names are the content-addressed lineage names, so a clone in the
  ## fit can be traced back to the sequences that defined it.
  expect_true(all(grepl("_[0-9a-f]{16}$", rownames(tr))))

  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  expect_identical(fit@K, 2L)
  expect_equal(rowSums(fit@beta),
               stats::setNames(rep(1, nrow(fit@beta)), rownames(fit@beta)))
})
