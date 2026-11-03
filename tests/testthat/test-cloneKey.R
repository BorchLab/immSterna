test_that("cloneKey records a specification and nothing else", {
  k <- cloneKey("exact", clone.call = "CTstrict", scope.by = "subject")
  expect_s3_class(k, "cloneKeySpec")
  expect_identical(k$mode, "exact")
  expect_identical(k$clone.call, "CTstrict")
  expect_identical(k$scope.by, "subject")
  expect_identical(cloneKey("column", clone.call = "lin")$scope.by, NULL)
})

test_that("cloneKey refuses a malformed specification", {
  expect_error(cloneKey("exact"), "clone.call")
  expect_error(cloneKey("exact", clone.call = c("a", "b")), "single non-empty")
  expect_error(cloneKey("exact", clone.call = NA_character_), "single non-empty")
  expect_error(cloneKey("lineage", clone.call = "a"), "should be one of")
  expect_error(cloneKey("exact", clone.call = "a", scope.by = c("s", "s")), "duplicates")
  expect_error(cloneKey("exact", clone.call = "a", scope.by = "a"), "also appears")
  expect_error(cloneKey("exact", clone.call = "a", sep = ""), "sep")
})

test_that("combineTrajectories refuses anything but a cloneKey", {
  expect_error(
    combineTrajectories(.toyBulk(), clone.key = list(mode = "exact"), time.by = "day"),
    "cloneKey"
  )
})
