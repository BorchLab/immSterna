test_that("knots, design and penalty match mgcv exactly", {
  skip_if_not_installed("mgcv")
  x <- seq(0, 365, length.out = 41L)
  for (P in c(6L, 10L, 23L)) {
    for (deg in c(2L, 3L, 4L)) {
      spec <- .psplineSpec(range(x), spline.dim = P, degree = deg,
                           penalty.order = 2L)
      ref <- .mgcvPspline(x, P, deg, 2L)
      expect_equal(spec$knots, ref$knots,
                   info = sprintf("knots P=%d deg=%d", P, deg))
      expect_equal(.basisDesign(spec, x), ref$X, ignore_attr = TRUE,
                   info = sprintf("design P=%d deg=%d", P, deg))
      expect_equal(crossprod(.basisPenalty(spec)), ref$S,
                   ignore_attr = TRUE,
                   info = sprintf("penalty P=%d deg=%d", P, deg))
    }
  }
})

test_that("the design is a partition of unity over the whole range", {
  spec <- .psplineSpec(c(0, 365), spline.dim = 10L)
  g <- seq(spec$range[1L], spec$range[2L], length.out = 997L)
  B <- .basisDesign(spec, g)
  expect_equal(rowSums(B), rep(1, nrow(B)))
  expect_gte(min(B), 0)
  ## Four non-zeros per row at the default cubic degree is what bounds
  ## b_k without a sigmoid. At the two boundary knots exactly one of the
  ## four vanishes, which is a property of the knot span, not a gap.
  nz <- rowSums(B > 1e-12)
  expect_equal(unique(nz[-c(1L, length(nz))]), 4L)
  expect_true(all(nz %in% c(3L, 4L)))
})

test_that("the penalty is a plain difference operator", {
  spec <- .psplineSpec(c(0, 10), spline.dim = 9L, penalty.order = 3L)
  expect_equal(.basisPenalty(spec), diff(diag(9L), differences = 3L))
})

test_that("evaluation outside the range is refused, not extrapolated", {
  spec <- .psplineSpec(c(0, 100), spline.dim = 8L)
  expect_error(.basisDesign(spec, c(0, 50, 101)), "outside the basis range")
  expect_error(.basisDesign(spec, c(-1, 50)), "outside the basis range")
  ## The padded boundary itself is inside.
  expect_silent(.basisDesign(spec, spec$range))
})

test_that("a specification refuses impossible dimensions", {
  expect_error(.psplineSpec(c(0, 1), spline.dim = 3L, degree = 3L),
               "at least")
  expect_error(.psplineSpec(c(0, 1), spline.dim = 5L, penalty.order = 5L),
               "less than")
  expect_error(.psplineSpec(c(1, 1), spline.dim = 8L), "increasing")
  expect_error(.psplineSpec(c(0, NA), spline.dim = 8L), "finite")
})

test_that("evaluated components are non-negative and bounded by their coefficients", {
  spec <- .psplineSpec(c(0, 365), spline.dim = 10L)
  lg <- matrix(stats::rnorm(30), 3L, 10L)
  b <- .evalBasis(spec, lg, seq(0, 365, length.out = 200L))
  expect_gte(min(b), 0)
  ## A convex combination cannot exceed the largest coefficient.
  expect_true(all(apply(b, 2L, max) <= apply(exp(lg), 1L, max) + 1e-12))
  expect_error(.evalBasis(spec, lg[, 1:4], 0), "columns")
})
