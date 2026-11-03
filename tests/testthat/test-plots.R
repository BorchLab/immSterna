.plotFit <- function() {
  tr <- .hush(simulateTrajectories(n.group = 4L, n.clone = 15L, K = 3L,
                                   times = c(0, 30, 90, 180), seed = 1L))
  .hush(runSterna(tr, n.basis = 3L, lambda = 0.1, seed = 1L))
}

## A fit whose fitted frequencies are known exactly, built by hand so the
## drawn heights can be compared against numbers rather than against the
## same code that produced them. Clone c1 runs 0.30, 0.05, 0.30, which is
## the fixture the figure choice was decided on.
.flowFixture <- function() {
  times <- c(0, 1, 2)
  b <- matrix(c(0.30, 0.05, 0.30,
                0.10, 0.10, 0.10), nrow = 2L, byrow = TRUE,
              dimnames = list(c("b1", "b2"), NULL))
  beta <- matrix(c(1, 0, 0, 1), 2L, 2L, byrow = TRUE,
                 dimnames = list(c("c1", "c2"), c("b1", "b2")))
  methods::new("SternaFit",
    engine = "sterna", methodVersion = .methodVersion("fit.sterna"),
    config = list(),
    basisSpec = list(type = "tabulated", times = times, source = "pspline"),
    basisPar = b, beta = beta, scale = c(c1 = 1, c2 = 1), dispersion = 1,
    K = 2L, timeMap = list(), convergence = list(), seed = 1L,
    sdreport = NULL, data = NULL, provenance = list())
}

test_that("every plot returns its data on request, stamped", {
  fit <- .plotFit()
  for (f in c("plotBasis", "plotTrajectory", "plotWeightHeatmap",
              "plotCloneFlow")) {
    d <- .hush(do.call(f, list(fit, export.table = TRUE)))
    expect_s3_class(d, "data.frame")
    expect_gt(nrow(d), 0L)
    expect_identical(unique(d$method_version), .methodVersion("fit.sterna"),
                     info = f)
    p <- .hush(do.call(f, list(fit)))
    expect_s3_class(p, "ggplot")
  }
})

test_that("every plot refuses what is not a fit", {
  fit <- .plotFit()
  for (f in c("plotBasis", "plotTrajectory", "plotWeightHeatmap",
              "plotCloneFlow")) {
    expect_error(do.call(f, list("not a fit")), "SternaFit", info = f)
    expect_error(do.call(f, list(fit, export.table = NA)), "TRUE.*FALSE",
                 info = f)
  }
})

test_that("plotBasis draws exactly what basisCurves reports", {
  fit <- .plotFit()
  d <- plotBasis(fit, times = c(0, 90, 180), export.table = TRUE)
  expect_equal(d, basisCurves(fit, times = c(0, 90, 180), export.table = TRUE))
  p <- plotBasis(fit, n = 50L)
  built <- ggplot2::ggplot_build(p)$data[[1L]]
  expect_identical(nrow(built), 50L * fit@K)
})

test_that("plotTrajectory draws the data the likelihood saw", {
  fit <- .plotFit()
  d <- .hush(plotTrajectory(fit, top = 4L, export.table = TRUE))
  expect_setequal(d$kind, c("fitted", "observed"))
  expect_length(unique(d$clone), 4L)

  ## Observed frequency is count over that sample's depth, which is the
  ## quantity modeled, not a raw count.
  fl <- .flattenTrajectories(fit@data)
  want <- data.frame(clone = rownames(fit@data)[fl$clone], time = fl$time,
                     value = fl$count / fl$depth, stringsAsFactors = FALSE)
  got <- d[d$kind == "observed", c("clone", "time", "value")]
  want <- want[want$clone %in% got$clone, , drop = FALSE]
  expect_equal(nrow(got), nrow(want))
  expect_equal(sort(got$value), sort(want$value))

  ## And the fitted line is the model's own mean trajectory.
  g <- .fitGrid(fit, 200L)
  mu <- (fit@scale * fit@beta) %*% t(basisCurves(fit, times = g))
  one <- d[d$kind == "fitted" & d$clone == levels(d$clone)[1L], ]
  expect_equal(one$value, unname(mu[levels(d$clone)[1L], ]))

  expect_silent(.quiet(plotTrajectory(fit, top = 2L, show.observed = FALSE)))
  expect_error(plotTrajectory(fit, clones = "nope"), "not in the fit")
})

test_that("a panel that shows some clones says how many it left out", {
  ## No silent caps. A figure of 12 clones out of 60 reads as though it
  ## showed everything unless it says otherwise.
  fit <- .plotFit()
  expect_message(plotTrajectory(fit, top = 3L), "are not shown")
  expect_message(plotCloneFlow(fit, top = 3L), "are not shown")
  ## Asking for all of them says nothing.
  expect_silent(.quiet(plotTrajectory(fit, top = nrow(fit@beta),
                                      show.observed = FALSE)))
})

test_that("the heatmap orders rows by clustering and facets by a group", {
  fit <- .plotFit()
  d <- .hush(plotWeightHeatmap(fit, export.table = TRUE))
  expect_identical(nlevels(d$clone), nrow(fit@beta))
  ## Weights come through untouched.
  expect_equal(sort(d$weight), sort(as.vector(fit@beta)))

  ## Clustered order is not the stored order, and is reproducible.
  a <- .hush(plotWeightHeatmap(fit, export.table = TRUE))
  b <- .hush(plotWeightHeatmap(fit, export.table = TRUE))
  expect_identical(levels(a$clone), levels(b$clone))
  plain <- .hush(plotWeightHeatmap(fit, cluster.rows = FALSE,
                                   export.table = TRUE))
  expect_identical(levels(plain$clone), rownames(fit@beta))
  expect_false(identical(levels(a$clone), levels(plain$clone)))

  g <- .hush(plotWeightHeatmap(fit, group.by = ".block", export.table = TRUE))
  expect_true("group" %in% colnames(g))
  expect_setequal(unique(g$group),
                  unique(as.character(
                    SummarizedExperiment::rowData(fit@data)$.block)))
  expect_error(plotWeightHeatmap(fit, group.by = "nope"), "not in")
})

test_that("the flow figure carries each clone's frequency into its height", {
  ## The guard the figure choice rests on. Measured: on this fixture
  ## ggsankey::geom_alluvial gives every flow a constant height, so the
  ## contraction disappears, and geom_sankey_bump reorders the strata and
  ## drops the fill aesthetic. ggalluvial::geom_alluvium carries it
  ## through. If the geometry is ever swapped, these heights go flat.
  skip_if_not_installed("ggalluvial")
  fit <- .flowFixture()
  d <- plotCloneFlow(fit, export.table = TRUE)
  expect_equal(d$value[d$clone == "c1"], c(0.30, 0.05, 0.30))
  expect_equal(d$value[d$clone == "c2"], c(0.10, 0.10, 0.10))

  built <- ggplot2::ggplot_build(plotCloneFlow(fit))$data[[1L]]
  height <- tapply(built$ymax - built$ymin,
                   list(built$group, built$x), function(z) max(z))
  ## One row per flow, one column per timepoint, holding the frequency.
  expect_identical(dim(height), c(2L, 3L))
  expect_setequal(round(as.vector(height), 10),
                  c(0.30, 0.05, 0.30, 0.10, 0.10, 0.10))
  ## The contracting clone's ribbon really does narrow and widen again.
  varies <- apply(height, 1L, function(z) diff(range(z)))
  expect_equal(max(varies), 0.25)
})

test_that("a flow needs somewhere to flow to", {
  fit <- .flowFixture()
  expect_error(plotCloneFlow(fit, times = 0), "at least two timepoints")
})

test_that("a fit carrying no data says so rather than drawing nothing", {
  fit <- .flowFixture()
  expect_error(plotTrajectory(fit), "carries no data")
  expect_silent(.quiet(plotTrajectory(fit, show.observed = FALSE)))
})
