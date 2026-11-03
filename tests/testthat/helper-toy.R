## Minimal well-formed objects for validity tests. Deliberately hand-built
## rather than produced by combineTrajectories(), so that a bug in the
## constructor cannot make these tests pass vacuously.
.toyTrajectorySet <- function(nClone = 5L, nSamp = 4L) {
  set.seed(1)
  cnt <- matrix(rpois(nClone * nSamp, 3), nClone, nSamp,
                dimnames = list(paste0("clone", seq_len(nClone)),
                                paste0("samp", seq_len(nSamp))))
  cd <- S4Vectors::DataFrame(
    time    = c(0, 90, 180, 365),
    depth   = c(1e4, 2e4, 5e3, 3e4),
    subject = rep("S1", nSamp)
  )
  rownames(cd) <- colnames(cnt)
  rd <- S4Vectors::DataFrame(subject = rep("S1", nClone))
  rownames(rd) <- rownames(cnt)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(count = cnt), colData = cd, rowData = rd
  )
  methods::new("TrajectorySet", se,
    timeVar = "time", depthVar = "depth", floorVar = NA_character_,
    groupVars = "subject", blockVar = "subject",
    cloneKeySpec = list(mode = "exact"),
    methodVersion = "trajectorySet/1")
}

.toySternaFit <- function(nClone = 5L, K = 3L) {
  set.seed(1)
  b <- matrix(stats::runif(nClone * K), nClone, K)
  b <- b / rowSums(b)
  methods::new("SternaFit",
    engine = "sterna", methodVersion = "sterna.fit/1", config = list(),
    basisSpec = list(), basisPar = matrix(0, 2, K), beta = b,
    scale = rep(1e-4, nClone), dispersion = 5, K = K,
    timeMap = list(), convergence = list(), seed = 1L,
    sdreport = NULL, data = NULL, provenance = list())
}

## reason: every constructor path emits a cli progress line by design, and a
## test that asserts on the object should not also assert on the prose.
.quiet <- function(expr) suppressMessages(expr)

## A two-subject, two-timepoint bulk cohort with every observation state
## present: positive, measured zero, and out of block.
.toyBulk <- function() {
  data.frame(
    sample  = rep(c("a0", "a30", "b0", "b30"), each = 3),
    subject = rep(c("A", "A", "B", "B"), each = 3),
    day     = rep(c(0, 30, 0, 30), each = 3),
    aa      = rep(c("CASSL", "CASSF", "CASSY"), times = 4),
    count   = c(5, 0, 2, 9, 1, 0, 4, 4, 0, 0, 7, 3),
    stringsAsFactors = FALSE
  )
}

.toyBulkKey <- function(mode = "exact", scope.by = "subject", sep = "|") {
  cloneKey(mode, clone.call = "aa", scope.by = scope.by, sep = sep)
}

.toyCombine <- function(d = .toyBulk(), ..., min.timepoints = 1L) {
  args <- list(
    input.data = d, clone.key = .toyBulkKey(), time.by = "day",
    sample.by = "sample", depth.by = "total", group.by = "subject",
    count.by = "count", min.timepoints = min.timepoints
  )
  over <- list(...)
  args[names(over)] <- over
  .quiet(do.call(combineTrajectories, args))
}

## Per-cell metadata in the shape scRepertoire leaves behind, with one
## sample at two timepoints and a cell carrying no receptor.
.toyCellMeta <- function() {
  data.frame(
    row.names = paste0("cell", seq_len(10L)),
    smp     = c(rep("a0", 5L), rep("a30", 5L)),
    subject = "A",
    day     = c(rep(0, 5L), rep(30, 5L)),
    CTaa    = c("CASSL", "CASSL", "CASSF", NA, "CASSY",
                "CASSL", "CASSF", "CASSF", "CASSF", NA),
    stringsAsFactors = FALSE
  )
}

## Every permutation of seq_len(n), for use as an exhaustive oracle against
## the assignment solver. Deliberately a naive recursion rather than a
## package, so the oracle shares no code with what it checks.
.allPerms <- function(n) {
  if (n == 1L) return(matrix(1L, 1L, 1L))
  sub <- .allPerms(n - 1L)
  do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, matrix(c(seq_len(n)[-i])[sub], nrow(sub), n - 1L))
  }))
}

## Fits emit cli warnings about the Laplace gradient on deliberately small
## fixtures. Silencing them here keeps the signal in the assertions.
.hush <- function(expr) suppressWarnings(suppressMessages(expr))

## A small simulated set, used wherever a test needs a real fit rather
## than a hand-built object.
.toySim <- function(n.group = 4L, n.clone = 15L, K = 2L, seed = 1L, ...) {
  .hush(simulateTrajectories(n.group = n.group, n.clone = n.clone, K = K,
                             times = c(0, 30, 90, 180), seed = seed, ...))
}

## An independent P-spline reference. Built from mgcv rather than from
## .psplineSpec(), so the oracle and the thing it checks share no code.
## mgcv is a Suggests on purpose: it is the reference this package is
## checked against, never a thing a fit depends on.
.mgcvPspline <- function(x, P, degree = 3L, penalty.order = 2L) {
  sm <- mgcv::smoothCon(
    mgcv::s(x, bs = "ps", k = P, m = c(degree - 1L, penalty.order)),
    data = data.frame(x = x), absorb.cons = FALSE, scale.penalty = FALSE
  )[[1L]]
  list(knots = sm$knots, X = sm$X, S = sm$S[[1L]])
}
