## Per-clone conditioning of the inner Hessian.
##
## The Laplace term is 0.5 * log det H with H block diagonal, one K by K
## block per clone, so it equals 0.5 * sum_i log det H_i and exists only if
## every block is positive definite.
##
## The scoring is tested on synthetic blocks where the answer is known by
## construction. A test that can only reach the score through a fit cannot
## distinguish the prior-scaled score from a fixed cutoff on the raw
## eigenvalue, because the two agree at one fitted prior width and that is
## the one thing a fit cannot vary.

.condFixture <- function(n.unit, n.clone, K) {
  set.seed(12)
  tr <- .nullFlatSet(n.unit, n.clone, times = c(0, 30, 90, 180))
  ctl <- sternaControl()
  built <- .sternaADFun(tr, K, 0.1, 1L, ctl, random = TRUE)
  opt <- .quiet(.sternaOptimize(built, ctl))
  pl <- built$obj$env$parList(opt$par, built$obj$env$last.par.best)
  list(tr = tr, built = built, obj = built$obj, opt = opt, pl = pl,
       ctl = ctl, K = K)
}

## A block-diagonal matrix built from a list of dense blocks, plus the
## index matrix describing it. Nothing here touches package code, so tests
## using it are independent of the layout logic.
.synthH <- function(blocks) {
  K <- nrow(blocks[[1L]])
  n <- length(blocks)
  H <- matrix(0, n * K, n * K)
  idx <- matrix(0L, n, K)
  for (i in seq_len(n)) {
    j <- ((i - 1L) * K + 1L):(i * K)
    H[j, j] <- blocks[[i]]
    idx[i, ] <- j
  }
  list(H = H, idx = idx)
}

# ---- block location -------------------------------------------------------

test_that("every nonzero of the inner Hessian lies inside a clone's block", {
  ## K = 3 is the smallest K at which a row-major mistake in the eta layout
  ## would show.
  f <- .condFixture(4L, 25L, 3L)
  N <- nrow(f$tr)

  idx <- .cloneBlockIndex(f$obj, N, 3L)
  expect_identical(dim(idx), c(N, 3L))
  expect_identical(sort(as.vector(idx)), seq_len(N * 3L))

  clone.of <- integer(N * 3L)
  clone.of[as.vector(idx)] <- rep(seq_len(N), times = 3L)

  H <- f$obj$env$spHess(f$obj$env$last.par.best, random = TRUE)
  tri <- Matrix::summary(methods::as(H, "TsparseMatrix"))
  expect_identical(clone.of[tri$i], clone.of[tri$j])
  ## A purely diagonal Hessian satisfies the containment above, so the
  ## off-diagonals are counted rather than assumed: a stored triangle of a
  ## 3 by 3 block holds 3 of them per clone.
  expect_identical(sum(tri$i != tri$j), N * 3L)
})

test_that("the block partition matches one derived from the Hessian alone", {
  ## Independent of `.cloneBlockIndex()`. The blocks are the connected
  ## components of the Hessian's sparsity graph, so a layout that permuted
  ## clone labels while preserving block membership is caught here and
  ## nowhere else.
  f <- .condFixture(4L, 25L, 3L)
  N <- nrow(f$tr)
  H <- f$obj$env$spHess(f$obj$env$last.par.best, random = TRUE)
  tri <- Matrix::summary(methods::as(H, "TsparseMatrix"))

  ## Union-find over the stored entries, with no reference to any index
  ## map the package computes.
  root <- seq_len(nrow(H))
  find <- function(a) { while (root[a] != a) a <- root[a]; a }
  for (e in seq_len(nrow(tri))) {
    ra <- find(tri$i[e]); rb <- find(tri$j[e])
    if (ra != rb) root[ra] <- rb
  }
  comp <- vapply(seq_along(root), find, integer(1L))
  expect_identical(length(unique(comp)), N)

  idx <- .cloneBlockIndex(f$obj, N, 3L)
  ## Every predicted block must be exactly one component, and distinct
  ## blocks must be distinct components.
  per <- vapply(seq_len(N), function(i) length(unique(comp[idx[i, ]])),
                integer(1L))
  expect_identical(per, rep(1L, N))
  expect_identical(length(unique(comp[idx[, 1L]])), N)
})

test_that("a mismatched random-effect count is refused, naming what was found", {
  f <- .condFixture(4L, 25L, 2L)
  N <- nrow(f$tr)

  ## Both counts, so the message says what was wanted and what was there.
  expect_error(.cloneBlockIndex(f$obj, N + 1L, 2L), as.character((N + 1L) * 2L))
  expect_error(.cloneBlockIndex(f$obj, N + 1L, 2L), as.character(N * 2L))
  expect_error(.cloneBlockIndex(f$obj, N, 3L), "log.s")
})

test_that("a right total with the wrong split is still refused", {
  ## The total guard cannot catch this, so the per-parameter guard behind
  ## it is what fires. Three clones at K = 2 means six random effects, and
  ## here they are six with only two of them `log.s`.
  stub <- list(env = list(
    par = setNames(rep(0, 6L), rep(c("log.s", "eta"), times = c(2L, 4L))),
    random = 1:6
  ))
  expect_error(.cloneBlockIndex(stub, 3L, 2L), "log.s")
  expect_error(.cloneBlockIndex(stub, 3L, 2L), "Found 2")
})

test_that("a third random effect is refused rather than silently halving", {
  ## The premise is that log.s and eta are the ONLY random effects. A
  ## third would leave both per-parameter counts satisfiable while making
  ## every block a proper submatrix, and by Cauchy interlacing the
  ## smallest eigenvalue of a principal submatrix is never smaller than
  ## the block's, so conditioning would be overstated and singular blocks
  ## would go unreported. A real fit cannot produce this, so the smallest
  ## object the function actually reads is built here instead.
  stub <- list(env = list(
    par = c(rep(0, 6L), setNames(rep(0, 9L),
                                 rep(c("log.s", "eta", "extra"), each = 3L))),
    random = 7:15
  ))
  names(stub$env$par)[1:6] <- "log.gamma"
  expect_error(.cloneBlockIndex(stub, 3L, 2L), "random effect")
  expect_error(.cloneBlockIndex(stub, 3L, 2L), "extra")
})

# ---- the eigenvalue, on blocks whose answer is known ----------------------

test_that("block eigenvalues are right on synthetic blocks at every K", {
  for (K in 1:4) {
    set.seed(40L + K)
    blocks <- lapply(1:6, function(i) {
      A <- matrix(stats::rnorm(K * K), K, K)
      crossprod(A) + diag(K) * 0.1
    })
    s <- .synthH(blocks)
    want <- vapply(blocks, function(b)
      min(eigen(b, symmetric = TRUE, only.values = TRUE)$values), numeric(1L))
    expect_equal(.cloneBlockMinEig(s$H, s$idx, K), want, tolerance = 1e-12)
  }
})

test_that("the K = 2 closed form survives a nearly singular block", {
  ## The regime the diagnostic exists for, and where the naive
  ## (a + d)/2 - sqrt(...) form loses the answer to cancellation.
  ## Curvature of 1e7 against an eigenvalue near 0.3 is reachable:
  ## `theta.bound` runs to 1e6 and log.s curvature scales with the mean.
  mats <- list(matrix(c(1e7, 1e3, 1e3, 0.278), 2L, 2L),
               matrix(c(4e6, 2e3, 2e3, 1.268), 2L, 2L),
               matrix(c(1e12, 1e6, 1e6, 1), 2L, 2L))
  s <- .synthH(mats)
  want <- vapply(mats, function(m)
    min(eigen(m, symmetric = TRUE, only.values = TRUE)$values), numeric(1L))

  got <- .cloneBlockMinEig(s$H, s$idx, 2L)
  ## Relative, not merely absolute: the eigenvalue is the number a user
  ## reads, and cancellation costs relative digits precisely here. The
  ## third block is exactly singular, so it is checked absolutely.
  nz <- want != 0
  expect_true(any(nz) && any(!nz))
  expect_lt(max(abs((got[nz] - want[nz]) / want[nz])), 1e-14)
  expect_identical(got[!nz], want[!nz])

  ## And the form this replaced, to show the test is not vacuous: the
  ## naive (a + d)/2 - sqrt(...) loses relative digits on the same blocks.
  naive <- vapply(mats, function(m) {
    a <- m[1L, 1L]; d <- m[2L, 2L]; b <- m[1L, 2L]
    (a + d) / 2 - sqrt(((a - d) / 2)^2 + b^2)
  }, numeric(1L))
  expect_gt(max(abs((naive[nz] - want[nz]) / want[nz])), 1e-10)
})

test_that("a non-finite block is reported rather than dropped or fatal", {
  ## `which(NaN < tol)` is empty, so an unguarded NaN eigenvalue reports a
  ## clean cohort. At K >= 3 an unguarded NaN reaches `eigen()`, which
  ## aborts naming no clone. Both are worse than saying which clone.
  for (K in c(1L, 2L, 3L)) {
    blk <- diag(K) + 0.1
    bad <- blk
    bad[1L, 1L] <- NaN
    s <- .synthH(list(blk, bad, blk))
    got <- .cloneBlockMinEig(s$H, s$idx, K)
    expect_length(got, 3L)
    expect_false(is.finite(got[2L]))
    expect_true(all(is.finite(got[c(1L, 3L)])))
  }
})

# ---- the score ------------------------------------------------------------

test_that("the score is one when the prior is doing all the work", {
  ## The definition, stated as a test. With H_i equal to the prior
  ## diagonal the preconditioned block is the identity, so the score is
  ## exactly 1 whatever the prior width is. This is what makes the score
  ## scale-free, and it is the assertion a fixed cutoff on the raw
  ## eigenvalue cannot satisfy.
  for (p in c(1e-4, 1, 1e4)) {
    prior <- c(p, p * 7)
    s <- .synthH(list(diag(prior), diag(prior)))
    expect_equal(.cloneBlockMinEig(s$H, s$idx, 2L, prior = prior),
                 c(1, 1), tolerance = 1e-12)
  }
})

test_that("the verdict does not move when only the prior width moves", {
  ## The discriminating test, and the one that kills two plausible wrong
  ## implementations: scoring against a fixed eigenvalue cutoff, and
  ## scoring everything against the eta precision while row 1 of the block
  ## is log.s. One clone's data cancels the prior in direction 2, the
  ## other's merely adds to it. Sweeping either prior entry over six orders
  ## of magnitude must leave the verdict identical.
  got <- list()
  for (p in c(1e-3, 1, 1e3)) {
    for (moves in 1:2) {
      prior <- c(1, 1)
      prior[moves] <- p
      b1 <- diag(prior)
      b1[2L, 2L] <- prior[2L] * 1e-5
      b2 <- diag(prior * 2)
      s <- .synthH(list(b1, b2))
      sc <- .cloneBlockMinEig(s$H, s$idx, 2L, prior = prior)
      got[[length(got) + 1L]] <- unname(which(sc < 1e-3))
    }
  }
  expect_identical(unique(got), list(1L))
})

test_that("the prior vector covers log.s and eta separately", {
  ## The block is log.s followed by K - 1 eta entries, and the two carry
  ## different prior precisions. Scoring all of it against the eta
  ## precision mis-scales row and column 1.
  f <- .condFixture(4L, 25L, 2L)
  cond <- .cloneConditioning(f$obj, f$obj$env$last.par.best, f$pl, 2L,
                             rownames(f$tr))
  expect_equal(unname(cond$prior.precision),
               c(1 / exp(as.numeric(f$pl$log.s.sd))^2,
                 1 / exp(as.numeric(f$pl$log.eta.sd))^2),
               tolerance = 1e-12)
})

test_that("K = 1 scores against the amplitude prior, not a mapped-off one", {
  ## At K = 1 `eta` is mapped off, but parList() returns its init value of
  ## 0 rather than NA, so reading log.eta.sd there yields a precision of
  ## exactly 1 and every clone is silently scored against a constant.
  f <- .condFixture(4L, 25L, 1L)
  cond <- .cloneConditioning(f$obj, f$obj$env$last.par.best, f$pl, 1L,
                             rownames(f$tr))

  expect_length(cond$prior.precision, 1L)
  expect_equal(unname(cond$prior.precision),
               1 / exp(as.numeric(f$pl$log.s.sd))^2, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(as.numeric(cond$prior.precision), 1)))
  expect_true(all(cond$min.eig > 0))
  expect_identical(cond$n.bad, 0L)
})

test_that("conditioning carries its method_version", {
  f <- .condFixture(4L, 25L, 1L)
  cond <- .cloneConditioning(f$obj, f$obj$env$last.par.best, f$pl, 1L,
                             rownames(f$tr))
  expect_identical(cond$method_version, .methodVersion("conditioning"))
})

test_that("the one pathological clone is found and named", {
  f <- .condFixture(6L, 60L, 2L)
  cond <- .cloneConditioning(f$obj, f$obj$env$last.par.best, f$pl, 2L,
                             rownames(f$tr))

  expect_identical(cond$n.bad, 1L)
  expect_identical(names(cond$min.eig), rownames(f$tr))
  expect_identical(names(cond$bad), rownames(f$tr)[which.min(cond$min.eig)])
  expect_lt(cond$score[[names(cond$bad)]], 1e-3)
  expect_gt(stats::median(cond$score), 0.5)
})

# ---- what the user is told ------------------------------------------------

.condWarning <- function(expr) {
  msgs <- character(0)
  withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      msgs <<- c(msgs, gsub("\\s+", " ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )
  msgs
}

test_that("no warning reaches a user with uninterpolated source in it", {
  ## cli does not re-interpolate inside a `{?a/b}` alternative, so a brace
  ## surviving into a rendered message means R source was printed.
  ## Deliberately a blanket assertion over the whole message rather than a
  ## check of one construct.
  set.seed(12)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  for (K in c(2L, 3L)) {
    txt <- paste(.condWarning(
      runSterna(tr, n.basis = K, lambda = 0.1, seed = 1L)), collapse = " ")
    expect_false(grepl("{", txt, fixed = TRUE))
    expect_false(grepl("}", txt, fixed = TRUE))
  }
})

test_that("the clone-level cause is reported whenever it is known", {
  ## The branch bug this replaces required a non-finite probe as well as a
  ## bad block, so a finite probe with a bad block fell through to the
  ## mode-flip prose or to "try another seed". Measured over twelve
  ## configurations, ten had a bad block and only five said so.
  cfgs <- list(list(6L, 25L, 2L, 7L), list(6L, 25L, 3L, 1L),
               list(6L, 60L, 3L, 1L), list(4L, 25L, 3L, 1L))
  for (cfg in cfgs) {
    set.seed(12)
    tr <- .nullFlatSet(cfg[[1L]], cfg[[2L]], times = c(0, 30, 90, 180))
    ctl <- sternaControl()
    built <- .sternaADFun(tr, cfg[[3L]], 0.1, cfg[[4L]], ctl, random = TRUE)
    opt <- .quiet(.sternaOptimize(built, ctl))
    pl <- built$obj$env$parList(opt$par, built$obj$env$last.par.best)
    cond <- .cloneConditioning(built$obj, built$obj$env$last.par.best, pl,
                               cfg[[3L]], rownames(tr))
    if (cond$n.bad == 0L || opt$gradient.norm < ctl$grad.tol) next

    txt <- paste(.condWarning(
      runSterna(tr, n.basis = cfg[[3L]], lambda = 0.1, seed = cfg[[4L]])),
      collapse = " ")
    expect_match(txt, "Laplace approximation is undefined", fixed = TRUE)
    expect_match(txt, names(cond$bad)[1L], fixed = TRUE)
    expect_false(grepl("two modes", txt, fixed = TRUE))
  }
})

test_that("a fit carries its per-clone conditioning", {
  set.seed(12)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  cond <- fit@convergence$conditioning

  expect_type(cond, "list")
  expect_length(cond$min.eig, nrow(tr))
  expect_identical(cond$n.bad, 1L)
  expect_identical(cond$method_version, .methodVersion("conditioning"))
})

test_that("standard errors are refused, quoting the clone it names", {
  ## The abort used to name `bad[1]` while quoting `min(min.eig)`, which
  ## belong to different clones whenever there is more than one bad block.
  set.seed(12)
  tr <- .nullFlatSet(6L, 60L, times = c(0, 30, 90, 180))
  err <- tryCatch(
    .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L,
                    control = sternaControl(sdreport = TRUE))),
    error = function(e) gsub("\\s+", " ", conditionMessage(e)))

  expect_match(err, "standard error", ignore.case = TRUE)
  expect_false(grepl("{", err, fixed = TRUE))

  fit <- .hush(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  cond <- fit@convergence$conditioning
  nm <- names(cond$bad)[1L]
  expect_match(err, nm, fixed = TRUE)
  expect_match(err, format(signif(cond$min.eig[[nm]], 3)), fixed = TRUE)
})

test_that("a well-conditioned cohort raises no conditioning warning", {
  ## Well conditioned and informative are different properties, and this
  ## cohort is the case that separates them. Every clone's inner block is
  ## positive definite, so nothing here is undefined and no conditioning
  ## warning is due. The weights still carry nothing, because the data is
  ## structureless and each clone's conditional posterior for them is its
  ## prior, so the collapse diagnostic does fire. Asserting silence would
  ## be asserting that the second diagnostic does not exist.
  set.seed(12)
  tr <- .nullFlatSet(8L, 120L, times = c(0, 30, 90, 180))
  msgs <- .condWarning(runSterna(tr, n.basis = 2L, lambda = 0.1, seed = 1L))
  expect_length(msgs, 1L)
  expect_match(msgs, "same component weights")
  expect_false(any(grepl("Laplace approximation|gradient|objective", msgs)))
})
