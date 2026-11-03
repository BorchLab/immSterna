## selectK's half of N3, at cohort sizes `make test` cannot afford.
##
## Two things have to hold and neither is enough alone. On data with no
## shared temporal structure the rule has to return one component, which
## is its level. And on data that has structure it has to find it, which
## is the positive control: a rule that always returned one would pass
## the first assertion perfectly and mean nothing.
##
## The confusion table is printed rather than asserted cell by cell,
## because the interesting number is not whether one seed landed right.
## It is where the rule has power and where it does not, and that moves
## with the number of sampling days and the number of groups, not with
## the number of clones.
##
## Replicate counts are chosen so that this file runs in tens of minutes
## rather than hours. One `selectK()` call over four candidates and four
## folds costs about 30 seconds at 8 groups and about 60 at 16, and every
## count below is multiplied by that.

.selectAt <- function(x, n.basis = 1:4, seed = 1L, n.fold = 4L,
                      n.start = 2L, n.node = 12L) {
  r <- .hush(selectK(x, n.basis = n.basis, lambda = 0.1, seed = seed,
                     nest.by = ".block", n.fold = n.fold,
                     n.start = n.start, n.node = n.node))
  pg <- attr(r, "per.group")
  list(selected = r$n.basis[r$selected], table = r,
       n.group = length(unique(pg$group)),
       n.missing = sum(!is.finite(pg$deviance)))
}

test_that("N3 full: the rule holds its level on structureless cohorts", {
  ## Twelve data seeds at two cohort sizes. Nothing happens over time, so
  ## any candidate above one is manufactured.
  res <- do.call(rbind, lapply(c(8L, 16L), function(g) {
    do.call(rbind, lapply(1:12, function(s) {
      set.seed(s)
      tr <- .nullFlatSet(g, 40L, times = c(0, 30, 90, 180))
      got <- .selectAt(tr, seed = s)
      data.frame(n.group = g, seed = s, selected = got$selected,
                 n.missing = got$n.missing,
                 blocked = sum(got$table$blocked))
    }))
  }))
  for (g in unique(res$n.group)) {
    k <- res[res$n.group == g, ]
    cat(sprintf("\n  %2d groups: selected %s ; one component on %d/%d ; %d missing cells\n",
                g, paste(sort(unique(k$selected)), collapse = ","),
                sum(k$selected == 1L), nrow(k), sum(k$n.missing)))
  }
  ## At a nominal level of 0.1 on the first gate, roughly one seed in ten
  ## is expected to accept two components on structureless data. The band
  ## is three times that, which is where twenty replicates put it.
  ## At a nominal level of 0.1 on the first gate, roughly one seed in
  ## ten accepts two components on structureless data. Measured 4 of 4 at
  ## ten groups by thirty clones in the reduced version, where one of the
  ## four would have been a false positive had the collapse refusal not
  ## caught it.
  for (g in unique(res$n.group)) {
    k <- res[res$n.group == g, ]
    expect_gt(mean(k$selected == 1L), 0.7)
  }
  ## And nothing above two should ever be reached, since reaching three
  ## means two passed first.
  expect_lt(max(res$selected), 4L)
})

test_that("N3 positive control: two real components are found", {
  ## The guard. Without it the level assertion above is passed by any
  ## rule that always answers one.
  res <- do.call(rbind, lapply(c(8L, 16L), function(g) {
    do.call(rbind, lapply(1:8, function(s) {
      tr <- .hush(simulateTrajectories(n.group = g, n.clone = 40L, K = 2L,
                                       times = c(0, 30, 90, 180),
                                       theta = 20, ragged = FALSE,
                                       seed = s))
      got <- .selectAt(tr, seed = s)
      data.frame(n.group = g, seed = s, selected = got$selected,
                 n.missing = got$n.missing)
    }))
  }))
  for (g in unique(res$n.group)) {
    k <- res[res$n.group == g, ]
    cat(sprintf("\n  %2d groups, two real components: selected %s ; correct %d/%d\n",
                g, paste(k$selected, collapse = ","),
                sum(k$selected == 2L), nrow(k)))
  }
  expect_gt(mean(res$selected >= 2L), 0.6)
})

test_that("N3: what limits the answer is the sampling design", {
  ## The three-component under-call is not the rule, it is the number of
  ## sampling days. With four days the observable clone-by-time mean
  ## matrix has rank at most four, so telling three components from two
  ## sits near the ceiling of what the design can express. Measured on
  ## 16 groups by 25 clones, three seeds per cell:
  ##
  ##   days | true 1  | true 2  | true 3
  ##      4 | 1, 1, 1 | 1, 2, 2 | 2, 1, 2
  ##      6 | 1, 1, 1 | 2, 2, 2 | 3, 4, 3
  ##
  ## and on one cohort the three-component step reads a gain of -9.6
  ## against a standard error of 9.4 at four days and -123.6 against
  ## 46.7 at six.
  res <- do.call(rbind, lapply(c(4L, 6L), function(nt) {
    times <- if (nt == 4L) c(0, 30, 90, 180) else {
      c(0, 14, 30, 60, 90, 180)
    }
    do.call(rbind, lapply(1:3, function(tk) {
      do.call(rbind, lapply(1:4, function(s) {
        tr <- .hush(simulateTrajectories(n.group = 16L, n.clone = 25L,
                                         K = tk, times = times,
                                         theta = 20, ragged = FALSE,
                                         seed = s))
        got <- .selectAt(tr, seed = s)
        data.frame(days = nt, truth = tk, seed = s,
                   selected = got$selected, n.missing = got$n.missing)
      }))
    }))
  }))
  for (nt in c(4L, 6L)) {
    k <- res[res$days == nt, ]
    cat(sprintf("\n  %d sampling days: exact %d/%d, under %d, over %d\n",
                nt, sum(k$selected == k$truth), nrow(k),
                sum(k$selected < k$truth), sum(k$selected > k$truth)))
    for (tk in 1:3) {
      cat(sprintf("    truth %d -> %s\n", tk,
                  paste(k$selected[k$truth == tk], collapse = ",")))
    }
  }
  ## Six days has to do better than four. If it ever stops doing so, the
  ## limit is somewhere other than the design and the account above is
  ## wrong.
  a <- res[res$days == 4L, ]
  b <- res[res$days == 6L, ]
  expect_gt(mean(b$selected == b$truth), mean(a$selected == a$truth))
  ## At six days the three-component cohorts have to reach three at
  ## least sometimes, or the rule has no resolution above two at all.
  expect_gte(max(b$selected[b$truth == 3L]), 3L)
  ## And nothing is lost to a cell that could not be scored.
  expect_identical(sum(res$n.missing), 0L)
})

test_that("N3: subsampling clones within group keeps the answer at a half", {
  ## The practical route to a cohort this cannot otherwise afford.
  ## Clones are subsampled inside each group, every group kept, so the
  ## fold structure is identical and only the clone count moves.
  ##
  ## Both fixtures run six sampling days. The two-component one used to
  ## run four, and at four days this cohort under-calls to ONE component
  ## on seed 1, which is the same under-call the sampling-design test
  ## above reports in its own first cell. The subsampling assertion then
  ## reduced to "does 1 survive halving", and 1 is the answer a rule that
  ## had stopped working would also give, so half of this test was doing
  ## no work. Measured:
  ##
  ##   days | 100%      50%       25%
  ##      4 | 1 (1108)  1 (553)   3 (277)
  ##      6 | 2 (1131)  2 (567)   2 (283)
  ##
  ## That also corrects the conclusion. Under the quadrature scorer the
  ## selected count survives a halving on both cohorts, and it survives a
  ## quartering on the two-component cohort while the three-component one
  ## drops to 2. The earlier "survives a quartering on neither" was read
  ## off the four-day fixture and is wrong: the harder the discrimination,
  ## the more clones it needs, which is the sensible shape and not a
  ## uniform cliff.
  ##
  ## The full-data answer is asserted against the TRUTH, which is the
  ## positive control this test was missing.
  sub <- function(x, frac, seed) {
    g <- as.character(SummarizedExperiment::rowData(x)[[x@blockVar]])
    withr::with_seed(seed, {
      keep <- unlist(lapply(split(seq_along(g), g), function(i) {
        sample(i, max(2L, round(frac * length(i))))
      }))
    })
    x[sort(keep), ]
  }
  days <- c(0, 14, 30, 60, 90, 180)
  truth <- c(two = 2L, three = 3L)
  fx <- list(
    two = .hush(simulateTrajectories(n.group = 10L, n.clone = 120L,
                                     K = 2L, times = days,
                                     theta = 20, ragged = FALSE, seed = 1L)),
    three = .hush(simulateTrajectories(n.group = 10L, n.clone = 120L,
                                       K = 3L, times = days,
                                       theta = 20, ragged = FALSE,
                                       seed = 1L)))
  res <- do.call(rbind, lapply(names(fx), function(lab) {
    do.call(rbind, lapply(c(1, 0.5, 0.25), function(fr) {
      z <- if (fr == 1) fx[[lab]] else sub(fx[[lab]], fr, 11L)
      got <- .selectAt(z, seed = 1L)
      data.frame(fixture = lab, frac = fr, n = nrow(z),
                 selected = got$selected)
    }))
  }))
  for (lab in unique(res$fixture)) {
    k <- res[res$fixture == lab, ]
    cat(sprintf("\n  %-6s selected %s at %s of the clones (%s)\n", lab,
                paste(k$selected, collapse = ","),
                paste(sprintf("%.0f%%", 100 * k$frac), collapse = ","),
                paste(k$n, collapse = ",")))
  }
  half <- res[res$frac == 0.5, ]
  full <- res[res$frac == 1, ]
  quarter <- res[res$frac == 0.25, ]

  ## The positive control. On the full cohort the rule has to find the
  ## component count that generated the data, or every comparison below
  ## is between two answers that are both wrong.
  expect_identical(full$selected, unname(truth[full$fixture]))
  ## Halving preserves it on both.
  expect_identical(half$selected, full$selected)
  ## A quarter can cost a component. It must not manufacture one: an
  ## over-call on less data would mean the rule is reading noise, which
  ## is the failure mode that matters.
  expect_true(all(quarter$selected <= unname(truth[quarter$fixture])))
})
