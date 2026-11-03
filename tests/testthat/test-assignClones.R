.assignFixture <- function() {
  tr <- .hush(simulateTrajectories(n.group = 6L, n.clone = 40L, K = 3L,
                                   times = c(0, 30, 90, 180, 365), seed = 1L))
  .hush(runSterna(tr, n.basis = 4L, lambda = 0.1, seed = 1L))
}

test_that("the default rule is the one that partitions the clones", {
  ## A guard. Making a per-component cutoff the default would hand every
  ## caller overlapping groups without their asking, which is how clone
  ## counts come to look like subject counts.
  expect_identical(
    eval(formals(assignClones)$method)[[1L]], "dominant"
  )
})

test_that("dominant assignment is a partition", {
  fit <- .assignFixture()
  a <- assignClones(fit, method = "dominant")
  expect_s3_class(a, "data.frame")
  expect_identical(nrow(a), nrow(fit@beta))
  expect_setequal(a$clone, rownames(fit@beta))
  expect_identical(anyDuplicated(a$clone), 0L)
  expect_identical(attr(a, "multiplicity"), 1)
  expect_identical(unique(a$method_version), .methodVersion("assign.dominant"))
  ## The weight reported is the clone's largest.
  expect_equal(a$weight, unname(apply(fit@beta, 1L, max)))
  ## And the component named is where that maximum sits.
  k <- apply(fit@beta, 1L, which.max)
  expect_identical(a$component, colnames(fit@beta)[k])
})

test_that("the knee rule keeps clones strictly above its own cutoff", {
  fit <- .assignFixture()
  a <- .hush(assignClones(fit, method = "knee"))
  cut <- attr(a, "cutoff")
  expect_length(cut, fit@K)
  expect_identical(names(cut), colnames(fit@beta))
  expect_identical(unique(a$method_version), .methodVersion("assign.knee"))

  ## Every reported assignment is strictly above its component's cutoff,
  ## and every clone above a cutoff is reported. Both directions, so a
  ## comparison written the wrong way round cannot pass.
  for (j in seq_len(fit@K)) {
    nm <- colnames(fit@beta)[j]
    want <- rownames(fit@beta)[fit@beta[, j] > cut[[j]]]
    expect_setequal(a$clone[a$component == nm], want)
  }
  expect_true(all(a$weight > cut[a$component]))
})

test_that("the knee groups are not a partition, and that is reported", {
  ## The explanation for the published supplementary counts summing to
  ## more than the cohort. Both directions matter: a clone in two groups
  ## contributes to two comparisons, and a clone in none drops out of
  ## every one.
  fit <- .assignFixture()
  expect_warning(assignClones(fit, method = "knee"), "not a partition")

  a <- .hush(assignClones(fit, method = "knee"))
  expect_identical(attr(a, "n.clone"), nrow(fit@beta))
  expect_equal(attr(a, "multiplicity"), nrow(a) / nrow(fit@beta))
  ## Measured on this fixture: fewer assignments than clones, because most
  ## clones clear no cutoff at all.
  expect_lt(length(unique(a$clone)), nrow(fit@beta))
  expect_gt(sum(table(a$clone) > 1L), 0L)
})

test_that("the quantile rule needs its quantile stated", {
  fit <- .assignFixture()
  expect_error(assignClones(fit, method = "quantile"), "strictly between")
  expect_error(assignClones(fit, method = "quantile", q = 0), "strictly between")
  expect_error(assignClones(fit, method = "quantile", q = 1), "strictly between")

  a <- .hush(assignClones(fit, method = "quantile", q = 0.9))
  expect_identical(unique(a$method_version), .methodVersion("assign.quantile"))
  ## A q-quantile cutoff keeps the top 1 - q of each component, so every
  ## component gets the same count.
  expect_identical(length(unique(table(a$component))), 1L)
  expect_equal(unname(attr(a, "cutoff")),
               unname(apply(fit@beta, 2L, stats::quantile, probs = 0.9,
                            names = FALSE)))
})

test_that("a component with no elbow takes no clones and is named", {
  fit <- .assignFixture()
  ## A component every clone uses identically has no shape to its weight
  ## curve, so there is no non-arbitrary cutoff. kneed would return one.
  flat <- fit
  rest <- flat@beta[, -1L, drop = FALSE]
  flat@beta[, -1L] <- rest / rowSums(rest) * 0.75
  flat@beta[, 1L] <- 0.25
  ## Exactly constant, with the rows still on the simplex.
  expect_equal(unname(flat@beta[, 1L]), rep(0.25, nrow(flat@beta)))
  expect_equal(rowSums(flat@beta), stats::setNames(rep(1, nrow(flat@beta)),
                                                   rownames(flat@beta)))
  ## Both warnings fire: the component with no elbow, and the groups not
  ## being a partition once it takes no clones.
  expect_warning(
    expect_warning(assignClones(flat, method = "knee"), "no elbow"),
    "not a partition"
  )

  a <- .hush(assignClones(flat, method = "knee"))
  expect_true(is.na(attr(a, "cutoff")[[1L]]))
  expect_false(colnames(flat@beta)[1L] %in% a$component)
})

test_that("assignment validates what it is given", {
  expect_error(assignClones("not a fit"), "SternaFit")
  fit <- .assignFixture()
  expect_error(assignClones(fit, method = "bayes"), "should be one of")

  ## `"posterior"` runs on this fixture even though the outer optimizer
  ## reported status 1 with a gradient of 1.1e+08, and that is right
  ## rather than lax. The interval is conditional on the shared
  ## parameters, so what it needs is that each clone's own estimate be a
  ## conditional mode GIVEN them, which the inner solve delivers
  ## separately from whether the outer one converged. Measured here: the
  ## Newton step from the reported estimates is negligible.
  ##
  ## What it assigns is nobody, because at four components the cutoff is
  ## 0.25 and no clone's interval clears it on a fit this poorly
  ## identified. An empty table with the not-a-partition warning is the
  ## honest answer to "which clones demonstrably prefer a component", and
  ## it is a different statement from refusing to answer.
  got <- .hush(assignClones(fit, method = "posterior"))
  expect_s3_class(got, "data.frame")
  expect_identical(nrow(got), 0L)
  expect_identical(unique(got$method_version), character(0L))
  expect_identical(names(got),
                   c("clone", "component", "weight", "method_version"))
  expect_warning(assignClones(fit, method = "posterior"), "not a partition")
})

## ---------------------------------------------------------------------------
## "posterior": the cutoff is 1/K and the decision is the interval.
## ---------------------------------------------------------------------------

test_that("the posterior rule compares a bound, not a point", {
  s <- .ciSim(4L, 200L, 2L, c(0, 14, 30, 60, 90, 180), seed = 31L)
  fit <- .ciFitAtTruth(s)
  ## .hush: a per-component cutoff is not a partition, which
  ## `assignClones()` says out loud every time and is the point of the
  ## rule rather than a surprise.
  got <- .hush(assignClones(fit, method = "posterior"))
  expect_identical(unique(got$method_version), "assign.posterior/1")

  ## The cutoff is 1/K exactly, and it is the same for every component
  ## because it does not come from the data.
  expect_equal(unname(attr(got, "cutoff")), rep(0.5, 2L))

  ## Every assignment's point estimate clears the cutoff, since a lower
  ## bound never exceeds its estimate. The converse is the point of the
  ## rule and must fail: some clones are above 1/K and are not assigned,
  ## because their interval does not clear it.
  expect_true(all(got$weight > 0.5))
  above <- sum(fit@beta > 0.5)
  expect_lt(nrow(got), above)
  expect_gt(above - nrow(got), 0L)

  ## A wider interval assigns fewer clones, always. Nothing can be gained
  ## by asking for more confidence.
  wide <- .hush(assignClones(fit, method = "posterior", level = 0.999))
  expect_lte(nrow(wide), nrow(got))
  expect_true(all(paste(wide$clone, wide$component) %in%
                    paste(got$clone, got$component)))
})

test_that("the posterior rule is a one-sided test at its stated rate", {
  ## The claim in the documentation, simulated: among clones whose true
  ## weight is at or below the cutoff, the fraction wrongly assigned has
  ## to be near (1 - level)/2. This is the rule's own null and is the
  ## only thing that makes 1/K a defensible comparison point.
  skip_on_cran()
  times <- c(0, 14, 30, 60, 90, 180)
  ## `height`, so the two parameterizations are distinguishable, and
  ## `.ciCanonTruth()` rather than a second hand-written copy. This test
  ## kept `s$p[, ord]` after the coverage simulation moved to the
  ## canonical truth, and at a 3.17-fold peak spread that reads a
  ## false-assignment rate of 0.2169 against a nominal 0.0250.
  s <- .ciSim(6L, 900L, 2L, times, seed = 32L, height = c(1.3, 3.1))
  fit <- .ciFitAtTruth(s)
  truth <- .ciCanonTruth(s, fit)
  nm <- colnames(fit@beta)

  for (lev in c(0.95, 0.80)) {
    got <- .hush(assignClones(fit, method = "posterior", level = lev))
    asg <- matrix(FALSE, nrow(truth), ncol(truth), dimnames = dimnames(fit@beta))
    asg[cbind(match(got$clone, rownames(asg)), match(got$component, nm))] <- TRUE
    null <- truth <= 0.5
    ## Over every null cell the rate is far under nominal, and that is
    ## arithmetic rather than conservatism: most clones with a true
    ## weight at or below one half are nowhere near one half, and the
    ## stated rate applies at the boundary. Measured at 900 clones:
    ## 0.0033 at level 0.95 and 0.0089 at 0.80.
    ##
    ## The boundary is where the claim lives, so the band is set there.
    edge <- null & truth > 0.45
    rate <- mean(asg[null])
    edge.rate <- mean(asg[edge])
    cat(sprintf("\n  level %.2f: false assignment %.4f over %d null cells, %.4f over %d at the boundary, nominal %.4f\n",
                lev, rate, sum(null), edge.rate, sum(edge), (1 - lev) / 2))
    expect_lt(rate, (1 - lev) / 2)
    ## Twice nominal at the boundary. Measured against the canonical
    ## truth at a 3.17-fold peak spread, 900 clones: 0 of 78 boundary
    ## cells at level 0.95 and 0.0385 at 0.80, so the rule is
    ## conservative there rather than over-calling. The band is set from
    ## that measurement and is one-sided for a reason: an over-call is
    ## the failure that matters, and a rate below nominal is the rule
    ## being cautious about a weight its own interval does not pin down.
    expect_gt(sum(edge), 20L)
    expect_lt(edge.rate, 2 * (1 - lev) / 2)
  }
})

test_that("the posterior rule needs a fit that can carry an interval", {
  s <- .ciSim(3L, 60L, 2L, c(0, 14, 30, 60, 90, 180), seed = 33L)
  fit <- .ciFitAtTruth(s)
  d <- fit
  d@engine <- "decomptcr"
  expect_error(assignClones(d, method = "posterior"), "only available")
  bad <- fit
  bad@scale <- bad@scale * 3
  expect_error(assignClones(bad, method = "posterior"),
               "not conditional modes")
  ## And the other rules still work on a fit that cannot carry one, since
  ## they never needed one.
  expect_s3_class(assignClones(d, method = "dominant"), "data.frame")
})

test_that("a rule that can select nothing still returns a stamped table", {
  ## The reachable path for the zero-row stamp. At one component the
  ## posterior rule is refused outright, but `"knee"` and `"quantile"`
  ## can select nothing there for an ordinary reason: every weight is
  ## exactly 1, so no weight is strictly above any cutoff.
  tr <- .quiet(simulateTrajectories(n.group = 4L, n.clone = 15L, K = 1L,
                                    times = c(0, 30, 90, 180), seed = 1L,
                                    ragged = FALSE))
  fit <- .hush(runSterna(tr, n.basis = 1L, lambda = 1, seed = 1L))
  for (m in list(list(method = "quantile", q = 0.5),
                 list(method = "knee"))) {
    got <- .hush(do.call(assignClones, c(list(fit), m)))
    expect_s3_class(got, "data.frame")
    expect_identical(nrow(got), 0L, info = m$method)
    expect_true("method_version" %in% names(got), info = m$method)
  }
  ## And the posterior rule says why it cannot answer at one component,
  ## rather than returning an empty table that looks like a result.
  expect_error(assignClones(fit, method = "posterior"),
               "needs more than one component")
  expect_error(assignClones(fit, method = "posterior"), "no weight can exceed")
  ## `"dominant"` is a partition and still assigns everyone.
  expect_identical(nrow(assignClones(fit, method = "dominant")),
                   nrow(fit@beta))
})
