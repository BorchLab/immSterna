## The beta-binomial observation model, as an alternative to the negative
## binomial. `sternaControl(likelihood = "beta-binomial")` selects it.
##
## It is the exact model for a count out of a known number of draws, which
## is what a repertoire sample is, and that is a real argument for it. It
## is not the default, for a reason that is measured rather than asserted;
## see `?sternaControl` and the section in `.dbetabinomLog()` below.
##
## Parameterization. The negative binomial path works with the expected
## COUNT, because that is what its mean parameter is. This one works with
## the expected FREQUENCY, because the beta-binomial's parameter is a
## probability: `log.p = log.mu - log.depth`, which the model supplies
## directly as `log s_i + log h_i(t)` with no subtraction needed.

#' Beta-binomial log density
#'
#' \deqn{k \sim \mathrm{BetaBinom}(n, a, b), \quad a = \mu\varphi, \quad
#'   b = (1-\mu)\varphi}
#'
#' so that \eqn{E[k] = n\mu} and \eqn{\varphi} is the concentration. Then
#'
#' \deqn{\log f(k) = \log\binom{n}{k} + \log B(k+a,\, n-k+b) -
#'   \log B(a,\, b)}
#'
#' @param y Observed counts.
#' @param log.p Log expected frequency, `log.mu - log.depth`.
#' @param n Sample depth, the number of draws.
#' @param phi Concentration, strictly positive.
#' @param lchoose.ny Precomputed `lchoose(n, y)`, which is constant data.
#' @return A vector of log densities.
#' @keywords internal
.dbetabinomLog <- function(y, log.p, n, phi, lchoose.ny) {
  mu <- exp(log.p)
  a <- mu * phi
  b <- (1 - mu) * phi
  lchoose.ny +
    lgamma(y + a) + lgamma(n - y + b) - lgamma(n + phi) -
    lgamma(a) - lgamma(b) + lgamma(phi)
}

#' Beta-binomial lower tail on the log scale
#'
#' There is no closed form, so this sums the mass function. That is
#' affordable here and nowhere else: `q` is a detection floor minus one, a
#' small whole number, so the sum is a handful of terms.
#'
#' The sum is taken over a fixed `0:max(q)` with a data-valued 0/1 mask rather
#' than a per-observation loop, because the number of terms has to be fixed
#' when the tape is built. Terms are scaled by the \eqn{j = 0} term before
#' exponentiating: for the frequencies this package sees the mass function is
#' decreasing, so every ratio is at most one and nothing overflows.
#'
#' @param q Whole-number upper limits, one per censored observation.
#' @param log.p Log expected frequency at those observations.
#' @param n Depth at those observations.
#' @param phi Concentration.
#' @param lchoose.nj A `length(q)` by `max(q) + 1` matrix of
#'   `lchoose(n, j)` for `j = 0:max(q)`, which is constant data.
#' @return A vector of log probabilities.
#' @keywords internal
.pbetabinomLog <- function(q, log.p, n, phi, lchoose.nj) {
  qmax <- max(q)
  l0 <- .dbetabinomLog(0, log.p, n, phi, lchoose.nj[, 1L])
  acc <- 1
  if (qmax >= 1L) {
    for (j in seq_len(qmax)) {
      keep <- as.numeric(j <= q)
      lj <- .dbetabinomLog(j, log.p, n, phi, lchoose.nj[, j + 1L])
      ## The mask goes inside the exponent as well as outside it.
      acc <- acc + keep * exp(keep * (lj - l0))
    }
  }
  l0 + log(acc)
}

#' Constant data the beta-binomial needs
#'
#' `lchoose(n, k)` does not involve a parameter, so it is computed once.
#' The contract is checked at the same time, because it is stricter than
#' the negative binomial's and a caller who switches likelihood is owed a
#' clear refusal rather than a `NaN`.
#'
#' @param dat Output of [.sternaData()].
#' @return A list with `lchoose.ny` for the observed rows and
#'   `lchoose.nj` for the censored ones.
#' @keywords internal
.betabinomData <- function(dat) {
  y <- dat$count
  n <- dat$depth
  if (any(y > n)) {
    bad <- which(y > n)
    cli::cli_abort(c(
      "{length(bad)} observation{?s} ha{?s/ve} a count above the sample's
       depth.",
      x = "For example count {.val {y[bad[1L]]}} out of
           {.val {n[bad[1L]]}}.",
      i = "A beta-binomial draws the count from the depth, so this cannot
           happen. The negative binomial does not and will fit it.",
      i = "Check {.arg depth.by}: a depth that counts something other
           than what {.arg count.by} counts is the usual cause."
    ))
  }
  if (any(n != round(n))) {
    ## Distinct depths, not clone-sample cells. `dat$depth` has one entry
    ## per flattened cell, so counting its entries reported 354 for a
    ## cohort with 24 samples and sent the reader looking for 354 bad
    ## values in a 24-row table. And it names one, which every other
    ## contract check in this package does.
    bad <- unique(n[n != round(n)])
    cli::cli_abort(c(
      "{length(bad)} distinct depth{?s} {?is/are} not a whole number.",
      x = "For example {.val {bad[1L]}}.",
      i = "A beta-binomial needs a number of draws. The negative binomial
           uses the depth as an offset and does not."
    ))
  }
  qmax <- if (length(dat$cens)) max(dat$cens.q) else 0L
  list(
    lchoose.ny = lchoose(n[dat$obs], y[dat$obs]),
    lchoose.nj = if (length(dat$cens)) {
      outer(n[dat$cens], seq.int(0L, qmax), lchoose)
    } else {
      matrix(0, 0L, qmax + 1L)
    }
  )
}

#' Is every expected frequency inside the unit interval?
#'
#' The beta-binomial's domain. Under the logit link the engine uses this
#' cannot fail, which is the point of still checking it: it is the guard
#' that the link is being applied. Remove the link and this fires, with
#' the count of offending cells and the worst frequency, instead of a
#' `NaN` gradient from inside `nlminb`.
#'
#' @param log.p Log expected frequencies.
#' @return A list with `ok`, the count `n.bad` outside, and the worst
#'   `max.log.p`.
#' @keywords internal
.betabinomDomain <- function(log.p) {
  bad <- !is.finite(log.p) | log.p >= 0
  ## reason: a fit with no observations at all gives `max()` an empty
  ## vector, which warns and returns -Inf. That is the right answer for
  ## "the worst frequency seen" when none was seen, and a warning about
  ## it is not something a caller can act on.
  list(ok = !any(bad), n.bad = sum(bad),
       max.log.p = suppressWarnings(max(log.p)))
}
