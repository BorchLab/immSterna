#' Aggregate per-clone weights to the grouping unit
#'
#' [cloneWeights()] gives one shape vector per clone. Almost every downstream
#' question is asked of a group rather than a clone, so the clones have to be
#' combined, and *how* they are combined changes the answer. This function will
#' not pick for you silently: `method` is recorded in the stamp, so two tables
#' aggregated differently cannot be mistaken for each other.
#'
#' @section What each method computes:
#' Write \eqn{g} for a group, \eqn{n_g} for its clone count,
#' \eqn{\beta_{ik}} for clone \eqn{i}'s weight on component \eqn{k}, and
#' \eqn{s_i} for its amplitude.
#'
#' \describe{
#'   \item{`"mean"`}{\eqn{w_{gk} = n_g^{-1} \sum_{i \in g} \beta_{ik}}.
#'     Every clone counts once, whatever its size. This is the share of
#'     *clones* using a component, and it is the aggregation
#'     [testEnrichment()] tests.}
#'   \item{`"amplitude"`}{\eqn{w_{gk} = \sum_{i \in g} s_i \beta_{ik} /
#'     \sum_{i \in g} s_i}. Clones count in proportion to how big they
#'     are. This is the share of the group's *clonal mass* in a component,
#'     and one expanded clone can dominate it, which is the point: that is
#'     what a repertoire-level readout should do.}
#'   \item{`"median"`}{\eqn{w_{gk} = \mathrm{median}_{i \in g}
#'     \beta_{ik}}, divided by the row's own sum. Robust to a handful of
#'     clones with extreme shapes. A component-wise median of simplex
#'     vectors does not itself lie on the simplex, so the row is
#'     renormalized and the raw row sums are returned in
#'     `attr(., "median.mass")`. A sum far from one says the group's
#'     clones disagree enough that the median is not representing any of
#'     them.}
#' }
#'
#' `"mean"` and `"amplitude"` are exactly on the simplex with no
#' renormalization, because each is a convex combination of rows that are
#' already on it.
#'
#' @param x A [SternaFit-class].
#' @param group.by Name of a `rowData` column of the fitted data giving
#'   each clone's group, or a vector of one group per clone. No default:
#'   grouping is the caller's to name, and this package never infers it
#'   from a column that looks right.
#' @param method `"mean"`, `"amplitude"` or `"median"`. See above.
#' @param export.table Return a `data.frame` carrying `method_version`
#'   instead of a matrix.
#' @return A group by `K` matrix with an `n.clone` attribute, or a
#'   `data.frame` with one row per group.
#' @examples
#' tr <- simulateTrajectories(n.group = 4, n.clone = 15, K = 2,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 2, lambda = 1, seed = 1)
#' groupWeights(fit, group.by = ".block")
#' groupWeights(fit, group.by = ".block", method = "amplitude")
#' @export
groupWeights <- function(x, group.by,
                         method = c("mean", "amplitude", "median"),
                         export.table = FALSE) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  if (missing(group.by)) {
    cli::cli_abort(c(
      "{.arg group.by} has no default and must be supplied.",
      i = "This package knows about clones and a grouping column the
           caller names. Which column that is cannot be guessed."
    ))
  }
  method <- match.arg(method)

  grp <- .enrichmentUnit(x, group.by, arg = "group.by")
  beta <- x@beta
  if (nrow(beta) == 0L) {
    cli::cli_abort("{.arg x} has no clones, so there is nothing to aggregate.")
  }
  comp <- colnames(beta)
  if (is.null(comp)) comp <- paste0("b", seq_len(ncol(beta)))
  lev <- sort(unique(grp))
  n.clone <- as.integer(table(factor(grp, levels = lev)))

  byGroup <- function(f) {
    v <- vapply(lev, function(g) f(beta[grp == g, , drop = FALSE]),
                numeric(ncol(beta)))
    matrix(v, nrow = length(lev), ncol = ncol(beta), byrow = TRUE)
  }

  mass <- NULL
  w <- switch(method,
    mean = byGroup(colMeans),
    amplitude = {
      s <- as.vector(x@scale)
      tot <- as.vector(rowsum(s, grp, reorder = TRUE))
      if (any(tot <= 0)) {
        cli::cli_abort(c(
          "Group{?s} {.val {lev[tot <= 0]}} ha{?s/ve} no clonal mass.",
          i = "An amplitude-weighted mean is undefined there. Use
               {.code method = \"mean\"}."
        ))
      }
      num <- rowsum(s * beta, grp, reorder = TRUE)
      unname(num) / tot
    },
    median = {
      m <- byGroup(function(b) apply(b, 2L, stats::median))
      mass <- rowSums(m)
      if (any(mass <= 0)) {
        cli::cli_abort(c(
          "Group{?s} {.val {lev[mass <= 0]}} ha{?s/ve} a zero median on
           every component.",
          i = "There is nothing to renormalize. Use
               {.code method = \"mean\"}."
        ))
      }
      m / mass
    }
  )
  w <- matrix(w, nrow = length(lev), dimnames = list(lev, comp))
  rs <- rowSums(w)
  if (max(abs(rs - 1)) > 1e-8) {
    cli::cli_abort(c(
      "Aggregated rows do not sum to one; worst deviation
       {.val {signif(max(abs(rs - 1)), 3)}}.",
      i = "The weights this was built from are {.val
           {signif(max(abs(rowSums(beta) - 1)), 3)}} off the simplex."
    ))
  }

  if (!export.table) {
    attr(w, "n.clone") <- stats::setNames(n.clone, lev)
    attr(w, "method") <- method
    if (!is.null(mass)) {
      attr(w, "median.mass") <- stats::setNames(mass, lev)
    }
    return(w)
  }
  out <- data.frame(group = lev, stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(w))
  out$n.clone <- n.clone
  if (!is.null(mass)) out$median.mass <- mass
  rownames(out) <- NULL
  .stamp(out, paste0("group.", method))
}
