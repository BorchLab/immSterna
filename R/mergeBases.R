#' @importFrom stats cor dist as.dist hclust cutree approx
NULL

#' Merge basis components that say the same thing
#'
#' A decomposition fitted with more components than the data support ends up
#' with several that are near-duplicates. Merging them is how the published
#' analysis went from the fifteen components it fitted to the ten it reported.
#'
#' @section The two methods are not the same question:
#' `"decomptcr"` reproduces the published step. It correlates the *weight
#' columns* across clones, takes Euclidean distances between the rows of
#' that correlation matrix, clusters them with average linkage, cuts at
#' `height`, and replaces each cluster by the unweighted mean of its curves
#' with the summed weights. The published cut was at `height = 1`.
#'
#' `"correlation"` asks the question the merge is actually for: are two
#' components the same *curve*? It clusters on `1 - cor` between the
#' components evaluated over time, and replaces each cluster by a mean
#' weighted by how much the clones actually use each member.
#'
#' Clustering weight columns and clustering curves can disagree. Two
#' components with identical shapes are interchangeable and should merge
#' whatever their usage correlation says, and two components used by the
#' same clones are not thereby the same shape.
#'
#' @param x A [SternaFit-class].
#' @param method `"decomptcr"` or `"correlation"`; see above.
#' @param height Height at which to cut the dendrogram. No default. The
#'   published value for `"decomptcr"` is 1, and the cut decides how many
#'   components the analysis ends up reporting, so this package will not
#'   pick one for you.
#' @param grid.size Points at which the components are compared and
#'   tabulated.
#' @return A [SternaFit-class] with the merged components, whose basis is
#'   tabulated on the comparison grid.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 3,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 3, lambda = 1, seed = 1)
#' merged <- mergeBases(fit, method = "correlation", height = 0.05)
#' merged@K
#' @export
mergeBases <- function(x,
                       method = c("decomptcr", "correlation"),
                       height,
                       grid.size = 512L) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  method <- match.arg(method)
  if (missing(height)) {
    cli::cli_abort(c(
      "{.arg height} has no default and must be supplied.",
      i = "The cut decides how many components the analysis reports, which
           is the whole result. The published {.val decomptcr} cut is at
           {.val 1}."
    ))
  }
  if (length(height) != 1L || !is.numeric(height) || !is.finite(height) ||
      height <= 0) {
    cli::cli_abort("{.arg height} must be one positive finite number, not {.val {height}}.")
  }
  grid.size <- .oneCount(grid.size, "grid.size")
  if (x@K < 2L) {
    cli::cli_abort(c(
      "There is only one component, so there is nothing to merge.",
      i = "Fit with a larger {.arg n.basis} first."
    ))
  }

  grid <- .fitGrid(x, grid.size)
  b <- basisCurves(x, times = grid)
  beta <- x@beta
  before <- .fittedMean(x, b)

  cl <- switch(method,
    decomptcr = {
      ## Euclidean distance between the ROWS of the weight correlation
      ## matrix, average linkage.
      cm <- cor(beta)
      if (anyNA(cm)) {
        cli::cli_abort(c(
          "The weight correlation matrix is undefined.",
          i = "A component with the same weight in every clone has no
               correlation with anything. Drop it, or use
               {.code method = \"correlation\"}, which compares curves."
        ))
      }
      cutree(hclust(dist(cm, method = "euclidean"), method = "average"),
             h = height)
    },
    correlation = {
      cb <- cor(b)
      if (anyNA(cb)) {
        cli::cli_abort(c(
          "A component is constant over time, so its correlation is undefined.",
          i = "Refit with a smaller {.arg n.basis}."
        ))
      }
      cutree(hclust(as.dist(1 - cb), method = "average"), h = height)
    }
  )

  keep <- !duplicated(cl)
  groups <- lapply(which(keep), function(i) which(cl == cl[i]))
  w <- lapply(groups, function(g) {
    if (identical(method, "decomptcr")) {
      ## The published merge is an unweighted mean of the curves.
      rep(1 / length(g), length(g))
    } else {
      ## Weighted by how much the clones actually use each member.
      u <- colMeans(beta[, g, drop = FALSE])
      if (sum(u) <= 0) rep(1 / length(g), length(g)) else u / sum(u)
    }
  })

  nb <- vapply(seq_along(groups), function(i) {
    as.vector(b[, groups[[i]], drop = FALSE] %*% w[[i]])
  }, numeric(length(grid)))
  nbeta <- vapply(groups, function(g) rowSums(beta[, g, drop = FALSE]),
                  numeric(nrow(beta)))
  nbeta <- matrix(nbeta, nrow = nrow(beta))
  after <- (x@scale * nbeta) %*% t(nb)
  if (identical(x@config$likelihood, "beta-binomial")) {
    after <- after / (1 + after)
  }
  err <- max(abs(after - before)) / max(before)

  K <- length(groups)
  nm <- paste0("b", seq_len(K))
  dimnames(nbeta) <- list(rownames(beta), nm)
  basis.par <- t(nb)
  rownames(basis.par) <- nm

  cli::cli_inform(c(
    "v" = "{x@K} component{?s} merged to {K} at height {.val {height}}.",
    "*" = "{sum(lengths(groups) > 1L)} cluster{?s} of more than one.",
    "i" = "Largest relative change in a clone's mean trajectory:
           {.val {signif(err, 3)}}."
  ))

  out <- x
  out@basisSpec <- list(type = "tabulated", times = grid,
                        source = x@basisSpec$type)
  out@basisPar <- basis.par
  out@beta <- nbeta
  out@K <- as.integer(K)
  out@timeMap <- list(peak = grid[apply(nb, 2L, which.max)],
                      groups = groups, weights = w, merge.error = err)
  out@methodVersion <- .methodVersion(paste0("merge.", method))
  out@config <- c(x@config, list(merge.method = method,
                                 merge.height = height,
                                 merge.error = err))
  out@provenance <- c(x@provenance,
                      list(merge = .provenance(match.call(),
                                               list(method = method,
                                                    height = height),
                                               x@seed,
                                               list(K.before = x@K, K.after = K,
                                                    error = err))))
  methods::validObject(out)
  out
}

#' How far merging moved the fitted trajectories
#'
#' @param x A merged [SternaFit-class].
#' @return The largest relative change in any clone's mean trajectory.
#' @examples
#' tr <- simulateTrajectories(n.group = 3, n.clone = 12, K = 3,
#'                            times = c(0, 30, 90, 180), seed = 1)
#' fit <- runSterna(tr, n.basis = 3, lambda = 1, seed = 1)
#' mergeError(mergeBases(fit, method = "correlation", height = 0.05))
#' @export
mergeError <- function(x) {
  if (!is(x, "SternaFit")) {
    cli::cli_abort("{.arg x} must be a {.cls SternaFit}, not {.cls {class(x)}}.")
  }
  if (is.null(x@timeMap$merge.error)) {
    cli::cli_abort("{.arg x} has not been merged, so there is no merge error.")
  }
  x@timeMap$merge.error
}

#' The time grid a fit was evaluated on
#'
#' @param x A [SternaFit-class].
#' @param n Grid size, ignored for a basis that is already tabulated.
#' @return A numeric vector.
#' @keywords internal
.fitGrid <- function(x, n) {
  spec <- x@basisSpec
  switch(spec$type,
    tabulated = spec$times,
    decomptcr = seq_len(spec$n.time) - 1L,
    seq(spec$raw.range[1L], spec$raw.range[2L], length.out = n)
  )
}
