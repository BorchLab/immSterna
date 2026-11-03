#' immSterna: shared continuous-time basis decomposition of clonal trajectories
#'
#' Decomposes longitudinal TCR and BCR clonal frequency trajectories into a
#' small library of basis functions of continuous time, shared across all
#' clones, together with per-clone weights on the simplex.
#'
#' The model is
#' \deqn{\mu_i(t) = s_i \sum_{k=1}^{K} \beta_{ik} b_k(t)}
#' where \eqn{b_k} is shared by every clone, \eqn{\beta_i} lies on the
#' simplex and carries shape, and \eqn{s_i} carries amplitude.
#'
#' Two engines sit behind `fitTrajectories()`. `"decomptcr"` reproduces the
#' published DecompTCR code path. `"sterna"` is a rebuild with a count
#' likelihood that carries sequencing depth, an identifiable penalized spline
#' basis, and group-level tests that hold their nominal level when clones are
#' nested within subjects.
#'
#' @keywords internal
"_PACKAGE"
