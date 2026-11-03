#' @param object A [SternaFit-class].
#' @rdname SternaFit-class
setMethod("show", "SternaFit", function(object) {
  cv <- object@convergence
  head <- c(
    "{.cls SternaFit} ({object@engine}), {object@K} component{?s}",
    "*" = "{nrow(object@beta)} clone{?s}, seed {.val {object@seed}}"
  )
  body <- if (identical(object@engine, "decomptcr")) {
    ## Peaks are grid positions during fitting; report the day they mean.
    peak.day <- object@timeMap$day.grid[cv$peaks[nrow(cv$peaks), ]]
    c(
      "*" = "inverse length scale {.val {object@config$inverse.length.scale}},
             beta prior {.val {object@config$beta.prior}}",
      "*" = "objective {.val {signif(cv$trace[1L], 8)}} to
             {.val {signif(cv$objective, 8)}} over {cv$iterations} iteration{?s}",
      "*" = "no convergence check upstream, so none here",
      "*" = "{cv$retapes} re-tape{?s}; a peak that keeps moving means a
             nearly flat basis, not a converging one",
      "*" = "peaks at day {.val {peak.day}}"
    )
  } else {
    c(
      "*" = "dispersion {.val {signif(object@dispersion, 4)}}, lambda
             {.val {object@config$lambda}}",
      "*" = "objective {.val {signif(cv$objective, 8)}}, best of
             {cv$tries} attempt{?s}",
      "*" = "gradient norm {.val {signif(cv$gradient.norm, 3)}} (a
             diagnostic, not a convergence test)",
      "*" = "peak times {.val {signif(object@timeMap$peak, 4)}}"
    )
  }
  cli::cli_inform(c(head, body,
                    "*" = "method {.val {object@methodVersion}}"))
})
