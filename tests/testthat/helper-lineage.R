## A repertoire with known lineage structure.
##
## A few germline ancestors, each throwing off somatically mutated
## descendants, plus unrelated background sequences sharing the same V, J
## and length groups. The background is not decoration: without it the
## distance-to-nearest distribution has only one mode and
## `shazam::findThreshold()` correctly finds nothing to cut at.

.lineageSim <- function(n.lineage = 25L, n.member = 12L, n.background = 300L,
                        subject = "A", mut = 0.06, times = c(0, 30, 90, 180)) {
  vs <- paste0("IGHV", 1:4)
  lens <- c(36L, 39L, 42L)
  fam <- do.call(rbind, lapply(seq_len(n.lineage), function(L) {
    len <- lens[(L %% 3L) + 1L]
    anc <- paste(sample(c("A", "C", "G", "T"), len, TRUE), collapse = "")
    seqs <- vapply(seq_len(n.member), function(i) {
      x <- strsplit(anc, "")[[1L]]
      k <- which(stats::runif(len) < mut)
      if (length(k)) x[k] <- sample(c("A", "C", "G", "T"), length(k), TRUE)
      paste(x, collapse = "")
    }, character(1L))
    data.frame(subject = subject, junction = seqs, v = vs[(L %% 4L) + 1L],
               j = "IGHJ4", day = sample(times, n.member, TRUE),
               truth = sprintf("%s_L%02d", subject, L),
               stringsAsFactors = FALSE)
  }))
  bg <- do.call(rbind, lapply(seq_len(n.background), function(i) {
    len <- lens[(i %% 3L) + 1L]
    data.frame(subject = subject,
               junction = paste(sample(c("A", "C", "G", "T"), len, TRUE),
                                collapse = ""),
               v = vs[(i %% 4L) + 1L], j = "IGHJ4",
               day = sample(times, 1L),
               truth = sprintf("%s_bg%03d", subject, i),
               stringsAsFactors = FALSE)
  }))
  rbind(fam, bg)
}

#' Adjusted Rand index between two partitions
#'
#' Written out rather than taken from a package, so the recovery check and
#' the thing it checks share no code.
.adjustedRand <- function(a, b) {
  t <- table(a, b)
  n <- sum(t)
  s <- sum(choose(t, 2))
  sa <- sum(choose(rowSums(t), 2))
  sb <- sum(choose(colSums(t), 2))
  exp <- sa * sb / choose(n, 2)
  (s - exp) / ((sa + sb) / 2 - exp)
}
