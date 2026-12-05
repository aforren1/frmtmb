# Lane ordinal, fix round 1: the grouped acat density without its
# unreachable plain branch (review finding 6).
rep1 <- function(s, old, new) {
  hits <- gregexpr(old, s, fixed = TRUE)[[1]]
  if (length(hits) != 1L || hits[1] < 0) {
    stop("not exactly one match: ", substr(old, 1, 60))
  }
  sub(old, new, s, fixed = TRUE)
}
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/thres.R"
s <- paste(readLines(f), collapse = "\n")
s <- rep1(s, '  live <- lapply(seq_len(K1max), function(j) as.numeric(j <= nk))
  q <- link[["logit_eta"]]
  if (!is.null(q)) {
    "[<-" <- RTMB::ADoverload("[<-")
    qs <- Map(function(x, l) q(x) * l, xs, live)
    out <- 0 * qs[[1L]]
    for (k in seq_len(K1max + 1L)) {
      rows <- which(y == k & k <= nk + 1L)
      if (!length(rows)) next
      out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k,
                                   top = nk[rows] + 1L)
    }
    return(out)
  }
  E <- acat_general_E(xs, link, live)
  num <- 0
  den <- NULL
  for (r in seq_len(K1max + 1L)) {
    num <- num + as.numeric(y == r) * E[[r]]
    if (is.null(den)) {
      den <- E[[r]]
    } else {
      on <- as.numeric(r <= nk + 1L)
      den <- on * RTMB::logspace_add(den, E[[r]]) + (1 - on) * den
    }
  }
  num - den
}', '  live <- lapply(seq_len(K1max), function(j) as.numeric(j <= nk))
  q <- ord_q(link)
  "[<-" <- RTMB::ADoverload("[<-")
  qs <- Map(function(x, l) q(x) * l, xs, live)
  out <- 0 * qs[[1L]]
  for (k in seq_len(K1max + 1L)) {
    rows <- which(y == k & k <= nk + 1L)
    if (!length(rows)) next
    out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k,
                                 top = nk[rows] + 1L)
  }
  out
}')
s <- rep1(s, "#' Grouped acat off the logit: `acat_general_E()` over threshold
#' positions up to the largest group, a position past a row's own slice
#' switched off, and the normalizer frozen past the row's top category.
#' With the link's log-odds form, each category is `acat_general_lp()`
#' on its own rows, as `fam_acat()` forms it.", "#' Grouped acat off the logit: threshold positions up to the largest
#' group, a position past a row's own slice switched off, and each
#' category `acat_general_lp()` on its own rows, as `fam_acat()` forms
#' it, its normalizer frozen past the row's top category.")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT3 DONE\n")
