# Lane routeb: each case against the multi-start reference, the best
# value over every arm of every library run (dev/routeb-ms.R). A fit's
# value is its point re-evaluated on the centered tape where there is one
# (vc_D, vc_F; the user's tape loses digits near a singular covariance),
# else its own logLik (under a prior, the log posterior in the raw
# column's units). Per library: the default's gap below the reference,
# its reported logLik less its point's value, and its conditions.
# Usage: Rscript dev/routeb-mssum.R <set> <tag:arm> [<tag:arm> ...]
a <- commandArgs(TRUE)
set <- a[1]
runs <- strsplit(a[-1], ":")
rd <- lapply(runs, function(r) {
  f <- sprintf("dev/routeb-log/ms-%s-%s-%s.tsv", set, r[2], r[1])
  x <- utils::read.delim(f, stringsAsFactors = FALSE, quote = "")
  x$lab <- paste(r[1], r[2], sep = ":")
  x
})
names(rd) <- vapply(rd, function(x) x$lab[1], "")
key <- function(x) paste(x$design, x$seed)
keys <- unique(unlist(lapply(rd, key)))
val <- function(x, arm) {
  vc <- x[[paste0("vc_", arm)]]
  v <- x[[paste0("v_", arm)]]
  if (is.null(vc)) return(v)
  ifelse(is.finite(vc), vc, v)
}
# designs whose standardized column is another model (dev/slopes2-designs.R
# gives them no twin): only D and F are the same model
noexact <- c("diag_year", "cs3_year")
best <- vapply(keys, function(k) {
  m <- -Inf
  for (x in rd) {
    r <- x[key(x) == k, ]
    if (!nrow(r)) next
    tw <- if (r$design %in% noexact) NA_real_ else c(r$v_S, r$v_R, r$v_L)
    m <- max(m, val(r, "D"), val(r, "F"), tw, na.rm = TRUE)
  }
  m
}, 0)
warns <- function(w) {
  w <- as.character(w)
  w[is.na(w)] <- ""
  w
}
cat("set", set, "cases", length(keys), "\n")
for (x in rd) {
  b <- best[key(x)]
  gap <- b - val(x, "D")
  rep_err <- x$v_D - val(x, "D")
  w <- warns(x$w_D)
  m <- warns(x$m_D)
  conv <- grepl("frmtmb_conv_", w)
  bmsg <- grepl("frmtmb_boundary_fit", m)
  short <- gap > 1e-3
  cat(sprintf(paste("%-9s D: short>1e-3 %d (silent %d) max %.3g | gap>1e-6 %d",
                    "| conv warn %d (at ref within 1e-3: %d) | boundary msg",
                    "%d | route b %d (boundary %d) | reported-minus-point",
                    "max %.3g\n"),
              x$lab[1], sum(short, na.rm = TRUE),
              sum(short & !nzchar(w), na.rm = TRUE), max(gap, na.rm = TRUE),
              sum(gap > 1e-6, na.rm = TRUE), sum(conv),
              sum(conv & !short, na.rm = TRUE), sum(bmsg),
              sum(x$rb_D %in% TRUE), sum(x$rbb_D %in% TRUE),
              max(abs(rep_err), na.rm = TRUE)))
}
cat("\nper case: ref, then per library gap (ref - point), reported - point,",
    "code, route b, warnings | messages\n")
for (k in keys) {
  line <- sprintf("%-16s ref %.6f", k, best[[k]])
  for (x in rd) {
    r <- x[key(x) == k, ]
    if (!nrow(r)) next
    line <- paste0(line, sprintf(" || %s gap %.2e rep %.1e c%s rb %s%s %s | %s",
      x$lab[1], best[[k]] - val(r, "D"), r$v_D - val(r, "D"), r$code_D,
      substr(r$rb_D, 1, 1), if (isTRUE(r$rbb_D)) "B" else "",
      gsub("frmtmb_", "", warns(r$w_D)), gsub("frmtmb_", "", warns(r$m_D))))
  }
  cat(line, "\n")
}
cat("END\n")
