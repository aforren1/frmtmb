# Score dev/runoff-accept-{before,after}.tsv (or the files named): per
# fixture, the draws where the run-off parameters' SEs are finite (before)
# and NaN with their reason (after), and the other SEs against before.
args <- commandArgs(TRUE)
fb <- if (length(args) >= 1) args[[1]] else "dev/runoff-accept-before.tsv"
fa <- if (length(args) >= 2) args[[2]] else "dev/runoff-accept-after.tsv"
b <- read.delim(fb, stringsAsFactors = FALSE)
a <- read.delim(fa, stringsAsFactors = FALSE)
b$lost[is.na(b$lost)] <- ""
a$lost[is.na(a$lost)] <- ""
m <- merge(b, a, by = c("fixture", "k", "par"), suffixes = c(".b", ".a"))
cat("files:", fb, fa, " rows:", nrow(m), "\n\n")
cat(sprintf("%-18s %5s %-26s %-26s %8s %8s %8s %10s %10s %8s\n",
            "fixture", "draws", "level before", "level after",
            "fin.bef", "nan.aft", "others=", "max|rel|", "moved",
            "codes"))
for (fx in unique(m$fixture)) {
  d <- m[m$fixture == fx, ]
  run <- d$named.a
  draws <- length(unique(d$k))
  # a run-off draw: before, at least one named SE is finite; after, every
  # named SE is NaN with reason runoff or limit
  fin_b <- tapply(d$se.b[run], d$k[run], function(s) any(is.finite(s)))
  nan_a <- tapply(seq_len(nrow(d))[run], d$k[run], function(i) {
    all(!is.finite(d$se.a[i])) && all(d$lost.a[i] %in% c("runoff", "limit"))
  })
  oth <- !run
  eq <- tapply(seq_len(nrow(d))[oth], d$k[oth], function(i) {
    identical(d$se.b[i], d$se.a[i])
  })
  rel <- suppressWarnings(max(abs(d$se.a[oth] / d$se.b[oth] - 1),
                              na.rm = TRUE))
  lv <- function(x) paste(names(table(x)), table(x), sep = ":",
                          collapse = ",")
  lb <- unique(d[, c("k", "level.b", "reasons.b")])
  la <- unique(d[, c("k", "level.a", "reasons.a")])
  # over the draws where every run-off SE was finite before: where the
  # check had lost them already, the others are its own pseudo-inverse
  okd <- names(fin_b)[fin_b & tapply(d$se.b[run], d$k[run], function(s) all(is.finite(s)))]
  mv <- suppressWarnings(max(d$moved.a[as.character(d$k) %in% okd], na.rm = TRUE))
  cat(sprintf("%-18s %5d %-26s %-26s %8s %8s %8s %10.3g %10.3g %8s\n", fx,
              draws, lv(paste(lb$level.b, lb$reasons.b)),
              lv(paste(la$level.a, la$reasons.a)),
              if (length(fin_b)) sum(fin_b) else "-",
              if (length(nan_a)) sum(nan_a) else "-",
              sum(eq), rel, mv,
              lv(unique(d[, c("k", "code.a")])$code.a)))
}
cat("\nrun-off parameters per fixture (draw 0, after): par se.before se.after lost.after\n")
for (fx in unique(m$fixture)) {
  d <- m[m$fixture == fx & m$k == 0 & m$named.a, ]
  if (!nrow(d)) next
  cat(fx, ":", paste(sprintf("%s %.6g -> %s (%s)", d$par, d$se.b, d$se.a,
                             d$lost.a), collapse = "; "), "\n")
}
cat("\nother parameters per fixture (draw 0): par se.before se.after\n")
for (fx in unique(m$fixture)) {
  d <- m[m$fixture == fx & m$k == 0 & !m$named.a, ]
  cat(fx, ":", paste(sprintf("%s %.10g %.10g", d$par, d$se.b, d$se.a),
                     collapse = "; "), "\n")
}
# the brms-named displays
db <- read.delim(paste0(fb, ".disp.txt"), stringsAsFactors = FALSE)
da <- read.delim(paste0(fa, ".disp.txt"), stringsAsFactors = FALSE)
dd <- merge(db, da, by = c("fixture", "k", "name"), suffixes = c(".b", ".a"))
cat("\nsummary()/fixef() Est.Error: entries finite before -> not finite after, ",
    "and unchanged, per fixture\n")
for (fx in unique(dd$fixture)) {
  d <- dd[dd$fixture == fx, ]
  cat(sprintf("%-18s summary fin->NaN %3d  unchanged %3d  other %3d | fixef fin->NaN %3d unchanged %3d other %3d\n",
              fx,
              sum(is.finite(d$summary_se.b) & !is.finite(d$summary_se.a)),
              sum(mapply(identical, d$summary_se.b, d$summary_se.a)),
              sum(!(is.finite(d$summary_se.b) & !is.finite(d$summary_se.a)) &
                    !mapply(identical, d$summary_se.b, d$summary_se.a)),
              sum(is.finite(d$fixef_se.b) & !is.finite(d$fixef_se.a)),
              sum(mapply(identical, d$fixef_se.b, d$fixef_se.a)),
              sum(!(is.finite(d$fixef_se.b) & !is.finite(d$fixef_se.a)) &
                    !mapply(identical, d$fixef_se.b, d$fixef_se.a))))
}
cb <- read.delim(paste0(fb, ".ci.txt"), stringsAsFactors = FALSE)
ca <- read.delim(paste0(fa, ".ci.txt"), stringsAsFactors = FALSE)
cc <- merge(cb, ca, by = c("fixture", "k", "name"), suffixes = c(".b", ".a"))
cat("\nconfint() width: finite before -> not finite after, unchanged, other\n")
for (fx in unique(cc$fixture)) {
  d <- cc[cc$fixture == fx, ]
  f2n <- is.finite(d$width.b) & !is.finite(d$width.a)
  same <- mapply(identical, d$width.b, d$width.a)
  cat(sprintf("%-18s %3d %3d %3d\n", fx, sum(f2n), sum(same),
              sum(!f2n & !same)))
}
cat("\nsummary()/fixef()/confint(): max relative change where finite before and after\n")
rel <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (!any(ok)) return(0)
  max(abs(a[ok] / b[ok] - 1))
}
for (fx in unique(dd$fixture)) {
  d <- dd[dd$fixture == fx, ]
  e <- cc[cc$fixture == fx, ]
  cat(sprintf("%-18s summary %9.3g  fixef %9.3g  confint width %9.3g\n", fx,
              rel(d$summary_se.a, d$summary_se.b),
              rel(d$fixef_se.a, d$fixef_se.b),
              rel(e$width.a, e$width.b)))
}
