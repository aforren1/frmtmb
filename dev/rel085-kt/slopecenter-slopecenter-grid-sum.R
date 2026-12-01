# rel085 key-table copy (lane slopecenter) of dev/slopecenter-grid-sum.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - rd() takes the directory: the before tag (a[1]) is READ from the lane tree frmtmb-wt-slopecenter/dev/slopecenter-log (gitignored, lane-local), the after tag (a[2]) from dev/rel085-log/kt/slopecenter-log
# ----- original script follows -----
# Lane slopecenter: summarize the calibration grids
# (dev/slopecenter-calib.R and -calib2.R, four tsv files per arm).
# Short = more than 1e-3 below the best arm of both libraries. Item
# 5045's count: fits the ratio rule engages (spread >= 0.05, engaged)
# that are within 1e-3 of the best and warn. Cost: t_D / t_F where the
# default engaged, median and 90th percentile.
# Usage: Rscript dev/slopecenter-grid-sum.R <before tag> <after tag>
a <- commandArgs(TRUE)
rd <- function(tag, dir) {
  do.call(rbind, lapply(c("calib-gau", "calib-pois", "calib2-gau",
                          "calib2-pois"), function(p) {
    x <- utils::read.delim(file.path(dir,
                                     paste0(p, "-", tag, ".tsv")),
                           quote = "", comment.char = "",
                           stringsAsFactors = FALSE)
    x$grid <- p
    x
  }))
}
B <- rd(a[1], "C:/Users/adf44/source/r/frmtmb-wt-slopecenter/dev/slopecenter-log")
L <- rd(a[2], "dev/rel085-log/kt/slopecenter-log")
stopifnot(identical(paste(B$design, B$c0, B$r, B$fam, B$form, B$seed, B$grid),
                    paste(L$design, L$c0, L$r, L$fam, L$form, L$seed, L$grid)))
best <- pmax(B$ll_ref, B$ll_F, B$ll_T, B$ll_D, L$ll_ref, L$ll_F, L$ll_T,
             L$ll_D, na.rm = TRUE)
k <- 1e-3
for (nm in c("before", "after")) {
  x <- if (nm == "before") B else L
  sh <- function(ll) is.na(ll) | best - ll > k
  eng <- x$as_D %in% TRUE
  ratio_eng <- eng & x$spread >= 0.05
  cat(sprintf(paste0("%s: cases %d ; short F %d ; short T %d (max %.3g) ;",
                     " short D %d (silent %d, max %.3g) ; ref short %d\n"),
              nm, nrow(x), sum(sh(x$ll_F)), sum(sh(x$ll_T)),
              max(best - x$ll_T, na.rm = TRUE), sum(sh(x$ll_D)),
              sum(sh(x$ll_D) & x$w_D == 0), max(best - x$ll_D, na.rm = TRUE),
              sum(sh(x$ll_ref))))
  fw <- !sh(x$ll_D) & x$w_D > 0
  cat(sprintf(paste0("  D warns at the maximum: %d of %d (engaged %d) ;",
                     " of the ratio rule's engaged fits (spread >= 0.05):",
                     " %d of %d\n"),
              sum(fw), sum(!sh(x$ll_D)), sum(fw & eng), sum(fw & ratio_eng),
              sum(ratio_eng & !sh(x$ll_D))))
  if ("wt_D" %in% names(x)) {
    wt <- unlist(strsplit(x$wt_D[fw & ratio_eng], " || ", fixed = TRUE))
    wt <- substr(wt[nzchar(wt)], 1, 45)
    if (length(wt)) print(sort(table(wt), decreasing = TRUE))
  }
  r <- x$t_D[eng] / pmax(x$t_F[eng], 0.01)
  rn <- x$t_D[eng & !sh(x$ll_F)] / pmax(x$t_F[eng & !sh(x$ll_F)], 0.01)
  cat(sprintf(paste0("  time D / F where engaged: median %.3g, 90th %.3g",
                     " (n %d) ; where engaged and F not short: median",
                     " %.3g, 90th %.3g (n %d)\n"),
              stats::median(r), stats::quantile(r, 0.9), length(r),
              stats::median(rn), stats::quantile(rn, 0.9), length(rn)))
  i <- which(sh(x$ll_D))
  if (length(i)) {
    print(data.frame(x[i, c("grid", "design", "c0", "r", "fam", "form",
                            "seed", "ratio")], shortD = signif(best[i] -
                                                                 x$ll_D[i], 3),
                     wD = x$w_D[i]), row.names = FALSE)
  }
}
