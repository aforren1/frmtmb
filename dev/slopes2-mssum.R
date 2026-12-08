# Lane slopes2, fix round: summarize dev/slopes2-ms.R, base against lib.
# (a) the default short of the best of every fit of both arms (more than
# 1e-3), per design; (b) where the lib default kept its own start (no
# frmtmb_autoscale_starts message), whether it equals the base default:
# log-likelihood, estimates and SEs bitwise, warning count.
# Usage: Rscript dev/slopes2-mssum.R <base.tsv> <lib.tsv>
a <- commandArgs(TRUE)
rd <- function(f) {
  x <- utils::read.delim(f, quote = "", comment.char = "",
                         stringsAsFactors = FALSE)
  x[order(x$design, x$seed), ]
}
b <- rd(a[1]); l <- rd(a[2])
stopifnot(identical(paste(b$design, b$seed), paste(l$design, l$seed)))
best <- pmax(b$ll_D, b$ll_F, b$ll_S, b$ll_R, l$ll_D, l$ll_F, l$ll_S, l$ll_R,
             na.rm = TRUE)
cut <- 1e-3
row <- function(x, i) {
  g <- best[i] - x$ll_D[i]
  sh <- g > cut
  sprintf("short %2d (silent %2d) max %8.3g", sum(sh), sum(sh & x$w_D[i] == 0),
          max(g))
}
cat(sprintf("%-13s %3s | %-36s | %-36s | moved\n", "design", "n", "base D",
            "lib D"))
for (dn in unique(b$design)) {
  i <- b$design == dn
  cat(sprintf("%-13s %3d | %s | %s | %d\n", dn, sum(i), row(b, i), row(l, i),
              sum(l$st_D[i] > 0, na.rm = TRUE)))
}
all <- rep(TRUE, nrow(b))
cat(sprintf("%-13s %3d | %s | %s | %d\n", "TOTAL", nrow(b), row(b, all),
            row(l, all), sum(l$st_D > 0, na.rm = TRUE)))
# a fit that was at the best on base and is short on lib
lost <- which(best - b$ll_D <= cut & best - l$ll_D > cut)
cat("at the best on base and short on lib:", length(lost), "\n")
if (length(lost)) print(data.frame(design = b$design[lost], seed = b$seed[lost],
                                   gap = best[lost] - l$ll_D[lost]))
# (b) the default's own start kept
k <- which(l$st_D == 0)
same <- b$ll_D[k] == l$ll_D[k] & b$par_D[k] == l$par_D[k] &
  b$se_D[k] == l$se_D[k] & b$w_D[k] == l$w_D[k]
cat("(b) own start kept on lib:", length(k), "; identical to base",
    "(log-likelihood, estimates, SEs bitwise, warnings):", sum(same, na.rm = TRUE),
    "\n")
if (any(!same, na.rm = TRUE)) {
  j <- k[!same]
  print(data.frame(design = b$design[j], seed = b$seed[j],
                   dll = l$ll_D[j] - b$ll_D[j],
                   par = b$par_D[j] == l$par_D[j],
                   se = b$se_D[j] == l$se_D[j], wb = b$w_D[j], wl = l$w_D[j]))
}
# the starts' gap where another start was kept
m <- which(l$st_D > 0)
if (length(m)) {
  cat("another start kept on", length(m), "; gain over the base default:",
      "min", format(min(l$ll_D[m] - b$ll_D[m]), digits = 3),
      "max", format(max(l$ll_D[m] - b$ll_D[m]), digits = 3), "\n")
}
cat("time, lib D over base D: median", format(median(l$el_D / b$el_D), digits = 3),
    "90th", format(stats::quantile(l$el_D / b$el_D, 0.9), digits = 3),
    "max", format(max(l$el_D / b$el_D), digits = 3), "\n")
