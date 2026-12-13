# Review of the flat fix: summary of the cost runs (out/timing3/,
# out/xlib/) beside the worker's (dev/rel089-flatfix/out/timing/).
#   Rscript dev/rel089-flatfix/review/costsum.R > dev/rel089-flatfix/review/costsum.log
rd <- function(g) do.call(rbind, lapply(Sys.glob(g), read.delim,
                                        stringsAsFactors = FALSE))
T <- rd("dev/rel089-flatfix/review/out/timing3/*.tsv")
cat("timing3 rows", nrow(T), "\n")
cat("levels differ between arms:", sum(T$lv_new != T$lv_none | T$lv_old != T$lv_none), "\n")
print(table(T$lv_new))
cat(sprintf("final build: frm with test / frm without, summed %.3f median %.3f max %.2f (%s)\n",
            sum(T$new) / sum(T$none), median(T$new / T$none),
            max(T$new / T$none), T$id[which.max(T$new / T$none)]))
cat(sprintf("before-fix test in the final build: summed %.3f median %.3f\n",
            sum(T$old) / sum(T$none), median(T$old / T$none)))
cat(sprintf("fixed over before-fix, summed %.3f\n", sum(T$new) / sum(T$old)))
cat(sprintf("seconds summed: new %.1f none %.1f old %.1f\n", sum(T$new), sum(T$none), sum(T$old)))
r <- T$new / T$none
o <- order(-T$none)[1:8]
cat("the 8 slowest controls (seconds new/none/old):\n")
print(data.frame(id = T$id[o], new = round(T$new[o], 2), none = round(T$none[o], 2),
                 old = round(T$old[o], 2)), row.names = FALSE)
W <- rd("dev/rel089-flatfix/out/timing/*.tsv")
fit <- pmin(W$frm_a, W$frm_b) - W$new
cat(sprintf("worker (driver 1 build): (fit + test)/fit summed %.3f; before-fix %.3f; frm_a/frm_b %.3f\n",
            sum(fit + W$new) / sum(fit), sum(fit + W$old) / sum(fit),
            sum(W$frm_a) / sum(W$frm_b)))
X <- rd("dev/rel089-flatfix/review/out/xlib/*.tsv")
if (!is.null(X) && nrow(X)) {
  a <- X[X$lib == "rellib-r29", c("id", "frm", "ver")]
  b <- X[X$lib == "rellib-r30", c("id", "frm", "ver")]
  M <- merge(a, b, by = "id", suffixes = c("_r29", "_r30"))
  cat("xlib pairs", nrow(M), " versions", unique(M$ver_r29), unique(M$ver_r30), "\n")
  cat(sprintf("R1 cost: final build frm() / 0.88.0 frm(), summed %.3f median %.3f max %.2f (%s)\n",
              sum(M$frm_r30) / sum(M$frm_r29), median(M$frm_r30 / M$frm_r29),
              max(M$frm_r30 / M$frm_r29), M$id[which.max(M$frm_r30 / M$frm_r29)]))
  cat(sprintf("seconds summed: r29 %.1f r30 %.1f\n", sum(M$frm_r29), sum(M$frm_r30)))
  J <- merge(M, T, by = "id")
  cat(sprintf("final build without the flat test / 0.88.0 (timing3 none scaled by xlib): summed %.3f\n",
              sum(J$frm_r30 * J$none / J$new) / sum(J$frm_r29)))
}
cat("COSTSUM DONE\n")
