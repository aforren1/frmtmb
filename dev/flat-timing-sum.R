# Lane flat: summarizes dev/flat-out/timing/*.tsv (dev/flat-timing.R).
#   Rscript dev/flat-timing-sum.R > dev/flat-timing-sum.log
setwd("C:/Users/adf44/source/r/frmtmb-wt-flat")
T <- do.call(rbind, lapply(Sys.glob("dev/flat-out/timing/*.tsv"), read.delim,
                           stringsAsFactors = FALSE))
ids <- readLines("dev/flat-out/timing-ids.txt")
cat("cases", nrow(T), "of", length(ids), "; missing:",
    paste(setdiff(ids, T$id), collapse = ", "), "\n")
T <- T[is.finite(T$own), ]
frm <- pmin(T$frm_a, T$frm_b)
cat("with a fit:", nrow(T), "; source:", paste(names(table(T$source)),
                                               table(T$source), collapse = " "), "\n")
cat(sprintf("timing control frm_a/frm_b: summed %.3f median %.3f range [%.3f, %.3f]\n",
            sum(T$frm_a) / sum(T$frm_b), median(T$control), min(T$control),
            max(T$control)))
cat(sprintf("own (test's own Hessian): (frm + check)/frm summed %.3f median %.3f max %.3f\n",
            sum(frm + T$own) / sum(frm), median(T$cost_own), max(T$cost_own)))
cat(sprintf("se  (SE check's Hessian): (frm + check)/frm summed %.3f median %.3f max %.3f\n",
            sum(frm + T$se) / sum(frm), median(T$cost_se), max(T$cost_se)))
cat(sprintf("bound: 1.32 * 1.5 = %.2f summed\n", 1.32 * 1.5))
for (s in unique(T$source)) {
  m <- T$source == s
  cat(sprintf("  %-10s n %3d own summed %.3f median %.3f; se summed %.3f median %.3f\n", s,
              sum(m), sum(frm[m] + T$own[m]) / sum(frm[m]), median(T$cost_own[m]),
              sum(frm[m] + T$se[m]) / sum(frm[m]), median(T$cost_se[m])))
}
o <- order(-T$cost_own)
cat("largest own cost:\n")
print(utils::head(T[o, c("id", "source", "frm_a", "frm_b", "own", "se", "cost_own", "cost_se")], 6),
      row.names = FALSE)
cat("TIMING SUM DONE\n")
