# Lane ordmix (round of 2026-11-30): counts from dev/ordmix-r86-defer.R's
# logs, per arm.
#   hidden: a waiting fit (deferred) with a threshold standard error above
#     100 (mixture_ord_se_cut) and no "do not place" warning at the fit
#     or at the first summary();
#   false alarm: a fit whose largest threshold standard error is at most
#     100 and whose warning quotes one ("its standard error is").
#   Rscript dev/ordmix-r86-defer-sum.R <arm> [<arm> ...]
O <- "dev/rel086-log/kt/ordmix-out/"
rd <- function(f) utils::read.delim(f, stringsAsFactors = FALSE, quote = "",
                                    comment.char = "")
for (arm in commandArgs(TRUE)) {
  X <- do.call(rbind, lapply(Sys.glob(paste0(O, "defer-", arm, "-cum*.tsv")),
                             rd))
  X <- X[!duplicated(paste(X$family, X$re, X$n, X$seed)), ]
  ok <- X$err %in% "" | is.na(X$err)
  tse <- suppressWarnings(pmax(X$tse1, X$tse2, na.rm = TRUE))
  flat <- (tse > 100) %in% TRUE
  said <- X$fit_unplaced %in% TRUE | X$sum_unplaced %in% TRUE
  def <- X$deferred %in% TRUE
  cat(sprintf("== arm %s: %d fits, %d stopped with an error, %d waited\n",
              arm, nrow(X), sum(!ok), sum(def & ok)))
  print(table(design = paste(X$family, X$re, X$n)[ok], waited = def[ok]))
  cat("waited with a threshold SE above 100:", sum(def & flat), "\n")
  cat("  said at the fit:", sum(def & flat & X$fit_unplaced %in% TRUE),
      "; at summary():", sum(def & flat & X$sum_unplaced %in% TRUE),
      "; HIDDEN:", sum(def & flat & !said), "\n")
  for (j in which(def & flat)) {
    cat(sprintf("  %s %s n%d seed %d: tse %.4g, fit %s, summary %s\n",
                X$family[j], X$re[j], X$n[j], X$seed[j], tse[j],
                X$fit_unplaced[j], X$sum_unplaced[j]))
  }
  cat("did not wait, threshold SE above 100:", sum(!def & flat & ok),
      "; said at the fit:", sum(!def & flat & X$fit_unplaced %in% TRUE),
      "\n")
  # the threshold test's own words; "do not place" also ends the run-off
  # and lost-threshold texts, which other tests give
  quoted <- grepl("its standard error is", paste(X$fit_w, X$sum_w),
                  fixed = TRUE)
  cat("FALSE ALARMS (threshold SE at most 100, 'its standard error is'",
      "quoted):", sum(ok & !flat & quoted), "\n")
  cat("summary() gave a warning the fit did not, by design:",
      paste(names(table(X$sum_wc[ok & X$sum_nwarn > 0])),
            table(X$sum_wc[ok & X$sum_nwarn > 0]), collapse = "; "), "\n")
  cat("waited, SE at most 100, a summary() warning of any kind:",
      sum(ok & def & !flat & X$sum_nwarn > 0), "; a degenerate one:",
      sum(ok & def & !flat & X$sum_degen %in% TRUE), "\n")
  cat("errors:", paste(X$family[!ok], X$re[!ok], X$n[!ok], X$seed[!ok],
                       collapse = "; "), "\n")
}
