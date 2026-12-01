# Re-review summary of slopecenter-rr-oos.R (route-b build) against the
# review's before (rellib-r23) and first-build runs. Short = more than
# 1e-3 below the reference (max of lme4, the centered twin, and every
# arm of every build).
rd <- function(f) {
  x <- read.delim(f, strip.white = TRUE, colClasses = "character")
  for (v in intersect(c("llD", "llF", "llT", "llZ", "llL", "nwD", "nwF",
                        "tD", "tF", "rb", "noise", "gain", "cst"), names(x))) {
    x[[v]] <- if (v == "rb") as.numeric(x[[v]] %in% c("1", "TRUE")) else
      suppressWarnings(as.numeric(x[[v]]))
  }
  x
}
b <- rd("dev/reviews/slopecenter-review-oos-before.tsv")
a1 <- rd("dev/reviews/slopecenter-review-oos-after.tsv")
r <- rd("dev/reviews/slopecenter-rr-oos-after.tsv")
k <- paste(r$design, r$seed)
b <- b[match(k, paste(b$design, b$seed)), ]
a1 <- a1[match(k, paste(a1$design, a1$seed)), ]
ref <- pmax(r$llZ, r$llL, b$llZ, b$llL, r$llD, b$llD, a1$llD, r$llF, r$llT,
            b$llT, a1$llT, na.rm = TRUE)
cat("max(arm) - max(lme4, twin):",
    signif(max(ref - pmax(r$llZ, r$llL, b$llL, na.rm = TRUE)), 3), "\n")
sh <- function(ll, i = seq_along(ref)) ref[i] - ll
cnt <- function(x, label) {
  cat(sprintf("%-10s D short %2d (silent %d, max %.3g) | D warns at max %d | F short %2d (silent %2d) | F warns at max %d\n",
              label, sum(sh(x$llD) > 1e-3), sum(sh(x$llD) > 1e-3 & x$nwD == 0),
              max(sh(x$llD)), sum(sh(x$llD) <= 1e-3 & x$nwD > 0),
              sum(sh(x$llF) > 1e-3), sum(sh(x$llF) > 1e-3 & x$nwF == 0),
              sum(sh(x$llF) <= 1e-3 & x$nwF > 0)))
}
cnt(b, "0.84.0")
cnt(a1, "first")
cnt(r, "route b")
cat("\nper design, route b build:\n")
print(do.call(rbind, lapply(split(seq_len(nrow(r)), r$design), function(i) {
  data.frame(design = r$design[i[1]], rb = sum(r$rb[i] == 1),
             shD = sum(sh(r$llD[i], i) > 1e-3),
             warn_at_max = sum(sh(r$llD[i], i) <= 1e-3 & r$nwD[i] > 0),
             max_below_ref = signif(max(sh(r$llD[i], i)), 3),
             max_noise = signif(max(r$noise[i], na.rm = TRUE), 3),
             tDF_med = signif(median(r$tD[i] / r$tF[i]), 3),
             tDF_90 = signif(quantile(r$tD[i] / r$tF[i], 0.9), 3))
})), row.names = FALSE)
i <- which(r$rb == 1)
cat("\nroute b fits:", length(i), "of", nrow(r),
    "; reported below the reference by > 1e-4:", sum(sh(r$llD[i], i) > 1e-4),
    "> 1e-3:", sum(sh(r$llD[i], i) > 1e-3),
    "; max below:", signif(max(sh(r$llD[i], i)), 3),
    "; max above:", signif(max(-sh(r$llD[i], i)), 3), "\n")
cat("noise quantiles:", signif(quantile(r$noise[i], c(0, .5, .9, 1)), 3), "\n")
cat("gain (user f(p*) - polish) quantiles:",
    signif(quantile(r$gain[i], c(0, .5, .9, 1)), 3), "\n")
cat("user f(p*) - pre-fit f(pc) quantiles:",
    signif(quantile(r$cst[i], c(0, .5, .9, 1)), 3), "\n")
cat("max |cst| / noise:", signif(max(abs(r$cst[i]) / pmax(r$noise[i], 1e-300)), 3), "\n")
cat("\nD warnings at the maximum, route b build:\n")
for (j in which(sh(r$llD) <= 1e-3 & r$nwD > 0)) {
  cat(r$design[j], r$seed[j], "rb", r$rb[j], ":", substr(r$wD[j], 1, 200), "\n")
}
cat("\nF: short with warning on 0.84.0 or first build, silent now:\n")
for (j in which(sh(r$llF) > 1e-3 & r$nwF == 0 & (b$nwF > 0 | a1$nwF > 0))) {
  cat(r$design[j], r$seed[j], signif(sh(r$llF[j], j), 3), "\n")
}
j506 <- which(k == "nested 506")
cat("nested 506 F:", signif(ref[j506] - r$llF[j506], 3), "warns",
    r$nwF[k == "nested 506"], ":", substr(r$wF[k == "nested 506"], 1, 200), "\n")
td <- r$tD / r$tF
cat("time D/F all 56: median", signif(median(td), 3), "90th",
    signif(quantile(td, 0.9), 3), "; route b fits: median",
    signif(median(td[i]), 3), "\n")
