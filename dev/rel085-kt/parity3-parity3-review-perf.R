# rel085 key-table copy (lane parity3) of dev/reviews/parity3-review-perf.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - P3R_ARM=lane library: rellib-r24 (was wt-parity3-lib over rellib-r23); lane = c(rellib-r24, user lib), base = c(rellib-r23, user lib) (unchanged)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Review of lane parity3, check 7: the cost of ranef() and coef() at many
# levels. y ~ x + (1 | g), gaussian, 3 rows per level, seed 7. Arms:
#   P3R_ARM=lane  the lane build: ranef(), then coef(), each timed on a
#                 fresh fit (the joint covariance is cached per fit)
#   P3R_ARM=base  rellib-r23: ranef() and ranef(condVar = TRUE)
# Levels from P3R_LEVELS (comma list). Peak R heap from gc()'s max used.
#   P3R_ARM=lane P3R_LEVELS=1000,2000,5000 Rscript \
#     dev/reviews/parity3-review-perf.R > dev/reviews/parity3-review-perf-lane.txt
arm <- Sys.getenv("P3R_ARM", "lane")
lib <- if (arm == "lane") "C:/Users/adf44/source/r/rellib-r24" else "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
cat("arm", arm, "frmtmb from", dirname(system.file(package = "frmtmb")), "\n")
levs <- as.integer(strsplit(Sys.getenv("P3R_LEVELS", "1000,2000"), ",")[[1]])
peak_mb <- function() sum(gc()[, 6L])   # "max used" in Mb (Ncells + Vcells)
timed <- function(label, expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(val <- suppressWarnings(expr))[["elapsed"]]
  cat(sprintf("  %-26s %8.2f s   peak heap %8.0f MB\n", label, t, peak_mb()))
  invisible(val)
}
for (L in levs) {
  set.seed(7)
  n <- 3L * L
  g <- factor(rep(seq_len(L), each = 3L))
  x <- rnorm(n)
  y <- 1 + 0.5 * x + rnorm(L, 0, 0.7)[g] + rnorm(n)
  dd <- data.frame(y, x, g)
  cat(sprintf("levels %d rows %d\n", L, n))
  fit <- timed("frm()", frm(bf(y ~ x + (1 | g)), family = gaussian(),
                            data = dd))
  fit2 <- fit
  if (arm == "lane") {
    timed("ranef() first", ranef(fit))
    timed("ranef() again", ranef(fit))
    fit2 <- timed("refit", frm(bf(y ~ x + (1 | g)), family = gaussian(),
                               data = dd))
    timed("coef() first", coef(fit2))
  } else {
    timed("ranef()", ranef(fit))
    timed("ranef(condVar = TRUE)", ranef(fit, condVar = TRUE))
    timed("coef()", coef(fit))
  }
  rm(fit, fit2)
}
cat("done\n")
