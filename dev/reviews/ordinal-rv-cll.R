# Reviewer: cloglog log(1 - F) near exp()'s overflow, where the true
# value -exp(x) and its derivative are still doubles (x < 709.78).
# Tape derivative of the top category of cumulative("cloglog") and of
# the stopping/continuing terms of sratio/cratio("cloglog") in eta,
# base vs lane.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-cll.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
raw <- c(-1, log(1.5), log(1.5))   # tau = -1, 0.5, 2
tau <- c(-1, 0.5, 2)
xs <- c(600, 700, 705, 708, 709, 709.2, 709.4, 709.5, 709.6, 709.7, 709.75,
        709.78)
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  fam <- get(fn)("cloglog")
  for (y in c(1, 4)) {
    bad <- character()
    for (x in xs) {
      # x = tau_k - eta for the threshold the row reads at its far end
      eta <- if (y == 4) tau[3] - x else tau[1] + x
      f <- function(m) fam$lpdf(y, list(mu = m, disc = 1), list(),
                                list(tau_raw = raw))
      v <- f(eta)
      tp <- RTMB::MakeTape(function(m) f(m), eta)
      g <- as.numeric(tp$jacobian(eta))
      bad <- c(bad, sprintf("x=%g v=%.4g g=%.4g", x, v, g))
    }
    cat(sprintf("%s %-10s y=%d: %s\n", arm, fn, y, paste(bad, collapse = " | ")))
  }
}
cat("DONE cll", arm, "\n")
