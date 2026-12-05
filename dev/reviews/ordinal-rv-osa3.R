# Reviewer, short check: ord_cumulative_osa() at a touch (two cs()
# thresholds equal, observed and not observed) and at a crossing wider
# than 709 (unobserved), against the data path. Doubles and tape.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "\n")
osa <- methods::getClass("osa", where = asNamespace("RTMB"))
raw <- c(-1, log(0.5), log(1))   # tau = -1, -0.5, 0.5
fmt <- function(v) paste(format(v, digits = 10), collapse = " ")
cases <- list(
  # category 3 touches: tau_2 - cs_2 == tau_3 - cs_3 (cs_2 = -1, cs_3 = 0)
  touch = matrix(c(0, -1, 0), 1, 3),
  # category 3 crossed by 1000 on the logit scale
  wide = matrix(c(0, -1000, 0), 1, 3)
)
for (nm in names(cases)) {
  for (lk in c("logit", "probit")) {
    fam <- cumulative(lk)
    for (y in 1:4) {
      dp <- list(mu = 0.3, disc = 1, .cs = cases[[nm]])
      a <- suppressWarnings(fam$lpdf(y, dp, list(), list(tau_raw = raw)))
      b <- suppressWarnings(as.numeric(fam$lpdf(
        methods::new(osa, x = as.numeric(y), keep = matrix(1, 1, 1)), dp,
        list(), list(tau_raw = raw))))
      # and the OSA on the tape, in mu
      tp <- RTMB::MakeTape(function(m) {
        fam$lpdf(methods::new(osa, x = as.numeric(y), keep = matrix(1, 1, 1)),
                 list(mu = m, disc = 1, .cs = cases[[nm]]), list(),
                 list(tau_raw = raw))
      }, 0.3)
      cat(sprintf("%-5s %-7s y=%d data %s | osa %s | osa tape %s grad %s\n",
                  nm, lk, y, fmt(a), fmt(b), fmt(as.numeric(tp(0.3))),
                  fmt(as.numeric(tp$jacobian(0.3)))))
    }
  }
}
cat("DONE osa3\n")
