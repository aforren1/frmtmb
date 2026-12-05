# Lane ordinal, round of 2026-12-03: the taped derivative of probit's
# log-odds far out, piece by piece (lane build).
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
ns <- asNamespace("frmtmb")
q <- ns$frmtmb_links$probit$logit_eta
tg <- function(lab, f, x) {
  tp <- MakeTape(f, x)
  cat(sprintf("%-28s x %-8g value %-22.17g grad %.17g\n", lab, x, tp(x),
              as.vector(tp$jacobian(x))))
}
for (x in c(-1e16, -1e8, -1e4, -2000, 2000, 1e4, 1e8, 1e16)) {
  tg("probit q", q, x)
  tg("a * a", function(a) a * a, x)
  tg("-0.5 * a * a", function(a) -0.5 * a * a, x)
  tg("abs", function(a) abs(a), x)
}
