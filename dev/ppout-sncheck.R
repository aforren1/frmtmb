# Lane ppout: which skew-normal lower tail is right far out, frmtmb's
# skew_normal_cdf_log() or brms's pskew_normal(), against integrate().
# Both take brms's mean parameterization (mu, sigma, alpha).
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: brms", as.character(packageVersion("brms")), "\n")
for (al in c(2, 5)) {
  dp <- brms:::cp2dp(0, 1, al)
  for (x in c(-3, -5, -7)) {
    z <- (x - dp$xi) / dp$omega
    f <- function(t) 2 * dnorm(t) * pnorm(al * t)
    ref <- integrate(f, -Inf, z, rel.tol = 1e-13)$value
    fr <- exp(frmtmb:::skew_normal_cdf_log(x, 0, 1, al)$lF)
    br <- brms::pskew_normal(x, mu = 0, sigma = 1, alpha = al)
    cat(sprintf("alpha=%g x=%g integrate=%.10e frmtmb rel=%.2e brms rel=%.2e\n",
                al, x, ref, abs(fr - ref) / ref, abs(br - ref) / ref))
  }
}
