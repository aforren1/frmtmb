# Lane quadanchor, fix round 3: accuracy of each form of pnorm_log_tape()
# (dev/quadanchor-dens-forms.R; "asis" is the installed one) against
# RTMB's pnorm(log.p = TRUE) inside [-1000, 1000] (value, first and
# second derivative bitwise) and against R's pnorm and the Mills ratio
# outside, plus the finite-gradient cases of item 5285.
#   Rscript dev/quadanchor-pnorm4.R <variant...>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
forms <- list(asis = get("pnorm_log_tape", asNamespace("frmtmb")))
source("dev/quadanchor-dens-forms.R", local = TRUE)
P <- RTMB::MakeTape(function(w) RTMB::pnorm(w, log.p = TRUE), 0)
PG <- P$jacfun()
PH <- PG$jacfun()
mills <- function(w) {
  x <- 1 / w^2
  -w / (1 - x + 3 * x^2 - 15 * x^3 + 105 * x^4 - 945 * x^5)
}
set.seed(7)
ws <- c(stats::runif(8000, -1000, 1000), stats::rnorm(4000, 0, 5),
        -1000, 1000, 0, -1e-300, 1e-300, 999.9999999, -999.9999999)
pv <- vapply(ws, P, 0)
pd <- vapply(ws, PG, 0)
ph <- vapply(ws[1:2000], PH, 0)
lgrid <- -10^seq(log10(1000.5), 150, length.out = 3000)
for (v in a) {
  fn <- forms[[v]]
  F <- RTMB::MakeTape(function(w) fn(w), 0)
  G <- F$jacfun()
  H <- G$jacfun()
  nl <- length(utils::capture.output(F$print()))
  fv <- vapply(ws, F, 0)
  fd <- vapply(ws, G, 0)
  fh <- vapply(ws[1:2000], H, 0)
  cat(sprintf(paste0("FORM %-10s tape-lines %d | inside %d points: value",
                     " identical %d, d1 %d, d2 %d of 2000\n"),
              v, nl, length(ws), sum(fv == pv | (fv == 0 & pv == 0)),
              sum(fd == pd), sum(fh == ph)))
  lv <- vapply(lgrid, F, 0)
  ld <- vapply(lgrid, G, 0)
  rv <- stats::pnorm(lgrid, log.p = TRUE)
  ev <- abs(lv / rv - 1)
  ed <- abs(ld / mills(lgrid) - 1)
  ok <- is.finite(rv) & rv > -Inf
  cat(sprintf(paste0("  lower, 3000 points -1000.5 to -1e150: value rel err",
                     " max %.2e (abs at -1e4 %.2e, at -1e6 %.2e); d1 rel err",
                     " max %.2e; d1 finite %d\n"),
              max(ev[ok]), abs(F(-1e4) - stats::pnorm(-1e4, log.p = TRUE)),
              abs(F(-1e6) - stats::pnorm(-1e6, log.p = TRUE)), max(ed),
              sum(is.finite(ld))))
  for (w in -c(1000.5, 1001, 1100, 2000, 1e4, 1e5, 1e6, 1e9, 1e12)) {
    cat(sprintf("  w %-9g value rel %.2e abs %.2e d1 rel %.2e\n", w,
                abs(F(w) / stats::pnorm(w, log.p = TRUE) - 1),
                abs(F(w) - stats::pnorm(w, log.p = TRUE)),
                abs(G(w) / mills(w) - 1)))
  }
  up <- c(1000.5, 1001, 1e5, 1e16, 4.5e18, 1e19, 1e100, 1e200, 1e300)
  cat("  upper value:", paste(format(vapply(up, F, 0)), collapse = " "),
      "\n  upper d1:", paste(format(vapply(up, G, 0)), collapse = " "), "\n")
  cat("  at -1e160:", format(F(-1e160)), " d1", format(G(-1e160)), "\n")
  # item 5285's rows: the density's gradient in (mu, log sigma, alpha)
  for (cs in list(c(-3162.2776601683795, 3e7), c(-3.1622776601683795e11, 2),
                  c(-1e5, 1e6), c(3e3, 1e7))) {
    u <- cs[1]
    p0 <- c(0, 0, cs[2])
    tp <- RTMB::MakeTape(function(p) {
      alpha <- p[3]
      delta <- alpha / sqrt(1 + alpha^2)
      omega <- exp(p[2]) / sqrt(1 - (2 * delta^2) / pi)
      xi <- p[1] + u - omega * delta * sqrt(2 / pi)
      z <- (0.3 - xi) / omega
      RTMB::dnorm(z, log = TRUE) + (log(2) - log(omega) + fn(alpha * z))
    }, p0)
    g <- as.numeric(tp$jacobian(p0))
    cat(sprintf("  row u %.3e alpha %.0e: value %s grad %s\n", u, cs[2],
                format(tp(p0), digits = 8),
                paste(format(g, digits = 4), collapse = " ")))
  }
}
cat("END\n")
