# Lane startchk probe 6: the sin(b x) test model under starts = 1, from a
# start in the lower basin (b = 3) and at the maximum (b = 1), draws k 0..20.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
sin_data <- function(k = 0) {
  set.seed(31); n <- 200
  d <- data.frame(x = seq(0, 10, length.out = n))
  d$y <- sin(d$x) + stats::rnorm(n, 0, 0.3)
  d$y <- d$y * (1 + 2e-15 * k); d
}
sin_body <- bf(y ~ sin(b * x), b ~ 1, nl = TRUE)
for (b0 in c(3, 1, 5)) for (k in 0:20) {
  f <- suppressWarnings(suppressMessages(frm(sin_body, data = sin_data(k),
        start = list(beta = c("b_(Intercept)" = b0)), control = frmtmb_control(starts = 1))))
  e <- f$cert$evidence$starts
  cat(sprintf("b0 %g k %d moved %s reach %d refit %s level %s b %.4f\n", b0, k, e$moved, e$reach, e$refit, f$cert$level, fixef(f)[1]))
}
f0 <- frm(sin_body, data = sin_data(0), start = list(beta = c("b_(Intercept)" = 3)), control = frmtmb_control(starts = 0))
cat("cold:", frmtmb:::cert_starts_cold(f0, f0$obj), " units:", f0$par_units, "\n")
