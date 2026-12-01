# Review of lane parity3: coef() Est.Error under REML = TRUE against
# fitted(scale = "linear") at x = 0 per level (lane build), and the same
# on a by-split gr(g, by = f) and a REML fit with 3000 levels.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
chk <- function(label, fit, d) {
  cf <- coef(fit)$g
  re <- ranef(fit)$g
  nd <- data.frame(x = 0, g = factor(levels(d$g), levels(d$g)))
  fv <- fitted(fit, newdata = nd, scale = "linear")
  cat(sprintf("%-22s coef/fitted Est.Error %s; coef/ranef Est.Error %s\n",
              label, paste(format(range(cf[, "Est.Error", "Intercept"] /
                                          fv[, "Est.Error"]), digits = 10),
                           collapse = " to "),
              paste(format(range(cf[, "Est.Error", "Intercept"] /
                                   re[, "Est.Error", "Intercept"]),
                           digits = 4), collapse = " to ")))
}
for (L in c(20, 3000)) {
  set.seed(8)
  d <- data.frame(g = factor(rep(seq_len(L), each = 4)), x = rnorm(4 * L))
  d$y <- 1 + 0.5 * d$x + rnorm(L, 0, 0.8)[d$g] + rnorm(4 * L)
  f <- suppressWarnings(frm(bf(y ~ x + (1 | g)), family = gaussian(),
                            data = d, REML = TRUE))
  chk(paste("REML, levels", L), f, d)
}
