# Lane slopecenter: the guard's condition absent for se_cor_inner_centered().
# A calendar year whose slope is proportional to the intercept in the
# centered coordinates (a true correlation of 1 there), so the
# correlation is at its limit in both parameterizations: the boundary
# message must stay. Seeds 1 to 5, both libraries.
# Usage: Rscript dev/slopecenter-bnd.R <before|after>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
for (seed in 1:5) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  d <- data.frame(g = g, x = 2000 + 3 * z,
                  y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z +
                    stats::rnorm(300))
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  cond <- function(expr) {
    out <- character(0)
    v <- withCallingHandlers(expr, warning = function(x) {
      out <<- c(out, paste("W", substr(conditionMessage(x), 1, 60)))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      out <<- c(out, paste("M", class(m)[1], substr(conditionMessage(m), 1, 60)))
      invokeRestart("muffleMessage")
    })
    list(v = v, c = out)
  }
  fd <- cond(frm(y ~ 1 + (1 + x | g), data = d))
  fz <- cond(frm(y ~ 1 + (1 + x | g), data = dz))
  th <- fd$v$opt$par[names(fd$v$opt$par) == "theta"]
  cat(sprintf("seed %d ll D %.6f Z %.6f t_raw %.4g lost %s\n", seed,
              as.numeric(logLik(fd$v)), as.numeric(logLik(fz$v)), th[3],
              paste(ns$sdr_of(fd$v)$se_lost, collapse = ",")))
  cat("  D:", paste(fd$c, collapse = " | "), "\n")
  cat("  Z:", paste(fz$c, collapse = " | "), "\n")
}
