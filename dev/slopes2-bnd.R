# Lane slopes2, item 5778 (dev/slopecenter-bnd.R of c5198119, with this
# round's libraries). A calendar year whose slope is proportional to the
# intercept in the centered coordinates (a true correlation of 1 there):
# the default against the twin on the standardized column, the
# conditions each says, the correlation parameter and what the SE check
# lost. Usage: Rscript dev/slopes2-bnd.R <lib|base> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "lib:", dirname(find.package("frmtmb")), "\n")
for (seed in eval(parse(text = a[2]))) {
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
      out <<- c(out, paste("W", class(x)[1], substr(conditionMessage(x), 1, 60)))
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
  cat(sprintf(paste("seed %d ll D - Z %.3e conv %d rb %s t_raw %.4g lost %s",
                    "| Z lost %s\n"), seed,
              as.numeric(logLik(fd$v)) - as.numeric(logLik(fz$v)),
              fd$v$opt$convergence, !is.null(fd$v$opt$prefit_point), th[3],
              paste(names(ns$sdr_of(fd$v)$se_lost), ns$sdr_of(fd$v)$se_lost,
                    collapse = ","),
              paste(names(ns$sdr_of(fz$v)$se_lost), ns$sdr_of(fz$v)$se_lost,
                    collapse = ",")))
  cat("  D:", paste(fd$c, collapse = " | "), "\n")
  cat("  Z:", paste(fz$c, collapse = " | "), "\n")
}
cat("END\n")
