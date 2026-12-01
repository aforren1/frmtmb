# Lane parity3, fix round 3: where coef() spends its time on a whitened
# REML fit below joint_root_limit() (the T1 case), on a fresh fit:
# sdr_of(), joint_precision(), then coef(), each timed in turn.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
L <- as.integer(Sys.getenv("P3_LEVELS", "3990"))
set.seed(7)
g <- factor(rep(seq_len(L), each = 3L))
x <- runif(3 * L, 0, 10)
dd <- data.frame(y = 1 + 0.3 * x + rnorm(L, 0, 0.7)[g] + rnorm(3 * L), x, g)
fit <- suppressWarnings(suppressMessages(
  frm(y ~ poly(x, 7, raw = TRUE) + (1 | g), data = dd, REML = TRUE)))
tm <- function(label, e) {
  t <- system.time(v <- e)[["elapsed"]]
  cat(sprintf("%-28s %7.2f s\n", label, t))
  invisible(v)
}
sdr <- tm("sdr_of()", frmtmb:::sdr_of(fit))
cat("sdr has jointPrecision:", !is.null(sdr$jointPrecision),
    " joint_root:", !is.null(sdr$joint_root), "\n")
Q <- tm("joint_precision()", frmtmb:::joint_precision(fit))
tm("ranef()", ranef(fit))
Rprof(tmp <- tempfile(), interval = 0.02)
tm("coef()", coef(fit))
Rprof(NULL)
s <- summaryRprof(tmp)$by.total
print(head(s[, c("total.time", "self.time")], 25))
