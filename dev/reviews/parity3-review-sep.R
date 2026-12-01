# Review of lane parity3: coef() and ranef() on a fit that lost a fixed
# effect's standard error (complete separation on x), lane build. coef()'s
# x column reads the lost parameter on every level, so its Est.Error must
# be NaN with frmtmb_se_lost_prediction; the Intercept column must match
# fitted(scale = "linear") at x = 0.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, paste0("[", class(w)[1], "] ",
                          substr(conditionMessage(w), 1, 160)))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
set.seed(4)
d <- data.frame(g = factor(rep(1:10, each = 8)), x = rnorm(80))
d$z <- rnorm(80)
d$y <- as.integer(d$x + 0.3 * rnorm(10)[d$g] > 0)
f <- cap(frm(bf(y ~ x + z + (1 | g)), family = bernoulli(), data = d))
cat("fit warnings:", f$ws, sep = "\n  ")
cat("\nse_lost:", names(frmtmb:::sdr_of(f$v)$se_lost), "\n")
r <- cap(ranef(f$v))
cf <- cap(coef(f$v))
cat("ranef warnings:", r$ws, sep = "\n  ")
cat("\ncoef warnings:", cf$ws, sep = "\n  ")
a <- cf$v$g
cat("\ncoef NaN Est.Error by coefficient:",
    paste(dimnames(a)[[3]], apply(a[, "Est.Error", ], 2,
                                  function(v) sum(is.nan(v)))), "\n")
cat("ranef NaN Est.Error:", sum(is.nan(r$v$g[, "Est.Error", ])), "of",
    length(r$v$g[, "Est.Error", ]), "\n")
nd <- data.frame(x = 0, z = 0, g = factor(levels(d$g), levels(d$g)))
fv <- cap(fitted(f$v, newdata = nd, scale = "linear"))
cat("fitted at x = z = 0: NaN", sum(is.nan(fv$v[, "Est.Error"])),
    " ratio coef Intercept / fitted:", paste(format(range(
      a[, "Est.Error", "Intercept"] / fv$v[, "Est.Error"]), digits = 10),
      collapse = " to "), "\n")
nd$x <- 1
fv1 <- cap(fitted(f$v, newdata = nd, scale = "linear"))
cat("fitted at x = 1: NaN", sum(is.nan(fv1$v[, "Est.Error"])), "; warnings:",
    fv1$ws, "\n")
cat("fixef x Est.Error:", fixef(f$v)["x", "Est.Error"], "\n")
