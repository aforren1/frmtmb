lib <- Sys.getenv("CERT_LIB", "C:/Users/adf44/source/r/wt-cert-lib")
.libPaths(c(if (nzchar(lib)) lib, "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cap <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) { w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x
      invokeRestart("muffleMessage") })
  show <- function(l) vapply(l, function(x) paste(class(x), collapse = ","), "")
  cat("  warnings:", if (length(w)) paste(show(w), collapse = " | ") else "none", "\n")
  cat("  messages:", if (length(m)) paste(show(m), collapse = " | ") else "none", "\n")
  if (inherits(v, "error")) cat("  ERROR:", paste(class(v), collapse = ","), conditionMessage(v), "\n")
  invisible(v)
}
set.seed(1)
d <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
d$y <- rnorm(80, 1 + d$x)
cat("== plain gaussian with a null group\n")
f1 <- cap(frm(y ~ x + (1 | g), data = d))
print(f1$cert)
cat("== the same under check_se = stop\n")
cap(frm(y ~ x + (1 | g), data = d, control = frmtmb_control(check_se = "stop")))
cat("== glm\n")
f2 <- cap(frm(y ~ x, data = d))
print(f2$cert)
print(summary(f2))
cat("== short: iter.max = 2\n")
f3 <- cap(frm(y ~ x + (1 | g), data = d,
              control = frmtmb_control(optCtrl = list(iter.max = 3, eval.max = 5))))
print(f3$cert)
cat("== separation\n")
set.seed(2)
ds <- data.frame(x = rnorm(60), z = rep(0:1, 30))
ds$y <- rbinom(60, 1, plogis(ds$x)); ds$y[ds$z == 1] <- 1
f4 <- cap(frm(y ~ x + z, data = ds, family = bernoulli()))
print(f4$cert)
diagnose(f4)
