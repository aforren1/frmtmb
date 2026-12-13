# Lane cert: the class of each check_se = "stop" error of test-cert.R's
# fixtures, on one build.
#   Rscript dev/cert-stop.R <libs separated by ;>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
stop_ctl <- frmtmb_control(check_se = "stop")
show <- function(what, expr) {
  e <- tryCatch(expr, error = function(e) e)
  cat(what, ": ", if (inherits(e, "error")) paste(class(e), collapse = ",")
      else "no error", "\n", sep = "")
}
set.seed(1)
d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:8, 10)))
d$y <- stats::rnorm(80, 1 + d$x)
show("group sd at 0", frm(y ~ x + (1 | g), data = d, control = stop_ctl))
set.seed(2)
dn <- data.frame(x = stats::rnorm(200))
dn$y <- stats::rpois(200, exp(1 + 0.4 * dn$x))
show("negbinomial at its poisson limit",
     frm(y ~ x, family = negbinomial(), data = dn, control = stop_ctl))
set.seed(9603)
x <- sort(stats::runif(60, 0, 10))
K <- exp(-outer(x, x, "-")^2 / (2 * 0.7^2)) + diag(1e-8, 60)
dg <- data.frame(x = x, y = as.vector(t(chol(K)) %*% stats::rnorm(60)) +
                   0.3 * stats::rnorm(60))
show("approximate gp() at its white limit",
     frm(bf(y ~ gp(x, k = 10)), data = dg, family = gaussian(),
         control = stop_ctl))
set.seed(7700 + 10 * 3 + 2)
xs <- sort(stats::runif(40, 0, 10))
u <- stats::rnorm(40)
de <- data.frame(x = rep(xs, each = 3))
de$y <- rep(u, each = 3) + 0.3 * stats::rnorm(120)
show("exact gp() at its white limit",
     frm(bf(y ~ gp(x)), data = de, family = gaussian(), control = stop_ctl))
cat("done\n")
