# Reviewer of lane gp, fix round 1: the new test "the profile start reaches
# the same maximum under sigma ~ s(z)" (test-gp-profile.R) failed on the
# fix-round driver (dev/gp-out/fix1-new-lane.txt: l1 34.4 < l0 35.9). Its
# two fits by hand, plus the reference from the field's theta alone with
# the smooth's sd at its default start, and from the sigma ~ z fit's theta.
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
set.seed(74000 + 1 * 31 + 40)
x <- sort(round(stats::runif(40, 0, 10), 4))
d <- data.frame(x = x, z = stats::rnorm(40), y = 2 * (x > 5) - 1 + 0.02 * stats::rnorm(40))
fo <- bf(y ~ gp(x), sigma ~ s(z, k = 5))
q <- function(expr) suppressWarnings(suppressMessages(expr))
fit <- q(frm(fo, data = d, family = gaussian()))
th <- fit$estimates$theta
gi <- Filter(function(b) identical(b$covstruct, "gp"), fit$frame$re_blocks)[[1L]]$theta_idx
cat(sprintf("DEFAULT ll %.6f code %d theta %s\n", as.numeric(logLik(fit)),
            fit$opt$convergence, paste(signif(th, 5), collapse = ",")))
th2 <- th; th2[gi] <- c(log(0.7552), log(0.7996))
r1 <- q(frm(fo, data = d, family = gaussian(), start = list(theta = th2)))
cat(sprintf("TESTREF ll %.6f code %d theta %s\n", as.numeric(logLik(r1)), r1$opt$convergence,
            paste(signif(r1$estimates$theta, 5), collapse = ",")))
cat("DONE\n")
