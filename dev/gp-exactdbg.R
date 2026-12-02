# Lane gp, 4991: why the lane's certificate did not reach the standard
# errors of rep 3 seed 2 (dev/gp-exact.R). Prints the certificate, the
# joint directions, the fit-time analysis and cov_from_hessian() on it.
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(7700 + 10 * 3 + 2)
xs <- sort(runif(40, 0, 10)); u <- rnorm(40)
x <- rep(xs, each = 3); y <- rep(u, each = 3) + 0.3 * rnorm(120)
fit <- suppressMessages(frm(bf(y ~ gp(x)), data = data.frame(x = x, y = y),
                            family = gaussian()))
bk <- Filter(function(b) b$covstruct == "gp", fit$frame$re_blocks)[[1]]
cat("gate", ns$gp_exact_white_gate(bk, fit$estimates$theta[bk$theta_idx]), "\n")
cat("white", format(ns$gp_exact_white(fit, bk)), "\n")
print(ns$gp_white_dirs(fit, length(fit$opt$par)))
cat("se_edge_probed", ns$se_edge_probed(fit), "\n")
an <- fit$cache$se_analysis
cat("cache se_analysis tier", format(an$tier), "lost", format(an$lost), "\n")
cat("cache names:", paste(ls(fit$cache), collapse = " "), "\n")
h <- ns$fit_outer_hessian(fit)
a2 <- ns$cov_from_hessian(fit, h$H, h$E, exact = isTRUE(h$exact))
cat("cov_from_hessian tier", a2$tier, "lost", format(a2$lost), "\n")
print(sqrt(diag(a2$shown)))
