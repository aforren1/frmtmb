# The re_blocks fields an alias check reads, on two small fits.
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
set.seed(2)
n <- 300L
d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
d$g2 <- factor(paste0("h", d$g))
d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] + stats::rnorm(n, 0, 0.5)
fit <- suppressWarnings(frm(y ~ x + (1 + x | g) + (1 | g2), data = d))
for (bk in fit$frame$re_blocks) {
  cat("covstruct:", format(bk$covstruct), " dim:", bk$dim, " theta_idx:",
      bk$theta_idx, " n c_idx:", length(bk$c_idx), " head c_idx:",
      head(bk$c_idx), "\n")
  print(names(bk))
  for (cp in bk$components) {
    cat("  comp lp_key", cp$lp_key, "offset", cp$offset, "dim", cp$dim, "\n")
    print(names(cp))
  }
}
print(names(fit$frame$linpreds))
print(dim(fit$frame$linpreds[[1]]$Z))
print(fit$estimates$theta)
bk <- fit$frame$re_blocks[[1]]
print(frmtmb:::cs_entry(bk$covstruct)$vcov(fit$estimates$theta[bk$theta_idx], bk))
print(names(fit$obj$par))
