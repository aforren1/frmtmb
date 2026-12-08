# Review of lane compoisk: the sparsity of the random-effects Hessian
# and the cost of a model with many random-effect levels. One arm per
# process (RV_ARM = before | after); the driver alternates the arms.
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(707)
for (q in c(20, 150)) {
  n <- 150
  x <- rnorm(n)
  g <- factor(rep(seq_len(q), length.out = n))
  re <- rnorm(q, 0, 0.3)
  y <- draw(exp(1.5 + 0.3 * x + re[g]), 1.5)
  d <- data.frame(x, y, g)
  for (fn in c("com_poisson", "compois")) {
    fam <- if (fn == "compois") compois() else "com_poisson"
    f <- bf(y ~ x + (1 | g))
    ob <- frm(f, family = fam, data = d, dry_run = "objective")$obj
    p <- ob$par
    ob$fn(p)
    H <- ob$env$spHess(ob$env$last.par.best, random = TRUE)
    nnz <- length(H@x)
    tf <- el(for (i in 1:3) ob$fn(p * (1 + 1e-6 * i)))
    tg <- el(for (i in 1:3) ob$gr(p * (1 - 1e-6 * i)))
    fit <- NULL
    tfit <- el(fit <- frm(f, family = fam, data = d))
    cat(sprintf(paste0("q %3d %-11s: random Hessian %dx%d nnz %d | 3 fn %.2f s,",
                       " 3 gr %.2f s, fit %.2f s, logLik %.8f conv %s\n"),
                q, fn, nrow(H), ncol(H), nnz, tf, tg, tfit,
                as.numeric(logLik(fit)),
                paste(fit$opt$convergence, collapse = ",")))
  }
}
cat("RV2 DONE\n")
