# Lane aldglobal2, fix round (review HIGH 2, MEDIUM 3): the review's
# skewed table at the default work cap. The review's generator
# (dev/reviews/aldglobal2-rv-capfreq.R): 200 rows, y = 1 + x / 2 + e,
# quantile ~ z, seed 70000 + 100 c + s, e gaussian, exponential,
# log-normal, t(3), gaussian with one z at 50, chi-square(3).
#   Rscript dev/aldglobal2-skewtab.R <base|lane> <classes> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
classes <- strsplit(a[2], ",")[[1]]
seeds <- eval(parse(text = a[3]))
source("dev/rel088-kt/aldglobal2-aldglobal2-common.R")
n <- 200
cls_all <- c("gauss", "exp", "lnorm", "t3", "zout", "chisq")
for (cl in classes) for (s in seeds) {
  set.seed(70000 + 100 * match(cl, cls_all) + s)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  e <- switch(cl, gauss = rnorm(n), exp = rexp(n), lnorm = exp(rnorm(n)),
              t3 = rt(n, 3), zout = rnorm(n), chisq = rchisq(n, 3))
  if (cl == "zout") d$z[n] <- 50
  d$y <- 1 + 0.5 * d$x + e
  t0 <- proc.time()
  r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))
  tt <- (proc.time() - t0)[["elapsed"]]
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("SKEW %s %-5s %d ERROR %s\n", lib_arg, cl, s,
                conditionMessage(f)))
    next
  }
  ce <- f$opt$ald_cert
  why <- ce$local %||% ""
  kind <- if (isTRUE(ce$global)) "global" else
    if (grepl("no maximum", why, fixed = TRUE)) "nomax" else
      if (grepl("work cap", why, fixed = TRUE)) "capped" else
        if (nzchar(why)) "local" else "unproved"
  cat(sprintf(paste0("SKEW %s %-5s %d | ll %.10f | code %d | %-8s | ",
                     "evals %s | %.2f s | %s\n"),
              lib_arg, cl, s, as.numeric(logLik(f)), f$opt$convergence, kind,
              ce$search$evals %||% NA, tt,
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
}
cat("DONE\n")
