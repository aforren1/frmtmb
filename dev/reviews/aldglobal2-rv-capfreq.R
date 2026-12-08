# Reviewer of lane aldglobal2: how often does the quantile model's search
# need more than a given number of linear programs, by data class? The
# cap is set to `lps` linear programs at 200 rows; a capped fit reports
# its LP count as the cap. Classes (200 rows, y ~ x, quantile ~ z):
# gauss (N(0, 1) errors), exp (rexp(1) errors), lnorm (exp(N(0, 1))
# errors), t3, zout (gaussian errors, one z at 50), chisq (chisq(3)).
#   Rscript dev/reviews/aldglobal2-rv-capfreq.R <classes> <seeds> <lps>
a <- commandArgs(TRUE)
lib_arg <- "lane"
classes <- strsplit(a[1], ",")[[1]]
seeds <- eval(parse(text = a[2]))
lps <- as.numeric(a[3])
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
n <- 200
options(frmtmb.ald_scale_work = lps * n)
for (cl in classes) {
  res <- NULL
  for (s in seeds) {
    set.seed(70000 + 100 * match(cl, c("gauss", "exp", "lnorm", "t3", "zout", "chisq")) + s)
    d <- data.frame(x = rnorm(n), z = rnorm(n))
    e <- switch(cl, gauss = rnorm(n), exp = rexp(n), lnorm = exp(rnorm(n)),
                t3 = rt(n, 3), zout = rnorm(n), chisq = rchisq(n, 3))
    if (cl == "zout") d$z[n] <- 50
    d$y <- 1 + 0.5 * d$x + e
    t0 <- proc.time()
    r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))
    tt <- (proc.time() - t0)[["elapsed"]]
    f <- r$v
    if (inherits(f, "error")) { cat("ERR", cl, s, conditionMessage(f), "\n"); next }
    ce <- f$opt$ald_cert
    capped <- grepl("work cap", ce$local %||% "")
    cat(sprintf("CAPF %s seed %d | evals %s | capped %s | global %s | code %d | %.1f s | q (%.3f, %.3f) | warn %s\n",
                cl, s, ce$search$evals %||% NA, capped, isTRUE(ce$global),
                f$opt$convergence, tt, f$opt$par[length(f$opt$par) - 1],
                f$opt$par[length(f$opt$par)],
                paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
    if (!capped && !isTRUE(ce$global)) cat("  local:", ce$local, "\n")
    res <- rbind(res, data.frame(ev = ce$search$evals %||% NA, capped = capped,
                                 global = isTRUE(ce$global), t = tt))
  }
  cat(sprintf("CAPSUM %s cap %g LPs: n %d | capped %d | global %d | evals of uncapped: median %s max %s | time median %.1f max %.1f\n",
              cl, lps, nrow(res), sum(res$capped), sum(res$global),
              median(res$ev[!res$capped]), max(c(-Inf, res$ev[!res$capped])),
              median(res$t), max(res$t)))
}
cat("DONE\n")
