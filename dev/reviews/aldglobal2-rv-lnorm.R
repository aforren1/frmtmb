# Reviewer of lane aldglobal2: a quantile ~ z fit on log-normal errors
# (the capfreq generator, class lnorm, seed s) at the default work cap:
# time, LP count and the warning; then the profile toward quantile 0 by
# an independent LP (quantreg), to see whether the likelihood has a
# maximum at all.
#   Rscript dev/reviews/aldglobal2-rv-lnorm.R <base|lane> <class> <seed>
a <- commandArgs(TRUE)
lib_arg <- a[1]
cl <- a[2]
s <- as.integer(a[3])
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
n <- 200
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
ce <- f$opt$ald_cert
cat(sprintf("FIT %s %s seed %d | ll %.10f | code %d | global %s | evals %s | %.1f s | warn %s\n",
            lib_arg, cl, s, as.numeric(logLik(f)), f$opt$convergence, isTRUE(ce$global),
            ce$search$evals %||% NA, tt,
            paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
cat("  local:", ce$local %||% "", "\n")
for (w in unique(r$w)) cat("  WARNING:", w, "\n")
fe <- fixef(f, flatten = TRUE)
qn <- grep("quantile", names(fe), value = TRUE)
cat("  quantile coefs:", sprintf("%.6f", fe[qn]), "\n")
X <- cbind(1, d$x)
Smin <- function(p, q) {
  cc <- colSums((p - q) * X)
  M <- 1e6 * (1 + sum(abs(d$y)))
  b <- suppressWarnings(quantreg::rq.fit.br(rbind(X, cc), c(d$y, M),
                                            tau = 0.5)$coefficients)
  rr <- d$y - drop(X %*% b)
  sum(p * pmax(rr, 0) + q * pmax(-rr, 0))
}
prof <- function(ab) {
  e <- ab[1] + ab[2] * d$z
  S <- Smin(plogis(e), plogis(-e))
  sum(plogis(e, log.p = TRUE) + plogis(-e, log.p = TRUE)) - n * log(S / n) - n
}
bq <- fe[qn][2]
for (aa in c(-3, -5, -8, -12, -16, -20, -25)) {
  cat(sprintf("  PROFILE a %g b %.4f: %.8f (fit %+.4f)\n", aa, bq, prof(c(aa, bq)),
              prof(c(aa, bq)) - as.numeric(logLik(f))))
}
cat("DONE\n")
