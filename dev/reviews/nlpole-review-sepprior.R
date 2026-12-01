# Review of lane nlpole: separated bernoulli data, a / (x + b) with
# proper priors on a and b (the penalized fit has a maximum). Seeds 1 to
# 12, both arms; then from the end, is a = 1000 * estimate higher in the
# PENALIZED objective (the certificate's claim)?
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-sepprior.R
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
pr <- c(prior(normal(0, 2), nlpar = "a"), prior(normal(-2, 1), nlpar = "b"))
for (s in 1:12) {
  set.seed(800 + s)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2))
  r <- tt(frm(f_ab, data = d, family = bernoulli(), prior = pr,
              start = list(beta = c(1, -2))))
  if (iserr(r)) { cat("SP", s, "ERROR", r$msg, "\n"); next }
  se <- suppressWarnings(sqrt(diag(vcov(r))))
  p <- r$opt$par
  f0 <- r$obj$fn(p)
  q <- p; q[1] <- 2 * p[1]; f2 <- r$obj$fn(q)
  q[1] <- 1000 * p[1]; f1000 <- r$obj$fn(q)
  cat(sprintf(paste0("SP %d | pen ll %.6f code %s | a %.5g b %.6g | se %s |",
                     " w %s | pen obj at a, 2a, 1000a: %.4f %.4f %.4f\n"),
              s, -r$opt$objective, r$opt$convergence, r$estimates$beta[1],
              r$estimates$beta[2], paste(signif(se, 3), collapse = " "),
              cls(r, "w"), f0, f2, f1000))
}
cat("DONE\n")
