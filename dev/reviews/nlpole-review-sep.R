# Review of lane nlpole: sep_certificate_nl() on fits that HAVE a maximum
# (a proper prior on the separating coefficient, or a bound), and the
# linear certificate on the same data for contrast.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-sep.R
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
for (s in 1:3) {
  set.seed(800 + s)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
  # a proper prior on a: the penalized fit has a finite maximum
  pr <- c(prior(normal(0, 2), nlpar = "a"),
          prior(normal(-2, 1), nlpar = "b"))
  r <- tt(frm(f_ab, data = d, family = bernoulli(), prior = pr,
              start = list(beta = c(1, -2))))
  desc(sprintf("SEP prior %d", s), r)
  if (!iserr(r)) {
    eta <- r$estimates$beta[1] / (x + r$estimates$beta[2])
    cat(sprintf("   fitted p range %.4f %.4f | sign agree %d of %d\n",
                min(plogis(eta)), max(plogis(eta)),
                sum(sign(eta) == sign(d$y - 0.5)), nrow(d)))
    for (w in attr(r, "wt")) cat("   WARN:", substr(w, 1, 300), "\n")
    # is it a maximum of the penalized objective? refit from a nearby
    # start and from a = 3 * estimate
    r2 <- tt(frm(f_ab, data = d, family = bernoulli(), prior = pr,
                 start = list(beta = r$estimates$beta * c(3, 1))))
    cat(sprintf("   refit from 3a: penalized ll %.6f vs %.6f, beta %s\n",
                as.numeric(ns$logLik_penalized(r2)),
                as.numeric(ns$logLik_penalized(r)),
                paste(signif(r2$estimates$beta, 7), collapse = " ")))
  }
  # the linear analog with a prior: does the linear certificate warn?
  r3 <- tt(frm(bf(y ~ z), data = d, family = bernoulli(),
               prior = prior(normal(0, 2), class = "b")))
  desc(sprintf("SEP linear prior %d", s), r3)
  # bounded a (ub = 5): the fit is on the bound, no runaway
  pr2 <- c(prior(normal(0, 100), nlpar = "a", ub = 5),
           prior(normal(-2, 1), nlpar = "b"))
  r4 <- tt(frm(f_ab, data = d, family = bernoulli(), prior = pr2,
               start = list(beta = c(1, -2))))
  desc(sprintf("SEP bound %d", s), r4)
}
cat("DONE\n")
