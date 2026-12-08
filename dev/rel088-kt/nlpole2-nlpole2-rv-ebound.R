# Reviewer of lane nlpole2: the bounded design (c >= 0 by a prior, the
# maximum beyond the band with c on its bound), default fit on either arm.
source("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/nlpole2-nlpole2-rv-common.R")
fc <- bf(y ~ c + Vm * x / (K + x), c + Vm + K ~ 1, nl = TRUE)
pr <- set_prior("", nlpar = "c", lb = 0)
ctl <- frmtmb_control(nl_starts = FALSE)
for (s in 1:10) {
  set.seed(s)
  d <- data.frame(x = runif(100, 0, 1))
  d$y <- -0.1 + 0.5 * d$x + rnorm(100, 0, 0.1)
  q <- tt(frm(fc, data = d, prior = pr))
  r <- tt(frm(fc, data = d, prior = pr, start = list(beta = c(0, -1, -3)), control = ctl))
  cat(sprintf("EB s%d | default ll %.6f code %s K %.5g warn %s msg %s | from K -3 ll %.6f K %.5g | short %.3f\n",
              s, llv(q), q$opt$convergence, q$estimates$beta[3], wsum(q), msum(q),
              llv(r), r$estimates$beta[3], llv(r) - llv(q)))
}
cat("DONE\n")
