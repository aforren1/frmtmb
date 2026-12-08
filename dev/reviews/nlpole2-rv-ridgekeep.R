# Reviewer of lane nlpole2: does nl_far_at_max() tell a maximum from a
# stop on the ridge? mm 55 bernoulli (test-fit-restart.R), rounding k 1:
# refits from points along the ridge beyond the band (K < -5, Vm on the
# linear limit's slope), each asked nl_far_at_max(), with its value
# against the default fit's and the objective's gradient and Hessian.
# Also the bounded design E: the constrained maximum's gradient by
# coefficient (KKT) and its warning text.
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
mm_data <- function(seed, family) {
  set.seed(seed * 1000 + 1)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                  w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                  xq = round(runif(n, 0, 5), 3),
                  xb = round(runif(n, 0, 3000), 1),
                  g = factor(sample(1:15, n, TRUE)))
  d$ug <- rnorm(15, 0, 0.4)[d$g]
  lat <- 3 * d$xp / (1 + d$xp)
  d$nt <- 10L
  d$y <- switch(family,
                bernoulli = rbinom(n, 1, plogis(lat - 2)),
                binomial = rbinom(n, 10, plogis(lat - 2)),
                gaussian = lat + rnorm(n, 0, 0.5))
  d
}
mb <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
ctl <- frmtmb_control(nl_starts = FALSE)
for (k in c(0, 1)) {
  d <- mm_data(55, "bernoulli")
  d$xp <- d$xp * (1 + 2e-15 * k)
  base <- tt(frm(mb, family = bernoulli(), data = d))
  cat(sprintf("BASE k %d | ll %.6f code %s Vm %.5g K %.5g | warn %s msg %s\n", k,
              llv(base), base$opt$convergence, base$estimates$beta[1],
              base$estimates$beta[2], wsum(base), msum(base)))
  # the linear limit's slope, from a far point of the ridge
  lin <- tt(frm(bf(y ~ 0 + xp), family = bernoulli(), data = d))
  sl <- unname(lin$estimates$beta[1])
  cat(sprintf("LINEAR ll %.6f slope %.6g\n", llv(lin), sl))
  for (K0 in c(-8, -20, -50, -100, -229, -500, -1e3, -1e4, -1e5, -1e6, -1e8)) {
    q <- tt(frm(mb, family = bernoulli(), data = d, control = ctl,
                start = list(beta = c(sl * K0, K0))))
    if (iserr(q)) { cat("FROM", K0, "ERR", q$msg, "\n"); next }
    held <- list()
    fm <- ns$nl_far_at_max(list(fit = q, held = held))
    an <- ns$se_fit_analysis(q, force = TRUE)
    lost <- if (length(an$lost)) paste(paste0(names(an$lost), ":", an$lost), collapse = ",") else "-"
    cat(sprintf("FROM K0 %-8g | ll %.6f gain %+.6f code %s Vm %.5g K %.5g | far_at_max %s | lost %s | %s | warn %s\n",
                K0, llv(q), llv(q) - llv(base), q$opt$convergence,
                q$estimates$beta[1], q$estimates$beta[2], fm, lost, maxchk(q),
                wsum(q)))
    flush.console()
  }
}
# design E, seed 1: the constrained maximum from K -3
fc <- bf(y ~ c + Vm * x / (K + x), c + Vm + K ~ 1, nl = TRUE)
pr <- set_prior("", nlpar = "c", lb = 0)
for (s in integer(0)) {
  set.seed(s)
  d <- data.frame(x = runif(100, 0, 1))
  d$y <- -0.1 + 0.5 * d$x + rnorm(100, 0, 0.1)
  q <- tt(frm(fc, data = d, prior = pr, start = list(beta = c(0, -1, -3)), control = ctl))
  g <- as.numeric(q$obj$gr(q$opt$par))
  cat(sprintf("EBOUND s%d | ll %.6f code %s | par %s | grad %s\n", s, llv(q),
              q$opt$convergence, paste(sprintf("%.5g", q$opt$par), collapse = ","),
              paste(sprintf("%.3g", g), collapse = ",")))
  for (w in attr(q, "w")) cat("   WARN", substr(w, 1, 300), "\n")
  # the free coefficients' Hessian at the bound
  H <- q$obj$he(q$opt$par)
  ev <- eigen(H[-1, -1], symmetric = TRUE, only.values = TRUE)$values
  cat(sprintf("   free Hessian eig %s\n", paste(sprintf("%.4g", ev), collapse = ",")))
  base <- tt(frm(fc, data = d, prior = pr))
  cat(sprintf("   DEFAULT ll %.6f code %s beta %s warn %s\n", llv(base), base$opt$convergence,
              paste(sprintf("%.4g", base$estimates$beta), collapse = ","), wsum(base)))
  for (w in attr(base, "w")) cat("   DWARN", substr(w, 1, 300), "\n")
}
cat("DONE\n")
