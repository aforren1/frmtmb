# Lane nlpole2: bernoulli Vm * xp / (K + xp) of test-fit-restart.R's
# mm_data(55): the default fit, its conditions, whether nl_limit_message()
# finds the ridge, and the fits from past the band (on 4 ulp draws of xp)
source("dev/nlpole2-common.R")
set.seed(55 * 1000 + 1)
n <- 300
d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                xq = round(runif(n, 0, 5), 3),
                xb = round(runif(n, 0, 3000), 1),
                g = factor(sample(1:15, n, TRUE)))
d$ug <- rnorm(15, 0, 0.4)[d$g]
lat <- 3 * d$xp / (1 + d$xp)
d$y <- rbinom(n, 1, plogis(lat - 2))
fm <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
for (k in 0:4) {
  dk <- d
  dk$xp <- dk$xp * (1 + 2e-15 * k)
  r <- tt(frm(fm, family = bernoulli(), data = dk))
  lim <- if (iserr(r)) NA else !is.null(ns$nl_limit_message(r))
  cat(sprintf("MM55 k %d | ll %.6f code %s Vm %.4g K %.4g | warn %s msg %s | limit %s\n",
              k, llv(r), r$opt$convergence, r$estimates$beta[1],
              r$estimates$beta[2], wsum(r), msum(r), lim))
}
for (st in list(c(0, -7.44), c(0, 2.31))) {
  q <- tt(frm(fm, family = bernoulli(), data = d, start = list(beta = st),
              control = frmtmb_control(nl_starts = FALSE)))
  cat(sprintf("FROM %s | ll %.6f Vm %.4g K %.4g warn %s\n",
              paste(st, collapse = ","), llv(q), q$estimates$beta[1],
              q$estimates$beta[2], wsum(q)))
}
# the fit with nl_starts off on each rounding, and the after arm's texts
for (k in 0:4) {
  dk <- d
  dk$xp <- dk$xp * (1 + 2e-15 * k)
  r <- tt(frm(fm, family = bernoulli(), data = dk,
              control = frmtmb_control(nl_starts = FALSE)))
  cat(sprintf("OFF k %d | ll %.6f Vm %.4g K %.4g warn %s | limit %s\n", k,
              llv(r), r$estimates$beta[1], r$estimates$beta[2], wsum(r),
              !is.null(ns$nl_limit_message(r))))
}
dk <- d
dk$xp <- dk$xp * (1 + 2e-15)
r <- tt(frm(fm, family = bernoulli(), data = dk))
for (m in c(attr(r, "m"), attr(r, "w"))) cat("TEXT", substr(m, 1, 400), "\n")
