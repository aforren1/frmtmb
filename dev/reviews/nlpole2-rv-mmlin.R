# Reviewer of lane nlpole2: the 16 fn_mmlin rows (start at the truth) that
# now warn frmtmb_nl_pole. For each: the escape's kept run (value, code,
# gradient, Hessian), the default fit, and the exact profile maximum over
# K beyond the band and on the band's other side.
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
rows <- list(c(50, 2), c(50, 3), c(50, 5), c(50, 8), c(50, 9),
             c(200, 1), c(200, 3), c(200, 4), c(200, 6), c(200, 7),
             c(200, 8), c(200, 9), c(200, 10),
             c(1000, 3), c(1000, 7), c(1000, 8))
fm <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
# gaussian profile log-likelihood at K, Vm and sigma out in closed form
prof <- function(K, x, y) {
  z <- x / (K + x)
  a <- sum(y * z) / sum(z * z)
  rss <- sum((y - a * z)^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
}
lin <- function(x, y) {
  a <- sum(y * x) / sum(x * x)
  n <- length(y)
  -n / 2 * (log(2 * pi * sum((y - a * x)^2) / n) + 1)
}
kept <- NULL
if (arm == "after") {
  suppressMessages(trace("nl_pole_escape_on", where = ns, print = FALSE,
    exit = quote(kept <<- returnValue())))
  suppressMessages(trace("nl_pole_escape", where = ns, print = FALSE,
    exit = quote(if (!is.null(returnValue()$fit)) kept1 <<- returnValue())))
}
for (rw in rows) {
  n <- rw[1]; seed <- rw[2]
  set.seed(seed)
  d <- data.frame(x = runif(n, 0, 1))
  d$y <- 0.5 * d$x + rnorm(n, 0, 0.2)
  kept <- NULL; kept1 <- NULL
  r <- tt(frm(fm, data = d, start = list(beta = c(1, 1))))
  k1 <- kept1
  cat(sprintf("ROW n %d seed %d | START ll %.6f code %s K %.4g | warn %s\n",
              n, seed, llv(r), r$opt$convergence, r$estimates$beta[2], wsum(r)))
  if (!is.null(k1)) {
    f <- k1$fit
    cat(sprintf("   FARRUN kind %s ll1 %.6f code %s Vm %.6g K %.6g | %s\n",
                k1$where$kind, k1$ll1, f$opt$convergence,
                f$estimates$beta[1], f$estimates$beta[2], maxchk(f)))
  }
  kept <- NULL; kept1 <- NULL
  q <- tt(frm(fm, data = d))
  cat(sprintf("   DEFAULT ll %.6f code %s Vm %.6g K %.6g | warn %s msg %s | %s\n",
              llv(q), q$opt$convergence, q$estimates$beta[1],
              q$estimates$beta[2], wsum(q), msum(q), maxchk(q)))
  # the exact profile: beyond the band (K < -max x) and above it
  # (K > -min x, out to the linear limit)
  lo_w <- -max(d$x); hi_w <- -min(d$x)
  g1 <- lo_w - exp(seq(log(1e-6), log(1e6), length.out = 4000))
  v1 <- vapply(g1, prof, 0, x = d$x, y = d$y)
  i1 <- which.max(v1)
  o1 <- optimize(prof, sort(g1[pmax(1, i1 - 1):pmin(length(g1), i1 + 1)])[c(1, 3)],
                 x = d$x, y = d$y, maximum = TRUE, tol = 1e-12)
  g2 <- hi_w + exp(seq(log(1e-6), log(1e12), length.out = 4000))
  v2 <- vapply(g2, prof, 0, x = d$x, y = d$y)
  # local maxima of the beyond-side profile
  nloc <- sum(diff(sign(diff(v1))) < 0)
  cat(sprintf("   PROFILE beyond max %.6f at K %.6g (grid locmax %d) | above sup %.6f at K %.4g | linear %.6f\n",
              o1$objective, o1$maximum, nloc, max(v2), g2[which.max(v2)],
              lin(d$x, d$y)))
  flush.console()
}
cat("DONE\n")
