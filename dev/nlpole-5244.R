# Lane nlpole: items 5244 and 5250, cases built for each.
#   EXPB  5244: a / (exp(b) - x), a denominator affine in exp(b), not in
#         b: walls at b = log(x_i). y = 1 / (2 - x) + N(0, 0.2) on 400 rows
#         of U(0.05, 4) with no rows within 0.3 of 2 (a hole), and with
#         every row (dense); seeds 1 to 3. The default fit against the
#         exact maximum over the pole's place (gaussian, a and sigma out).
#   PAST  5250: the 0.83.0 starts past a band keep the body's other
#         coefficients at the fit. Binomial Vm * xp / (K + xp), the review's
#         fresh rows (dev/nlstop2-fresh.R generator), where the fit is held
#         by the band; the default fit against fits from beyond the band
#         with Vm at 0 (the default start) and at the fit.
#   NLPOLE_ARM=before|after Rscript dev/nlpole-5244.R [sections]
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else c("expb", "past")
source("dev/nlpole-common.R")
# max over c < 0 of the profile of a' / (x + c), c = -exp(b)
glob_neg <- function(x, y) {
  w <- sort(unique(-x))
  iv <- rbind(cbind(w[-length(w)], w[-1L]), c(w[1] - 1e3 * diff(range(w)),
                                               w[1]),
              c(w[length(w)], 0))
  best <- c(-Inf, NA)
  for (i in seq_len(nrow(iv))) {
    o <- optimize(function(cc) prof1(x, y, cc), iv[i, ], maximum = TRUE,
                  tol = 1e-12)
    if (is.finite(o$objective) && o$objective > best[1]) {
      best <- c(o$objective, o$maximum)
    }
  }
  best
}
if ("expb" %in% secs) {
  fe <- bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE)
  for (hole in c(0.3, 0)) for (s in 1:3) {
    set.seed(s)
    x <- runif(400, 0.05, 4)
    x <- x[abs(x - 2) > hole]
    d <- data.frame(x = x, y = 1 / (2 - x) + rnorm(length(x), 0, 0.2))
    g <- glob_neg(d$x, d$y)
    r <- tt(frm(fe, data = d))
    q <- tt(frm(fe, data = d, start = list(beta = c(1, log(2))),
                control = frmtmb_control(nl_starts = FALSE)))
    cat(sprintf(paste0("EXPB hole %.1f seed %d | default ll %.6f code %s b ",
                       "%.5f warn %s msg %s | from log 2 %.6f | GLOB %.6f ",
                       "at b %.5f | short %.3f\n"),
                hole, s, llv(r), if (iserr(r)) NA else r$opt$convergence,
                if (iserr(r)) NA else r$estimates$beta[2], wsum(r), msum(r),
                llv(q), g[1], log(-g[2]), g[1] - llv(r)))
  }
}
if ("past" %in% secs) {
  # binomial Vm * xp / (K + xp), xp in 0.1 to 5, truth K -6 (the pole
  # beyond the data), Vm at a large value on the default fit's ridge
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (s in 1:20) {
    set.seed(9000 + s)
    xp <- runif(200, 0.1, 5)
    d <- data.frame(xp = xp, nt = 10L)
    d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
    r <- tt(frm(fm, family = binomial(), data = d))
    ests <- if (iserr(r)) c(NA, NA) else r$estimates$beta
    best <- -Inf
    for (st in list(c(0, -7.5), c(-0.5, -7.5), c(ests[1], -7.5),
                    c(0, -6), c(-1, -10))) {
      if (anyNA(st)) next
      q <- tt(frm(fm, family = binomial(), data = d,
                  start = list(beta = st),
                  control = frmtmb_control(nl_starts = FALSE)))
      best <- max(best, llv(q), na.rm = TRUE)
    }
    cat(sprintf(paste0("PAST seed %d | default ll %.6f Vm %.4g K %.4g warn ",
                       "%s msg %s | best start %.6f | short %.3f\n"), s,
                llv(r), ests[1], ests[2], wsum(r), msum(r), best,
                best - llv(r)))
  }
}
cat("DONE\n")
