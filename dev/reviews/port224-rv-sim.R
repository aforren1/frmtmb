# Reviewer probe (port224): sim_trunc_inverse() draws, response_mean(),
# frm() refusal text, mixture trunc on newdata, and fractional cens bounds
# that newdata can still carry to the count CDF slots. Lane build. Seed 11.
.libPaths(c("C:/Users/adf44/source/r/wt-port224-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
show <- function(...) cat(..., "\n")
tc <- function(expr) tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
pmf <- function(fam, k, dp, av) {
  exp(as.numeric(frmtmb::row_lpdf(fam, k, k, dp, av, NULL, exact = TRUE)))
}
fams <- list(
  poisson = list(dp = list(mu = 3)),
  negbinomial = list(dp = list(mu = 3, shape = 2)),
  binomial = list(dp = list(mu = 0.3), av = list(trials = 12)),
  discrete_weibull = list(dp = list(mu = 0.8, shape = 1.2)),
  com_poisson = list(dp = list(mu = 3, shape = 1.4)),
  hurdle_poisson = list(dp = list(mu = 3, hu = 0.2)),
  zero_inflated_negbinomial = list(dp = list(mu = 3, shape = 2, zi = 0.2)),
  beta_binomial = list(dp = list(mu = 0.3, phi = 5), av = list(trials = 12))
)
set.seed(11)
N <- 20000
show("== sim_trunc_inverse at fractional bounds, N =", N, "seed 11")
for (nm in names(fams)) {
  f <- fams[[nm]]; fam <- frmtmb::brmsfamily(nm); av0 <- f$av %||% list()
  for (bd in list(c(2.5, 6.5), c(1.999999, 5.000001), c(2, 6), c(0.5, 3.7))) {
    lb <- bd[1]; ub <- bd[2]
    dp <- lapply(f$dp, function(v) rep(v, N))
    av <- c(lapply(av0, function(v) rep(v, N)),
            list(trunc_lb = rep(lb, N), trunc_ub = rep(ub, N)))
    y <- tc(frmtmb:::sim_trunc_inverse(fam, dp, av, N, seq_len(N),
                                        rep(lb, N), rep(ub, N)))
    if (is.character(y)) { show(nm, lb, ub, y); next }
    ks <- ceiling(lb):floor(ub)
    p <- sapply(ks, function(k) pmf(fam, k, f$dp, av0))
    p <- p / sum(p)
    obs <- tabulate(match(y, ks), length(ks))
    outside <- sum(!(y %in% ks))
    chi <- sum((obs - N * p)^2 / (N * p))
    show(sprintf("%-26s [%s, %s] support %s: outside %d, chisq %.2f on %d df (p %.3f)",
                 nm, format(lb), format(ub), paste(range(ks), collapse = ":"),
                 outside, chi, length(ks) - 1,
                 pchisq(chi, length(ks) - 1, lower.tail = FALSE)))
  }
}

show("== sim_response() forced to the inverse fallback: mean 20, trunc [0.5, 3.7]")
fam <- frmtmb::brmsfamily("poisson")
y <- frmtmb:::sim_response(fam, list(mu = rep(20, 5000)),
                           list(trunc_lb = rep(0.5, 5000), trunc_ub = rep(3.7, 5000)),
                           5000)
print(table(y))
p <- dpois(1:3, 20); print(round(p / sum(p), 4))

show("== response_mean() at fractional bounds vs direct sum over ceiling(lb):floor(ub)")
for (nm in names(fams)) {
  f <- fams[[nm]]; fam <- frmtmb::brmsfamily(nm); av0 <- f$av %||% list()
  for (bd in list(c(2.5, 6.5), c(1.999999, 6.999999), c(2.5, Inf), c(-Inf, 4.2))) {
    av <- c(av0, list(trunc_lb = bd[1], trunc_ub = bd[2]))
    m <- tc(as.numeric(frmtmb::response_mean(fam, f$dp, av)))
    top <- if (is.finite(bd[2])) floor(bd[2]) else 400
    if (!is.null(av0$trials)) top <- min(top, av0$trials)
    ks <- max(0, ceiling(bd[1])):top
    p <- sapply(ks, function(k) pmf(fam, k, f$dp, av0))
    ref <- sum(ks * p) / sum(p)
    show(sprintf("%-26s [%s, %s] frmtmb %s  direct %.12g", nm, format(bd[1]),
                 format(bd[2]), if (is.numeric(m)) sprintf("%.12g", m) else m, ref))
  }
}

show("== frm() refusal of a fractional trunc bound")
set.seed(3)
d <- data.frame(y = rpois(80, 4) + 3)
show(tc(frm(y | trunc(lb = 2.5) ~ 1, family = poisson(), data = d)))
show(tc(frm(y | trunc(ub = 30.5) ~ 1, family = poisson(), data = d)))
show(tc(frm(y | trunc(lb = 1.999999) ~ 1, family = poisson(), data = d)))

show("== mixture of two poissons under trunc(lb = lb) on newdata")
set.seed(4)
dm <- data.frame(y = c(rpois(150, 2), rpois(150, 9)))
dm <- dm[dm$y >= 1, , drop = FALSE]; dm$lb <- 1
fm <- tc(frm(y | trunc(lb = lb) ~ 1, family = mixture(poisson(), poisson()), data = dm))
if (inherits(fm, "frmtmb_fit")) {
  for (lb in c(1, 1.5, 2, 1.999999)) {
    nd <- data.frame(lb = lb)
    show("lb", lb, "fitted", tc(as.numeric(fitted(fm, newdata = nd)[, 1])),
         "density q=3", tc(as.numeric(predict(fm, newdata = nd, output = "density",
                                              q = 3, summary = FALSE, ndraws = 1))))
  }
} else show(fm)

show("== hurdle_poisson fit, fitted() on newdata lb 2.5 vs 3")
set.seed(5)
dh <- data.frame(y = rpois(300, 4)); dh <- dh[dh$y >= 2 & dh$y <= 9, , drop = FALSE]
dh$lb <- 2
fh <- tc(frm(y | trunc(lb = lb, ub = 9) ~ 1, family = hurdle_poisson(), data = dh))
if (inherits(fh, "frmtmb_fit")) {
  for (lb in c(2, 2.5, 3)) show("lb", lb, tc(as.numeric(fitted(fh, newdata = data.frame(lb = lb))[, 1])))
} else show(fh)

show("== fractional cens bound and response from newdata on a count fit")
set.seed(6)
dc <- data.frame(y = rpois(120, 4), cc = "none", y2 = NA_real_)
dc$cc[1:20] <- "interval"; dc$y2[1:20] <- dc$y[1:20] + 2
dc$cc[21:30] <- "right"
fc <- frm(y | cens(cc, y2) ~ 1, family = poisson(), data = dc)
lam <- exp(fixef(fc)[1, 1])
show("lambda", format(lam, digits = 12))
fam <- frmtmb::brmsfamily("poisson")
for (y2 in c(5, 5.5, 5.999999)) {
  v <- as.numeric(frmtmb::row_lpdf(fam, 3, 3, list(mu = lam),
                   list(cens = 2, cens_y2 = y2), NULL, exact = TRUE))
  show(sprintf("row_lpdf interval (3, %s]: %.10f  floor reading %.10f", format(y2), v,
               log(ppois(floor(y2), lam) - ppois(3, lam))))
}
for (y in c(3, 3.5)) {
  v <- as.numeric(frmtmb::row_lpdf(fam, y, y, list(mu = lam), list(cens = 1), NULL,
                                   exact = TRUE))
  show(sprintf("row_lpdf right at %s: %.10f  floor reading %.10f", format(y), v,
               ppois(floor(y), lam, lower.tail = FALSE, log.p = TRUE)))
}
if (requireNamespace("frmtmb.sample", quietly = TRUE)) {
  suppressMessages(library(frmtmb.sample))
  dr <- tc(frm_sample(fc, chains = 1, iter = 300, refresh = 0, seed = 2))
  if (!is.character(dr)) {
    nd <- data.frame(y = c(3, 3, 3), cc = c("interval", "interval", "right"),
                     y2 = c(5, 5.5, NA))
    ll <- tc(log_lik(dr, newdata = nd))
    if (is.matrix(ll)) {
      show("log_lik(draws, newdata) interval y2 = 5, 5.5, right at 3 (draw 1):",
           paste(format(ll[1, ], digits = 10), collapse = " "))
      show("identical col 1 and 2 (y2 = 5 vs 5.5)?", isTRUE(all.equal(ll[, 1], ll[, 2])))
    } else show("log_lik newdata:", ll)
    nd2 <- data.frame(y = c(3.5, 3), cc = c("right", "right"), y2 = NA)
    ll2 <- tc(log_lik(dr, newdata = nd2))
    if (is.matrix(ll2)) show("right at 3.5 vs 3 (draw 1):", paste(format(ll2[1, ], digits = 10), collapse = " "))
    else show("log_lik newdata right 3.5:", ll2)
  } else show(dr)
}
show("done")
