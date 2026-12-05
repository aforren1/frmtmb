# Lane ordbeta, probe 2: frmtmb's ordbeta against brms 2.24.0's R-side
# dordbeta(), posterior_epred_ordbeta() and rordbeta(); fits, refusals
# and the fit-end warning. Seeds in the code. Output:
# dev/ordbeta-out/probe2.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
show <- function(label, expr) {
  cat("\n==", label, "\n")
  r <- withCallingHandlers(
    tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e))),
    warning = function(w) {
      cat("WARNING:", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    })
  print(r)
  invisible(r)
}

# 1. the density on doubles at random parameters, every mu link
set.seed(101)
n <- 2000
y <- c(rep(0, 300), rep(1, 300), runif(n - 600))
for (lkn in c("logit", "probit", "probit_approx", "cloglog", "cauchit")) {
  fam <- ordbeta(lkn)
  eta <- rnorm(n, 0, 1.5)
  mu <- fam$linkinv(eta)
  phi <- exp(rnorm(n, 1.5, 0.5))
  xi <- rnorm(n, -1.5, 1)
  kap <- exp(rnorm(n, 1, 0.5))
  dp <- list(mu = mu, phi = phi, xi = xi, kappa = kap)
  ours <- fam$lpdf(y, dp, list())
  ref <- brms::dordbeta(y, mu, phi, xi, kap, log = TRUE)
  cat(sprintf("lpdf %-13s max rel diff %.3g, max abs diff %.3g\n", lkn,
              rel(ours, ref), max(abs(ours - ref))))
  m_ours <- fam$post$mean_fn(dp, list())
  m_ref <- with(dp, {
    ml <- qlogis(mu)
    pr1 <- 1 - plogis(xi + kappa - ml)
    pc <- plogis(xi + kappa - ml) - plogis(xi - ml)
    pc * mu + pr1
  })
  cat(sprintf("mean %-13s max rel diff %.3g\n", lkn, rel(m_ours, m_ref)))
  qq <- c(-0.1, 0, 0.3, 0.7, 1, 1.2)
  for (q in qq) {
    F1 <- fam$cdf(rep(q, n), dp, list())
    F2 <- brms::pordbeta(rep(q, n), mu, phi, xi, kap)
    cat(sprintf("cdf  %-13s q=%4.1f max abs diff %.3g\n", lkn, q,
                max(abs(F1 - F2))))
  }
}
# far tails, where brms's difference of probabilities rounds to 0
dp <- list(mu = plogis(c(30, -30, 0)), phi = 5, xi = c(-2, -2, 40),
           kappa = 3)
show("tail: ours", ordbeta()$lpdf(c(0.5, 0.5, 0.5), dp, list()))
show("tail: brms", brms::dordbeta(c(0.5, 0.5, 0.5), dp$mu, 5, dp$xi, 3,
                                  log = TRUE))

# 2. sim against rordbeta at the same seed
dp <- list(mu = rep(c(0.3, 0.7), 500), phi = rep(6, 1000),
           xi = rep(-1.2, 1000), kappa = rep(2.5, 1000))
set.seed(7); s1 <- ordbeta()$sim(dp, list(), 1000)
set.seed(7); s2 <- brms::rordbeta(1000, dp$mu, dp$phi, dp$xi, dp$kappa)
cat("\nsim identical to rordbeta at seed 7:", identical(s1, s2),
    " share 0:", mean(s1 == 0), " share 1:", mean(s1 == 1), "\n")

# 3. a fit
set.seed(202)
N <- 600
G <- 30
dd <- data.frame(x = rnorm(N), g = factor(rep(seq_len(G), each = N / G)))
b <- rnorm(G, 0, 0.5)
eta <- 0.2 + 0.7 * dd$x + b[dd$g]
mu <- plogis(eta)
phi <- exp(1.8 + 0.4 * dd$x)
xi <- -2
kap <- 3.5
dd$y <- brms::rordbeta(N, mu, phi, xi, kap)
cat("\ndata: share 0", mean(dd$y == 0), "share 1", mean(dd$y == 1), "\n")
fit0 <- show("fixed fit", {
  f <- frm(bf(y ~ x, phi ~ x), family = ordbeta(), data = dd)
  print(summary(f))
  f
})
if (inherits(fit0, "frmtmb_fit")) {
  ll <- as.numeric(logLik(fit0))
  dpe <- frmtmb:::eval_dpars(fit0)[[1L]]
  ref <- sum(brms::dordbeta(dd$y, dpe$mu, dpe$phi, dpe$xi, dpe$kappa,
                            log = TRUE))
  cat(sprintf("logLik %.10f, brms dordbeta sum at the estimate %.10f\n",
              ll, ref))
  ep <- fitted(fit0)
  print(head(ep))
  cat("fitted vs brms epred formula max rel:",
      rel(as.numeric(ep[, 1]), with(dpe, {
        ml <- qlogis(mu)
        (plogis(xi + kappa - ml) - plogis(xi - ml)) * mu +
          1 - plogis(xi + kappa - ml)
      })), "\n")
  show("log_lik", {
    L <- log_lik(fit0)
    c(dim(L), sum(L[1, ]) - ref)
  })
}
fit1 <- show("RE fit", {
  f <- frm(bf(y ~ x + (1 | g), phi ~ x), family = ordbeta(), data = dd)
  print(summary(f))
  f
})
show("RE fit, kappa and xi with formulas", {
  f <- frm(bf(y ~ x + (1 | g), phi ~ x, xi ~ x, kappa ~ x),
           family = ordbeta(), data = dd)
  fixef(f)
})
show("probit link", fixef(frm(bf(y ~ x), family = ordbeta("probit"),
                              data = dd)))
show("identity kappa", fixef(frm(bf(y ~ x), family = ordbeta(
  link_kappa = "identity"), data = dd)))
show("log1p xi", fixef(frm(bf(y ~ x), family = ordbeta(
  link_xi = "log1p"), data = dd)))
show("simulate", {
  s <- simulate(fit1, nsim = 2, seed = 3)
  c(mean(s[[1]] == 0), mean(s[[1]] == 1), range(s[[1]]))
})
show("predict", head(predict(fit1)))

# 4. refusals and the addition terms
dd$cen <- 0
dd$w <- runif(N, 0.5, 1.5)
show("cens", frm(bf(y | cens(cen) ~ x), family = ordbeta(), data = dd))
show("trunc", frm(bf(y | trunc(lb = 0) ~ x), family = ordbeta(), data = dd))
d2 <- dd
d2$y[1:5] <- NA
show("mi", frm(bf(y | mi() ~ x), family = ordbeta(), data = d2))
show("weights", fixef(frm(bf(y | weights(w) ~ x), family = ordbeta(),
                          data = dd)))
show("y out of range", frm(bf(y ~ x), family = ordbeta(),
                           data = transform(dd, y = y + 0.01)))
show("osa", residuals(fit0, type = "osa"))
show("mixture(ordbeta, ordbeta)", {
  f <- frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = dd)
  print(summary(f))
  logLik(f)
})
show("mixture(ordbeta, gaussian) with cens", {
  f <- frm(bf(y | cens(cen) ~ x), family = mixture(ordbeta, gaussian),
           data = dd)
  logLik(f)
})

# 5. the fit-end warning
dn1 <- dd
dn1$y[dn1$y == 1] <- 0.999
show("no 1s", fixef(frm(bf(y ~ x), family = ordbeta(), data = dn1)))
dn0 <- dd
dn0$y[dn0$y == 0] <- 0.001
show("no 0s", fixef(frm(bf(y ~ x), family = ordbeta(), data = dn0)))
show("no 0s, xi held", fixef(frm(bf(y ~ x, xi = -3), family = ordbeta(),
                                  data = dn0)))
show("no 1s, kappa held", fixef(frm(bf(y ~ x, kappa = 4),
                                     family = ordbeta(), data = dn1)))
cat("DONE\n")
show("brms::ordbeta() object passed to frm()", fixef(frm(bf(y ~ x),
  family = brms::ordbeta(), data = dd)))
cat("DONE2\n")
