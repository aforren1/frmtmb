# Lane ordbeta, probe 3: every mu link against brms 2.24.0's dordbeta()
# on doubles, the taped objective against the same density where mu
# saturates, and brms's Stan code for a censored mixture with ordbeta.
# Output: dev/ordbeta-out/probe3.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
ob <- frmtmb::ordbeta

# 1. doubles, every link, mu drawn so that some rows saturate
set.seed(101)
n <- 2000
y <- c(rep(0, 300), rep(1, 300), runif(n - 600))
for (lkn in c("logit", "probit", "probit_approx", "cloglog", "cauchit")) {
  fam <- ob(lkn)
  eta <- rnorm(n, 0, 3)
  mu <- fam$linkinv(eta)
  phi <- exp(rnorm(n, 1.5, 0.5))
  xi <- rnorm(n, -1.5, 1)
  kap <- exp(rnorm(n, 1, 0.5))
  dp <- list(mu = mu, phi = phi, xi = xi, kappa = kap)
  ours <- fam$lpdf(y, dp, list())
  ref <- brms::dordbeta(y, mu, phi, xi, kap, log = TRUE)
  same_inf <- (is.infinite(ref) & ours < -1e299) | ours == ref
  fin <- is.finite(ref) & is.finite(ours)
  cat(sprintf(paste0("%-13s mu at 1: %3d; NaN ours %d brms %d; -Inf ",
                     "brms where ours <= -1e299: %d of %d; max rel diff ",
                     "on the %d finite rows %.3g\n"),
              lkn, sum(mu == 1), sum(is.nan(ours)), sum(is.nan(ref)),
              sum(is.infinite(ref) & ours < -1e299), sum(is.infinite(ref)),
              sum(fin), max(abs(ours[fin] - ref[fin]) /
                              pmax(abs(ref[fin]), 1e-300))))
  m1 <- fam$post$mean_fn(dp, list())
  m2 <- with(dp, {
    ml <- qlogis(mu)
    (plogis(xi + kappa - ml) - plogis(xi - ml)) * mu +
      1 - plogis(xi + kappa - ml)
  })
  cat(sprintf("%-13s mean: NaN ours %d, max abs diff %.3g\n", lkn,
              sum(is.nan(m1)), max(abs(m1 - m2))))
}

# 2. the taped objective where mu saturates: a fit's objective at a
# moved intercept against the density written out from eta in doubles
ref_ll <- function(lkn, eta, y, phi, xi, kap) {
  if (lkn == "cloglog") {
    lq <- -exp(eta)
    lp <- log(-expm1(lq))
  } else if (lkn == "probit") {
    lp <- pnorm(eta, log.p = TRUE)
    lq <- pnorm(-eta, log.p = TRUE)
  } else {
    lp <- plogis(eta, log.p = TRUE)
    lq <- plogis(-eta, log.p = TRUE)
  }
  m <- lp - lq
  a <- xi - m
  b <- a + kap
  l0 <- plogis(a, log.p = TRUE)
  l1 <- plogis(-b, log.p = TRUE)
  lc <- plogis(b, log.p = TRUE) + plogis(-a, log.p = TRUE) +
    log(-expm1(-kap))
  out <- ifelse(y == 0, l0, ifelse(y == 1, l1, lc +
    dbeta(y, exp(lp) * phi, exp(lq) * phi, log = TRUE)))
  sum(out)
}
set.seed(303)
N <- 200
dd <- data.frame(x = rnorm(N))
dd$y <- brms::rordbeta(N, plogis(0.3 + 0.5 * dd$x), 6, -1.5, 3)
for (lkn in c("logit", "probit", "cloglog")) {
  fit <- frm(bf(y ~ x), family = ob(lkn), data = dd)
  par <- fit$obj$env$last.par.best
  nm <- names(par)
  for (shift in c(0, 4, 9, 40)) {
    p2 <- par
    i <- which(nm == "beta")[1L]
    p2[i] <- p2[i] + shift
    tape <- -fit$obj$fn(p2)
    beta <- p2[nm == "beta"]
    bd <- p2[nm == "betad"]
    eta <- beta[1] + beta[2] * dd$x
    ref <- ref_ll(lkn, eta, dd$y, exp(bd[1]), bd[2], exp(bd[3]))
    g <- fit$obj$gr(p2)
    cat(sprintf("%-8s shift %2d: tape %.12g ref %.12g rel %.2g; gradient finite: %s\n",
                lkn, shift, tape, ref, abs(tape - ref) / abs(ref),
                all(is.finite(g))))
  }
}

# 3. brms's code for a censored mixture with an ordbeta component
d3 <- data.frame(y = c(0, 1, runif(58)), x = rnorm(60), cen = 0)
sc <- brms::stancode(bf(y | cens(cen) ~ x), data = d3,
                     family = brms::mixture(brms::ordbeta(),
                                            brms::gaussian()))
cat("\n== censored mixture(ordbeta, gaussian): lines naming ordbeta_l\n")
cat(grep("ordbeta_l", strsplit(sc, "\n")[[1]], value = TRUE), sep = "\n")
cat("defines ordbeta_lcdf:", grepl("real ordbeta_lcdf", sc),
    " ordbeta_lccdf:", grepl("real ordbeta_lccdf", sc), "\n")
cat("DONE\n")
