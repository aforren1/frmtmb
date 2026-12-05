# Lane ordbeta: frmtmb's ordbeta against a brms 2.24.0 fit of the same
# model, bf(y ~ x + (1 | g), phi ~ x), on data with 0s, 1s and interior
# values (seed 202, the data of dev/ordbeta-probe2.R). Measures:
#   1. log_lik() of the brms fit at its draws against frmtmb's density
#      at the same draws' parameters;
#   2. frmtmb's ML estimates against the posterior mean, in posterior
#      sd;
#   3. fitted() against posterior_epred() (posterior mean, in sd);
#   4. posterior_predict() against frmtmb's simulate(): shares of 0 and
#      1, and interior quantiles.
# Run: bash dev/ordbeta-rs.sh dev/ordbeta-brmsfit.R dev/ordbeta-out/brmsfit.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "rstan",
    format(packageVersion("rstan")), "\n")
t0 <- proc.time()
set.seed(202)
N <- 600
G <- 30
dd <- data.frame(x = rnorm(N), g = factor(rep(seq_len(G), each = N / G)))
b <- rnorm(G, 0, 0.5)
mu <- plogis(0.2 + 0.7 * dd$x + b[dd$g])
phi <- exp(1.8 + 0.4 * dd$x)
dd$y <- brms::rordbeta(N, mu, phi, -2, 3.5)
cat("share 0", mean(dd$y == 0), "share 1", mean(dd$y == 1), "\n")

fb <- brm(brms::bf(y ~ x + (1 | g), phi ~ x), family = brms::ordbeta(),
          data = dd, backend = "rstan", chains = 4, iter = 2000,
          cores = 1, seed = 1, refresh = 0)
print(summary(fb))
cat("brms time", (proc.time() - t0)[["elapsed"]], "s\n")
ff <- frm(bf(y ~ x + (1 | g), phi ~ x), family = frmtmb::ordbeta(),
          data = dd)

# 1. log_lik at brms's draws
ll_b <- log_lik(fb)
mu_d <- posterior_epred(fb, dpar = "mu")
phi_d <- posterior_epred(fb, dpar = "phi")
dr <- as.data.frame(as_draws_df(fb))
S <- nrow(mu_d)
fam <- frmtmb::ordbeta()
ll_f <- t(vapply(seq_len(S), function(s) {
  fam$lpdf(dd$y, list(mu = mu_d[s, ], phi = phi_d[s, ], xi = dr$xi[s],
                      kappa = dr$kappa[s]), list())
}, numeric(N)))
cat(sprintf("\n1. log_lik: %d draws x %d rows; max abs diff %.3g; max rel diff %.3g\n",
            S, N, max(abs(ll_f - ll_b)),
            max(abs(ll_f - ll_b) / pmax(abs(ll_b), 1))))

# 2. estimates
fe <- fixef(ff)
post <- function(nm) c(mean = mean(dr[[nm]]), sd = sd(dr[[nm]]))
est <- rbind(
  Intercept = c(fe["Intercept", "Estimate"], post("b_Intercept")),
  x = c(fe["x", "Estimate"], post("b_x")),
  phi_Intercept = c(fe["phi_Intercept", "Estimate"],
                    post("b_phi_Intercept")),
  phi_x = c(fe["phi_x", "Estimate"], post("b_phi_x")),
  xi = c(summary(ff)$spec_pars["xi", "Estimate"], post("xi")),
  kappa = c(summary(ff)$spec_pars["kappa", "Estimate"], post("kappa")),
  sd_g = c(VarCorr(ff)$g$sd[1, "Estimate"], post("sd_g__Intercept")))
colnames(est)[1] <- "frmtmb"
est <- cbind(est, z = (est[, "frmtmb"] - est[, "mean"]) / est[, "sd"])
cat("\n2. estimates, frmtmb ML against the brms posterior\n")
print(round(est, 4))

# 3. fitted against posterior_epred
ep <- posterior_epred(fb)
fv <- fitted(ff)[, "Estimate"]
z3 <- (fv - colMeans(ep)) / apply(ep, 2, sd)
cat(sprintf("\n3. fitted vs posterior_epred: |z| median %.3f, max %.3f, mean z %.3f\n",
            median(abs(z3)), max(abs(z3)), mean(z3)))

# 4. predictive distribution
set.seed(5)
pp <- posterior_predict(fb)
sm <- as.matrix(simulate(ff, nsim = 400, seed = 9))
qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
inner <- function(v) quantile(v[v > 0 & v < 1], qs)
cat("\n4. predictive: share 0, share 1, interior quantiles", qs, "\n")
cat(" brms   ", round(c(mean(pp == 0), mean(pp == 1), inner(pp)), 4), "\n")
cat(" frmtmb ", round(c(mean(sm == 0), mean(sm == 1), inner(sm)), 4), "\n")
cat(" data   ", round(c(mean(dd$y == 0), mean(dd$y == 1), inner(dd$y)), 4),
    "\n")
cat("elapsed", (proc.time() - t0)[["elapsed"]], "s\nDONE\n")
