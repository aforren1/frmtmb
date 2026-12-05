# Lane compois: brms 2.24.0's Stan-side com_poisson functions, exposed to
# R, against its R side and a long-series reference; how frmtmb reads a
# brms com_poisson family and a `shape ~ x` formula; TMB's normalizer
# error over its Laplace region.
#
#   COMPOIS_ARM=before Rscript dev/compois-probe2.R > dev/compois-out/probe2-before.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages({library(frmtmb); library(brms)})

ref_mode <- function(mu, nu) {
  K <- ceiling(max(2000, mu + 80 * sqrt(mu / min(nu, 1)) + 1000))
  k <- 0:K
  lw <- nu * (k * log(mu) - lgamma(k + 1))
  m <- max(lw)
  w <- exp(lw - m)
  s <- sum(w)
  c(logZ = m + log(s), mean = sum(k * w) / s)
}

cat("\n## TMB normalizer error over a dense grid\n")
g <- expand.grid(mu = c(seq(90, 110, by = 0.5), 120, 150, 200, 300, 500,
                        1000, 3000),
                 nu = c(0.21, 0.3, 0.5, 1, 1.5, 2, 3, 5, 10, 20, 50))
g$tmb_err <- g$brms_err <- NA
for (i in seq_len(nrow(g))) {
  r <- ref_mode(g$mu[i], g$nu[i])[["logZ"]]
  g$tmb_err[i] <- -RTMB::dcompois(0, g$mu[i], g$nu[i], log = TRUE) - r
  g$brms_err[i] <- brms:::log_Z_com_poisson(log(g$mu[i]), g$nu[i]) - r
}
g$tmb_lap <- with(g, mu > 100 & mu * nu > 200 & nu < 2 * mu)
cat(sprintf("TMB  max |err| inside its Laplace region: %.3e (at mu %g nu %g)\n",
            max(abs(g$tmb_err[g$tmb_lap])),
            g$mu[g$tmb_lap][which.max(abs(g$tmb_err[g$tmb_lap]))],
            g$nu[g$tmb_lap][which.max(abs(g$tmb_err[g$tmb_lap]))]))
out <- g[!g$tmb_lap, ]
cat(sprintf("TMB  max |err| outside: %.3e (at mu %g nu %g)\n",
            max(abs(out$tmb_err)), out$mu[which.max(abs(out$tmb_err))],
            out$nu[which.max(abs(out$tmb_err))]))
cat("points outside the region with |err| > 1e-9:\n")
print(format(out[abs(out$tmb_err) > 1e-9, c("nu", "mu", "tmb_err")],
             digits = 3), row.names = FALSE)
cat(sprintf("brms max |err| anywhere: %.3e\n", max(abs(g$brms_err))))
cat("TMB error by nu at mu 100.5 and mu 1000:\n")
print(format(g[g$mu %in% c(100.5, 1000), c("nu", "mu", "tmb_err", "brms_err")],
             digits = 3), row.names = FALSE)

cat("\n## brms 2.24.0 Stan functions, exposed\n")
set.seed(1)
dd <- data.frame(y = rpois(20, 3), x = rnorm(20))
sc <- brms::stancode(bf(y ~ x, shape ~ x), data = dd,
                     family = brms::brmsfamily("com_poisson"))
fb <- regmatches(sc, regexpr("functions \\{.*?\n\\}", sc))
t0 <- proc.time()
rstan::expose_stan_functions(rstan::stanc(model_code = fb))
cat(sprintf("compiled in %.1f s\n", (proc.time() - t0)[["elapsed"]]))
for (p in list(c(3, 2), c(3, 0.3), c(20, 3), c(200, 3), c(700, 0.3),
               c(100, 3), c(0.5, 0.3))) {
  mu <- p[1]; nu <- p[2]
  ys <- c(0, 1, 2, floor(mu), floor(2 * mu) + 3)
  st <- sapply(ys, function(y) com_poisson_lpmf(y, mu, nu))
  br <- brms:::dcom_poisson(ys, mu, nu, log = TRUE)
  rz <- ref_mode(mu, nu)[["logZ"]]
  ex <- nu * (ys * log(mu) - lgamma(ys + 1)) - rz
  cdf_s <- sapply(ys, function(y) com_poisson_lcdf(y, mu, nu))
  ccdf_s <- sapply(ys, function(y) com_poisson_lccdf(y, mu, nu))
  cdf_r <- brms:::pcom_poisson(ys, mu, nu, log.p = TRUE)
  ccdf_r <- brms:::pcom_poisson(ys, mu, nu, lower.tail = FALSE, log.p = TRUE)
  cat(sprintf(paste0("mu %g nu %g: max|stan - R| lpmf %.2e, lcdf %.2e, ",
                     "lccdf %.2e; max|stan - exact| lpmf %.2e\n"),
              mu, nu, max(abs(st - br)), max(abs(cdf_s - cdf_r)),
              max(abs(ccdf_s - ccdf_r)), max(abs(st - ex))))
}

cat("\n## frmtmb's reading of brms's family and of shape ~ x\n")
f1 <- tryCatch(frmtmb:::as_frmtmb_family(brms::brmsfamily("com_poisson")),
               error = function(e) e)
print(if (inherits(f1, "error")) conditionMessage(f1) else
  c(f1$family, f1$dpars))
f2 <- tryCatch(frmtmb:::as_frmtmb_family(
  brms::brmsfamily("com_poisson", link_shape = "identity")), error = function(e) e)
print(if (inherits(f2, "error")) conditionMessage(f2) else
  c(f2$family, unlist(lapply(f2$links, `[[`, "name"))))
fit <- tryCatch(frm(bf(y ~ x, shape ~ x), family = brmsfamily("com_poisson"),
                    data = dd), error = function(e) e)
print(if (inherits(fit, "error")) conditionMessage(fit) else fixef(fit))
fit2 <- tryCatch(frm(bf(y ~ x, nu ~ x), family = brmsfamily("com_poisson"),
                     data = dd), error = function(e) e)
print(if (inherits(fit2, "error")) conditionMessage(fit2) else fixef(fit2))
cat("\nDONE probe2\n")
