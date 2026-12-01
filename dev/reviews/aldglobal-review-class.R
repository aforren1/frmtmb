# Review of lane aldglobal, item 2: is "proved global" (code 0, no
# frmtmb_ald_local) ever claimed outside the proved class? And the scale
# of z (the search's first far end is 1 away from the fit's slope).
#   Rscript dev/reviews/aldglobal-review-class.R <lane|base>
a <- commandArgs(TRUE)
lib_arg <- a[1]
source("dev/reviews/aldglobal-review-common.R")

set.seed(9101)
n <- 200
d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n), x2 = stats::rnorm(n),
                g = factor(rep(1:20, each = 10)), o = stats::rnorm(n, 0, 0.3))
d$y <- 1 + 0.5 * d$x + exp(0.8 * d$z) * stats::rnorm(n)
d$zb <- factor(ifelse(d$z > 0, "a", "b"))

show <- function(tag, expr) {
  r <- cap(expr)
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%-44s ERROR %s\n", tag, substr(conditionMessage(f), 1, 120)))
    return(invisible(NULL))
  }
  cert <- f$opt$ald_cert
  cat(sprintf("%-44s code %d global %-5s ok %-5s | %s | why: %s\n", tag,
              f$opt$convergence, isTRUE(cert$global), isTRUE(cert$ok),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ","),
              substr(cert$local %||% cert$why %||% "", 1, 90)))
  invisible(f)
}
AL <- asym_laplace()
show("sigma ~ z (control)", frm(bf(y ~ x, sigma ~ z), family = AL, data = d))
show("sigma ~ z + x2", frm(bf(y ~ x, sigma ~ z + x2), family = AL, data = d))
show("sigma ~ z + (1|g)", frm(bf(y ~ x, sigma ~ z + (1 | g)), family = AL,
                              data = d))
show("sigma ~ s(z)", frm(bf(y ~ x, sigma ~ s(z, k = 5)), family = AL,
                         data = d))
show("sigma ~ z + offset(o)", frm(bf(y ~ x, sigma ~ z + offset(o)),
                                  family = AL, data = d))
show("sigma ~ 0 + zb", frm(bf(y ~ x, sigma ~ 0 + zb), family = AL, data = d))
show("sigma ~ zb", frm(bf(y ~ x, sigma ~ zb, quantile = 0.3), family = AL,
                       data = d))
show("sigma ~ z, quantile ~ z", frm(bf(y ~ x, sigma ~ z, quantile ~ z),
                                    family = AL, data = d))
show("sigma ~ z, mu RE", frm(bf(y ~ x + (1 | g), sigma ~ z, quantile = 0.3),
                             family = AL, data = d))
show("sigma ~ z softplus", frm(bf(y ~ x, sigma ~ z, quantile = 0.3),
                               family = asym_laplace(link_sigma = "softplus"),
                               data = d))
show("sigma ~ z, prior normal on sigma slope",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("normal(0, 1)", class = "b", dpar = "sigma")))
show("sigma ~ z, prior normal on b",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("normal(0, 1)", class = "b")))
show("sigma ~ z, bound on sigma slope",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("", class = "b", dpar = "sigma", lb = -0.2,
                           ub = 0.2)))
show("sigma ~ z, bound on sigma intercept",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("", class = "Intercept", dpar = "sigma", lb = 0.5)))
show("sigma ~ z, bound on mu slope",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("", class = "b", lb = 0.7)))
show("sigma ~ z, constant sigma slope",
     frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = d,
         prior = set_prior("constant(0.5)", class = "b", dpar = "sigma")))
show("sigma ~ z, censored rows",
     frm(bf(y | cens(cc) ~ x, sigma ~ z, quantile = 0.3), family = AL,
         data = transform(d, cc = ifelse(y > 3, "right", "none"),
                          y = pmin(y, 3))))
d2 <- d; d2$y2 <- d$y + stats::rnorm(n)
show("mv: sigma ~ z and y2 ~ x",
     frm(bf(y ~ x, sigma ~ z) + bf(y2 ~ x) + set_rescor(FALSE), family = AL,
         data = d2))
show("mv: shared sigma slope via constant? (y2 sigma ~ z)",
     frm(bf(y ~ x, sigma ~ z) + bf(y2 ~ x, sigma ~ z) + set_rescor(FALSE),
         family = AL, data = d2))
show("mv: asym_laplace + gaussian",
     frm(bf(y ~ x, sigma ~ z, family = AL) +
           bf(y2 ~ x, family = gaussian()) + set_rescor(FALSE), data = d2))
# quantile box with sigma ~ z: proved inside the box? compare reference
f <- show("sigma ~ z, quantile box [0.6, 0.8]",
          frm(bf(y ~ x, sigma ~ z), family = AL, data = d,
              prior = set_prior("", class = "Intercept", dpar = "quantile",
                                lb = qlogis(0.6), ub = qlogis(0.8))))
if (!is.null(f)) {
  ref <- ref_est(cbind(1, d$x), d$y, d$z, rep(1, n), p_lo = 0.6, p_hi = 0.8)
  cat(sprintf("   box ref %.8f fit %.8f gap %+.3e\n", ref$ll,
              as.numeric(logLik(f)), ref$ll - as.numeric(logLik(f))))
}
# zero-inflated with sigma ~ z
dz <- d
dz$y[stats::runif(n) < 0.2] <- 0
f <- show("ZI-ALD sigma ~ z, quantile 0.3",
          frm(bf(y ~ x, sigma ~ z, quantile = 0.3),
              family = zero_inflated_asym_laplace(), data = dz))
if (!is.null(f)) {
  nz <- dz$y != 0
  ref <- ref_fixed(cbind(1, dz$x)[nz, ], dz$y[nz], dz$z[nz], rep(1, sum(nz)),
                   0.3)
  zi_ll <- sum(!nz) * log(mean(!nz)) + sum(nz) * log(mean(nz))
  cat(sprintf("   ZI ref %.8f fit %.8f gap %+.3e\n", ref$ll + zi_ll,
              as.numeric(logLik(f)), ref$ll + zi_ll - as.numeric(logLik(f))))
}
# the scale of z
for (sc in c(1, 3, 10, 30, 100)) {
  ds <- d
  ds$z <- d$z * sc
  show(sprintf("z scaled by %g, quantile 0.3", sc),
       frm(bf(y ~ x, sigma ~ z, quantile = 0.3), family = AL, data = ds))
  show(sprintf("z scaled by %g, quantile estimated", sc),
       frm(bf(y ~ x, sigma ~ z), family = AL, data = ds))
}
cat("DONE\n")
