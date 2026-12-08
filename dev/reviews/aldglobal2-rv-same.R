# Reviewer of lane aldglobal2: fits the change must not touch, printed to
# full precision so the two builds can be compared line by line.
#   Rscript dev/reviews/aldglobal2-rv-same.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")

set.seed(20261206)
n <- 200
d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep(1:20, each = 10)))
d$y <- 1 + 0.5 * d$x + rnorm(20)[d$g] * 0.5 + exp(0.3 * d$z) * rnorm(n)
d$yp <- rpois(n, exp(0.3 + 0.2 * d$x))

mods <- list(
  ald_fixedq = function() frm(bf(y ~ x, quantile = 0.3), family = asym_laplace(), data = d),
  ald_constq = function() frm(y ~ x, family = asym_laplace(), data = d),
  ald_sigmaz = function() frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d),
  ald_qz_probit = function() frm(bf(y ~ x, quantile ~ z),
                                 family = asym_laplace(link_quantile = "probit"), data = d),
  ald_qz_sigmaz = function() frm(bf(y ~ x, quantile ~ z, sigma ~ z), family = asym_laplace(), data = d),
  ald_qzx = function() frm(bf(y ~ x, quantile ~ z + x), family = asym_laplace(), data = d),
  ald_re_quad = function() frm(bf(y ~ x + (1 | g), quantile = 0.5), family = asym_laplace(),
                               data = d, quadrature = TRUE),
  ald_sigma_re = function() frm(bf(y ~ x, sigma ~ (1 | g), quantile = 0.5),
                                family = asym_laplace(), data = d),
  ald_loglink = function() frm(bf(yp + 1 ~ x, quantile = 0.5),
                               family = asym_laplace(link = "log"), data = d),
  elf_fixed = function() frm(y ~ x, family = quantile_elf(), data = d),
  elf_fixed_q9 = function() frm(bf(y ~ x, quantile = 0.9), family = quantile_elf(), data = d),
  elf_sigmaz = function() frm(bf(y ~ x, sigma ~ z), family = quantile_elf(), data = d),
  elf_re_lap = function() frm(y ~ x + (1 | g), family = quantile_elf(), data = d,
                              quadrature = FALSE),
  elf_re_quad = function() frm(y ~ x + (1 | g), family = quantile_elf(), data = d,
                               quadrature = TRUE),
  gauss_re = function() frm(y ~ x + (1 | g), family = gaussian(), data = d)
)
for (nm in names(mods)) {
  r <- cap(mods[[nm]]())
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("SAME %s ERROR %s\n", nm, conditionMessage(f)))
    next
  }
  cat(sprintf("SAME %s | ll %.17g | code %d | quad %s | warn %s\n", nm,
              as.numeric(logLik(f)), f$opt$convergence, isTRUE(f$quadrature),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  cat("  par:", sprintf("%.17g", f$opt$par), "\n")
  se <- tryCatch(sqrt(diag(vcov(f))), error = function(e) NA)
  cat("  se:", sprintf("%.10g", se), "\n")
}
cat("DONE\n")
