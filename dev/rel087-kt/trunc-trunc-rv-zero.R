# Reviewer of lane trunc: the taped gradient of an interval-censored row
# whose lower edge is 0 on a positive family, (0, y2], and of a
# left-censored row; and the mixture with a lognormal component below 0.
#   TRUNC_ARM=<lane|base> Rscript dev/reviews/trunc-rv-zero.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
grad <- function(fam, p0, y, av) {
  dpl <- as.list(p0)
  tp <- RTMB::MakeTape(function(th) {
    dd <- dpl
    for (j in seq_along(p0)) dd[[names(p0)[j]]] <- th[j]
    sum(frmtmb:::row_lpdf(fam, y, y, dd, av, NULL))
  }, unname(p0))
  v <- suppressWarnings(as.numeric(frmtmb:::row_lpdf(fam, y, y, dpl, av, NULL)))
  g <- as.numeric(tp$jacobian(unname(p0)))
  sprintf("val %.10g | grad %s", v, paste(signif(g, 6), collapse = ", "))
}
fs <- list(
  weibull = list(weibull(), c(mu = 1, shape = 2)),
  exponential = list(exponential(), c(mu = 1)),
  frechet = list(frechet(), c(mu = 2, nu = 4)),
  lognormal = list(lognormal(), c(mu = 0, sigma = 1)),
  Gamma = list(Gamma(link = "log"), c(mu = 2, shape = 3)),
  discrete_weibull = list(discrete_weibull(), c(mu = 0.7, shape = 1.3)),
  mix_exp_weib = list(mixture(exponential(), weibull()),
                      c(mu1 = 1, mu2 = 3, shape2 = 2, theta1 = 0.2)),
  mix_gauss_lnorm = list(mixture(gaussian(), lognormal()),
                         c(mu1 = 0, sigma1 = 1, mu2 = 0.5, sigma2 = 0.5,
                           theta1 = -0.3))
)
for (nm in names(fs)) {
  fam <- fam_of(fs[[nm]][[1]])
  p0 <- fs[[nm]][[2]]
  cat(sprintf("%-18s int (0, 2]      %s\n", nm,
              grad(fam, p0, 0, list(cens = 2, cens_y2 = 2))))
  cat(sprintf("%-18s int (0, 1e-100] %s\n", nm,
              grad(fam, p0, 0, list(cens = 2, cens_y2 = 1e-100))))
  cat(sprintf("%-18s left at 2       %s\n", nm,
              grad(fam, p0, 2, list(cens = -1))))
  cat(sprintf("%-18s trunc lb 0 y 1  %s\n", nm,
              grad(fam, p0, 1, list(trunc_lb = 0, trunc_ub = 3))))
  if (nm == "mix_gauss_lnorm") {
    cat(sprintf("%-18s right at -1     %s\n", nm,
                grad(fam, p0, -1, list(cens = 1))))
    cat(sprintf("%-18s uncens at -1    %s\n", nm,
                grad(fam, p0, -1, list())))
  }
}
# does frm() accept negative responses for a gaussian / lognormal mixture?
set.seed(1)
d <- data.frame(y = c(stats::rnorm(60), stats::rlnorm(60, 0.5, 0.5)))
r <- tryCatch({
  f <- suppressWarnings(frm(y ~ 1, family = mixture(gaussian(), lognormal()),
                            data = d))
  paste("fit logLik", format(as.numeric(logLik(f))))
}, error = function(e) paste("ERROR", conditionMessage(e)))
cat("frm mixture(gaussian, lognormal) with negative y:", r, "\n")
cat("DONE trunc-rv-zero\n")
