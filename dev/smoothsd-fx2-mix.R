# Lane smoothsd, fix round 2: the mixture case of the direction test,
# printed: each component smooth's log sd, the scale read for it, and the
# fit, at y * c for c in 1, 1e-4 (data of test-smooth-sd-refit.R); then
# at c = 1e-4 from the c = 1 fit carried to those units (beta times c,
# log sigma and log sd plus log c), so that the stop has the sds inside.
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
set.seed(3)
n <- 300
x <- stats::runif(n)
e <- stats::rnorm(n, 0, 0.5)
grp <- stats::rbinom(n, 1, 0.5)
em <- stats::rnorm(n, 0, 0.5)
mk <- function(cc) {
  data.frame(x, y = (ifelse(grp == 1, 3, -3) + sin(2 * pi * x) + em) * cc)
}
show <- function(cc, f, lbl) {
  thp <- which(ns$outer_par_map(f)$comp == "theta")
  for (k in ns$smooth_sd_theta(f)) {
    cat(sprintf(paste0("%s c %g theta %d log sd %.3f scale %.4g ll %.6f ",
                       "code %s warn %s refit %s\n"),
                lbl, cc, k, f$opt$par[thp[k]], ns$se_sd_scale(f, k), llv(f),
                f$opt$convergence, wsum(f),
                format(f$opt$smooth_sd_refit$gain %||% NA)))
  }
}
fo <- bf(y ~ s(x)) + mixture(gaussian(), gaussian())
f1 <- tt(frm(fo, data = mk(1)))
show(1, f1, "default")
print(lapply(f1$estimates, function(v) head(v, 12)))
f4 <- tt(frm(fo, data = mk(1e-4)))
show(1e-4, f4, "default")
est <- f1$estimates
cc <- 1e-4
st <- list(beta = est$beta * cc,
           betad = est$betad + ifelse(grepl("sigma", names(est$betad)),
                                      log(cc), 0),
           theta = est$theta + log(cc))
f4s <- tt(frm(fo, data = mk(cc), start = st))
show(cc, f4s, "carried")
