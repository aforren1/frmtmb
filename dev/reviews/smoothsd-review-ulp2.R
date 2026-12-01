# Review of lane smoothsd: does test 2 of test-smooth-sd-refit.R (seed
# 11: the refit is asked, loses, and the fit is identical to the
# refit-off fit) hold on every rounding of y, y * (1 + 2e-15 k)?
# Lane build. Usage: Rscript <this> [ks]
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
on_fn <- ns$smooth_sd_refit
a <- commandArgs(TRUE)
ks <- if (length(a)) eval(parse(text = a[1])) else 0:20
got <- new.env()
probe <- function(fit, ...) {
  k <- ns$smooth_sd_theta(fit)
  thp <- which(ns$outer_par_map(fit)$comp == "theta")
  got$asked <- any(fit$opt$par[thp][k] >=
                     log(ns$se_sd_escape_frac *
                           vapply(k, function(i) ns$se_sd_scale(fit, i), 0)))
  got$value <- on_fn(fit, ...)
  got$value
}
fo <- bf(y ~ s(x1), sigma ~ s(x2))
fails <- 0L
for (k in ks) {
  d <- f11_data(11)
  d$y <- d$y * (1 + 2e-15 * k)
  utils::assignInNamespace("smooth_sd_refit", probe, "frmtmb")
  got$asked <- NA; got$value <- NULL
  f1 <- suppressWarnings(frm(fo, data = d))
  utils::assignInNamespace("smooth_sd_refit", function(...) NULL, "frmtmb")
  f0 <- suppressWarnings(frm(fo, data = d))
  ok <- isTRUE(got$asked) && is.null(got$value) &&
    identical(f1$opt$par, f0$opt$par) &&
    identical(f1$opt$objective, f0$opt$objective) &&
    identical(f1$estimates, f0$estimates) &&
    identical(sqrt(diag(vcov(f1))), sqrt(diag(vcov(f0))))
  if (!ok) fails <- fails + 1L
  cat(sprintf("k %d asked %s kept %s identical %s ll %.6f\n", k, got$asked,
              !is.null(got$value), ok, as.numeric(logLik(f1))))
}
utils::assignInNamespace("smooth_sd_refit", on_fn, "frmtmb")
cat("SEED 11 test-2 assertion fails", fails, "of", length(ks), "\n")
