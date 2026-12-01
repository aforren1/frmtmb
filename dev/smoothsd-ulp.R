# Lane smoothsd: the test's assertion under rounding. The F11 seeds 5, 8
# and 14 (ML, REML) and 15 (profile = TRUE), with y * (1 + 2e-15 * k),
# k = 0..20: the fit with the refit off and on, and the reference, the
# better of the fit and a start with the moved log sd at -10. The
# assertion of tests/testthat/test-smooth-sd-refit.R is
# ll_on >= ll_ref - grad_tol.
# Usage: Rscript dev/smoothsd-ulp.R [ks]
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
a <- commandArgs(TRUE)
ks <- if (length(a)) eval(parse(text = a[1])) else 0:20
on_fn <- ns$smooth_sd_refit
set_arm <- function(on) {
  utils::assignInNamespace("smooth_sd_refit",
                           if (on) on_fn else function(...) NULL, "frmtmb")
}
fo <- bf(y ~ s(x1), sigma ~ s(x2))
cases <- list(list(seed = 5, args = list(), k = 2),
              list(seed = 8, args = list(), k = 2),
              list(seed = 14, args = list(), k = 2),
              list(seed = 5, args = list(REML = TRUE), k = 2),
              list(seed = 15, args = list(control =
                frmtmb_control(profile = TRUE)), k = 1))
ft <- function(d, ...) do.call(frm, c(list(fo, data = d), list(...)))
for (cs in cases) {
  d0 <- f11_data(cs$seed)
  nfail <- 0; nshort_off <- 0
  for (k in ks) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    set_arm(FALSE)
    f0 <- tt(do.call(ft, c(list(d), cs$args)))
    set_arm(TRUE)
    f1 <- tt(do.call(ft, c(list(d), cs$args)))
    th <- f1$estimates$theta
    th[cs$k] <- -10
    fr <- tt(do.call(ft, c(list(d), cs$args, list(start = list(theta = th)))))
    ref <- max(llv(f1), llv(fr), na.rm = TRUE)
    tol <- f1$control$grad_tol
    ok <- llv(f1) >= ref - tol
    nfail <- nfail + !ok
    short <- llv(f0) < ref - tol
    nshort_off <- nshort_off + short
    cat(sprintf(paste0("seed %d %s k %2d off %.6f on %.6f ref %.6f ",
                       "ok %s short_off %s warn %s/%s\n"),
                cs$seed, if (length(cs$args)) names(cs$args) else "ML", k,
                llv(f0), llv(f1), ref, ok, short, wsum(f0), wsum(f1)))
  }
  cat(sprintf("CASE seed %d %s: %d draws, assertion fails %d, off short %d\n",
              cs$seed, if (length(cs$args)) names(cs$args) else "ML",
              length(ks), nfail, nshort_off))
}
