# Lane smoothsd, fix round 1: the test's assertion under rounding on the
# cases fix round 1 added to tests/testthat/test-smooth-sd-refit.R (F11
# seed 5 at y * 100, seed 8 at y * 10, seed 46 at y * 1, whose sd stops
# at the boundary), and the seed 11 no-move case: y * s * (1 + 2e-15 k),
# k = 0..20, the fit with the refit off and on in one process.
# Usage: Rscript dev/smoothsd-ulp2.R [ks]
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
at <- function(k, v) function(th) replace(th, k, v)
cases <- list(list(seed = 5, ysc = 100, ref = at(2L, -10)),
              list(seed = 8, ysc = 10, ref = at(2L, -10)),
              list(seed = 46, ysc = 1, ref = function(th) c(-10, 0)))
for (cs in cases) {
  d0 <- f11_data(cs$seed)
  nfail <- 0; nshort_off <- 0
  for (k in ks) {
    d <- d0
    d$y <- d0$y * cs$ysc * (1 + 2e-15 * k)
    set_arm(FALSE)
    f0 <- tt(frm(fo, data = d))
    set_arm(TRUE)
    f1 <- tt(frm(fo, data = d))
    fr <- tt(frm(fo, data = d,
                 start = list(theta = cs$ref(f1$estimates$theta))))
    ref <- max(llv(f1), llv(fr), na.rm = TRUE)
    tol <- f1$control$grad_tol
    ok <- llv(f1) >= ref - tol
    nfail <- nfail + !ok
    short <- llv(f0) < ref - tol
    nshort_off <- nshort_off + short
    cat(sprintf(paste0("seed %d y*%g k %2d off %.6f on %.6f ref %.6f ",
                       "ok %s short_off %s warn %s/%s\n"),
                cs$seed, cs$ysc, k, llv(f0), llv(f1), ref, ok, short,
                wsum(f0), wsum(f1)))
  }
  cat(sprintf("CASE seed %d y*%g: %d draws, assertion fails %d, off short %d\n",
              cs$seed, cs$ysc, length(ks), nfail, nshort_off))
}
# the no-move case of test 2: identical with the refit off and on
d0 <- f11_data(11)
nsame <- 0
for (k in ks) {
  d <- d0
  d$y <- d0$y * (1 + 2e-15 * k)
  set_arm(FALSE); f0 <- frm(fo, data = d)
  set_arm(TRUE); f1 <- frm(fo, data = d)
  same <- identical(f0$opt$par, f1$opt$par) &&
    identical(f0$opt$objective, f1$opt$objective) &&
    is.null(f1$opt$smooth_sd_refit)
  nsame <- nsame + same
}
cat(sprintf("CASE seed 11 no-move: %d draws, identical %d\n", length(ks),
            nsame))
