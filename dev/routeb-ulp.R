# Lane routeb: the new assertions over ulp perturbations of the response,
# y * (1 + 2e-15 k). Cases of the proportional-slope design
# (dev/routeb-designs.R "bnd"): "bnd" (seeds 1, 3, 5: route (b) at the
# boundary, quiet but for the boundary message, the twin's standard
# errors), "int" (seed 2: an interior maximum, no boundary branch),
# "stall" (seed 1 with optCtrl iter.max = 8, eval.max = 12: a pre-fit
# stopped short in the centered coordinates, which must warn), and
# "near0" (seed 1 with x = 3 z, a column at its spread's scale, where no
# pre-fit runs).
# Usage: Rscript dev/routeb-ulp.R <lib|r28> <case> <seeds> <ks>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "case", a[2], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "BLAS:",
    extSoftVersion()[["BLAS"]], "\n")
source("dev/routeb-designs.R")
case <- a[2]
cond <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, class(x)[1])
    invokeRestart("muffleMessage")
  })
  list(v = v, w = w, m = m)
}
ctl <- if (case == "stall") {
  frmtmb_control(optCtrl = list(iter.max = 8, eval.max = 12))
} else frmtmb_control()
for (seed in eval(parse(text = a[3]))) for (k in eval(parse(text = a[4]))) {
  d <- bnd_data(seed)
  if (case == "near0") d$x <- d$x - 2000
  d$y <- d$y * (1 + 2e-15 * k)
  s <- sd(d$x)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / s
  f <- cond(frm(y ~ 1 + (1 + x | g), data = d, control = ctl))
  z <- cond(frm(y ~ 1 + (1 + x | g), data = dz))
  fe <- suppressWarnings(fitted(f$v)[, "Est.Error"])
  fz <- fitted(z$v)[, "Est.Error"]
  sx <- suppressWarnings(VarCorr(f$v)$g$sd["x", "Est.Error"]) * s
  sz <- VarCorr(z$v)$g$sd["x", "Est.Error"]
  lost <- ns$sdr_of(f$v)$se_lost
  lz <- ns$sdr_of(z$v)$se_lost
  cat(sprintf(paste("seed %d k %2d rb %s bnd %s | W [%s] M [%s] | lost [%s]",
                    "twin [%s] | ll-twin %.2e rel %.1e | fitted SE ratio",
                    "max %.2e | sd_x SE ratio %.2e\n"),
              seed, k, !is.null(f$v$opt$prefit_point),
              isTRUE(f$v$opt$prefit_point$boundary),
              paste(f$w, collapse = ","), paste(f$m, collapse = ","),
              paste(names(lost), lost, collapse = ","),
              paste(names(lz), lz, collapse = ","),
              as.numeric(logLik(f$v)) - as.numeric(logLik(z$v)),
              abs(as.numeric(logLik(f$v)) / as.numeric(logLik(z$v)) - 1),
              max(abs(fe / fz - 1)), abs(sx / sz - 1)))
}
cat("END\n")
