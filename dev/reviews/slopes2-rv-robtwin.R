# Review of lane slopes2: is the standardized twin the maximum the lane's
# designs are judged against? Per seed: the lane's default (D) and its
# twin ((x - mean)/sd), and a robust twin ((x - median)/mad), all the same
# model; plus the better of the plain start (autoscale = FALSE) and D.
# Designs: the lane's outlier_dose and year_zero30 (dev/slopes2-designs.R)
# and this review's outfar (3 rows at 5000).
# Usage: Rscript dev/reviews/slopes2-rv-robtwin.R <lib|base> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
seeds <- eval(parse(text = a[2]))
source("dev/slopes2-designs.R")
designs$outfar <- designs$outlier_dose
designs$outfar$data <- function(seed) {
  d <- designs$outlier_dose$data(seed)
  d$x[c(7, 150, 290)] <- 5000
  d
}
q <- function(expr) {
  w <- 0L
  b <- 0L
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- w + 1L
    invokeRestart("muffleWarning")
  }, message = function(m) {
    if (grepl("^Boundary", conditionMessage(m))) b <<- b + 1L
    invokeRestart("muffleMessage")
  })
  vc <- VarCorr(f)[[1]]$sd
  c(ll = as.numeric(logLik(f)), w = w, bd = b, as = isTRUE(f$autoscaled),
    sdx = unname(vc[length(vc)]))
}
for (nm in c("outlier_dose", "year_zero30", "outfar")) {
  ds <- designs[[nm]]
  nsh <- c(D = 0, std = 0, rob = 0, two = 0)
  mx <- c(D = 0, std = 0, rob = 0, two = 0)
  for (seed in seeds) {
    d <- ds$data(seed)
    dr <- d
    dr$x <- (d$x - median(d$x)) / mad(d$x)
    D <- q(frm(ds$form, data = d, family = ds$family))
    S <- q(frm(ds$form, data = ds$ref(d), family = ds$family))
    R <- q(frm(ds$form, data = dr, family = ds$family))
    F <- q(frm(ds$form, data = d, family = ds$family,
               control = frmtmb_control(autoscale = FALSE)))
    two <- max(F[["ll"]], D[["ll"]])
    best <- max(D[["ll"]], S[["ll"]], R[["ll"]], F[["ll"]])
    g <- best - c(D = D[["ll"]], std = S[["ll"]], rob = R[["ll"]], two = two)
    nsh <- nsh + (g > 1e-3)
    mx <- pmax(mx, g)
    cat(sprintf("%-12s %2d | gap D %.3g (w %d bd %d sd_x %.3g) std %.3g rob %.3g (sd_x %.3g, bd %d) two %.3g\n",
                nm, seed, g[["D"]], D[["w"]], D[["bd"]], D[["sdx"]], g[["std"]],
                g[["rob"]], R[["sdx"]], R[["bd"]], g[["two"]]))
  }
  cat(sprintf("SUMMARY %-12s n %d short(>1e-3) D %d std %d rob %d two %d | max gap D %.3g std %.3g rob %.3g two %.3g\n",
              nm, length(seeds), nsh[["D"]], nsh[["std"]], nsh[["rob"]], nsh[["two"]],
              mx[["D"]], mx[["std"]], mx[["rob"]], mx[["two"]]))
}
cat("END\n")
