# Lane slopecenter, fix round 1: autoscale = FALSE fits short of the
# maximum that warned on rellib-r23 and are silent on the fix-round
# build (dev/slopecenter-fsil.R): which verdict changed. Each fit runs
# on the lane build as is, then with (a) se_sd_move() back to the plain
# move, (b) outer_re_hessian() off, (c) outer_re_basis() off, in one
# session.
# Usage: Rscript dev/slopecenter-f4c.R <oos design> <seed>
#        Rscript dev/slopecenter-f4c.R grid <unc|year> <c0> <r> <seed> <form>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
if (a[1] == "grid") {
  set.seed(as.integer(a[5]))
  n <- 300
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(n)
  b0 <- rnorm(20, 0, 0.5)[g]
  b1 <- rnorm(20, 0, 0.5)[g]
  c0 <- as.numeric(a[3])
  r <- as.numeric(a[4])
  d <- data.frame(g = g, x = c0 + r * c0 * z,
                  y = 0.5 + b0 + b1 * z + 0.3 * z + rnorm(n))
  fo <- if (a[6] == "x") y ~ x + (1 + x | g) else y ~ 1 + (1 + x | g)
  fam <- gaussian()
} else {
  source("dev/slopecenter-designs.R")
  ds <- designs[[a[1]]]
  d <- ds$data(as.integer(a[2]))
  fo <- ds$form
  fam <- ds$family
}
run <- function(lab) {
  w <- character(0)
  f <- withCallingHandlers(frm(fo, data = d, family = fam,
                               control = frmtmb_control(autoscale = FALSE)),
    warning = function(x) {
      w <<- c(w, substr(conditionMessage(x), 1, 150))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      w <<- c(w, paste("M:", substr(conditionMessage(m), 1, 100)))
      invokeRestart("muffleMessage")
    })
  cat(sprintf("%-22s ll %.5f conv %s lost %s\n", lab, as.numeric(logLik(f)),
              f$opt$convergence,
              paste(names(ns$sdr_of(f)$se_lost), ns$sdr_of(f)$se_lost,
                    collapse = ",")))
  for (x in w) cat("    ", x, "\n")
}
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns)
  assign(name, value, envir = ns)
  lockBinding(name, ns)
  old
}
run("lane")
plain_move <- function(fit, p, j) function(v) {
  q <- p
  q[j] <- v
  list(q)
}
o <- swap("se_sd_move", plain_move)
run("(a) plain sd move")
swap("se_sd_move", o)
o <- swap("outer_re_hessian", function(...) NULL)
run("(b) no outer_re_hessian")
swap("outer_re_hessian", o)
o <- swap("outer_re_basis", function(...) NULL)
run("(c) no outer_re_basis")
swap("outer_re_basis", o)
