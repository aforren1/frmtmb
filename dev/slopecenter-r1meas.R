# Lane slopecenter, fix round 2, R1: in-sample fitted() SEs and
# ranef(condVar = TRUE) conditional SDs of y ~ x + (1 + x | g),
# x = 2000 + s z, against the twin on the standardized column, as the
# largest |ratio - 1|. Arms: as built, and with centered_joint()
# returning NULL in this session (the joint precision of the user's
# tape, as before fix round 2; its warning muffled and counted).
# Usage: Rscript dev/slopecenter-r1meas.R <built|nojoint> [autoscale]
#          [root max]
#   autoscale: "default" (NULL) or "FALSE"
#   root max: options(frmtmb.joint_root_max =), to take the route above
#     the dense factor's limit on these small fits
a <- commandArgs(TRUE)
arm <- a[1]
asc <- if (length(a) > 1 && a[2] == "FALSE") FALSE else NULL
if (length(a) > 2) options(frmtmb.joint_root_max = as.integer(a[3]))
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
if (arm == "nojoint") {
  unlockBinding("centered_joint", ns)
  assign("centered_joint", function(...) NULL, envir = ns)
  lockBinding("centered_joint", ns)
}
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
cat("arm", arm, "autoscale", format(asc), "joint_root_max",
    getOption("frmtmb.joint_root_max", "default"), "\n")
for (s in c(3, 1, 0.3, 0.1, 0.03, 0.01)) for (seed in c(11, 12)) {
  d <- year_data(seed, s)
  m <- mean(d$x)
  sx <- stats::sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / sx
  f <- quiet(frm(y ~ x + (1 + x | g), data = d,
                 control = frmtmb_control(autoscale = asc)))
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  fs <- quiet(fitted(f$v)[, "Est.Error"])
  rf <- max(abs(fs$v / fitted(fz)[, "Est.Error"] - 1))
  cs <- quiet(attr(ranef(f$v, condVar = TRUE)$g, "condSD"))
  jc <- ns$get_joint_cov(fz)
  bj <- which(jc$names == "b")
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  ref <- t(vapply(seq_len(nrow(cs$v)), function(l) {
    sqrt(diag(ns$jc_quad(jc, A, bj[2 * l - 1:0])))
  }, numeric(2)))
  rc <- max(abs(cs$v / ref - 1))
  pl <- f$v$cache$joint_probe_loss
  cat(sprintf(paste("s %-4g seed %d rb %-5s ll-twin %+.1e | fitted SE %.2e",
                    "| condSD %.2e | probe %s | fit warn %d,",
                    "reader warn %s\n"),
              s, seed, !is.null(f$v$opt$prefit_point),
              as.numeric(logLik(f$v)) - as.numeric(logLik(fz)), rf, rc,
              if (is.null(pl)) "-" else format(pl, digits = 2),
              length(f$w), paste(c(fs$w, cs$w), collapse = ",")))
}
