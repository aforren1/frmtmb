# rel089 flat fix, V2: test-fit-restart.R's "a fit beyond a band is
# restarted past its other end on any ridge" lets a flat verdict through
# on the V2 build. Which fit, what its readings are, and whether the
# objective is level along its ridge.
#   Rscript dev/rel089-flatfix/restart-probe.R > dev/rel089-flatfix/restart-probe.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
q <- function(expr) withCallingHandlers(expr,
  warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage"))
ctl <- frmtmb_control(nl_starts = FALSE)
fs <- bf(y ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE)
set.seed(1)
d <- data.frame(x = runif(200, 0.1, 5))
d$y <- 1 / (6 - d$x) + rnorm(200, 0, 0.05)
fits <- list(got = q(frm(fs, data = d)),
             ref = q(frm(fs, data = d, control = ctl, start = list(beta = c(1, asinh(6))))),
             off = q(frm(fs, data = d, control = ctl)))
for (nm in names(fits)) {
  f <- fits[[nm]]
  fl <- f$cert$evidence$flat
  o <- old$cert_flat_check(f)
  p <- f$opt$par
  dz <- tryCatch(ns$cert_flat_design(f, seq_along(p)), error = function(e) NULL)
  r2 <- if (!is.null(dz)) ns$cert_flat_read(dz$H, dz$E)
  cat(sprintf("%s: est %s level %s reasons %s | flat %s ratio %.3g coords %s | before-fix %s %.3g | design re-read run %s ratio %s asym %s\n",
              nm, paste(signif(p, 5), collapse = " "), f$cert$level,
              paste(names(f$cert$reasons), collapse = "+"), fl$flat, fl$ratio, fl$coords,
              o$flat, o$ratio, if (is.null(r2)) NA else r2$run,
              if (is.null(r2)) NA else signif(r2$ratio, 3), if (is.null(r2)) NA else signif(r2$asym, 3)))
  if (nm == "off") {
    # along a / sinh(b) held: b moved, a = c * sinh(b)
    cc <- p[1] / sinh(p[2])
    f0 <- as.numeric(f$obj$fn(p))
    for (db in c(-2, -0.5, 0.5, 2)) {
      b <- p[2] + db
      cat(sprintf("   b %+g with a / sinh(b) held: objective change %.3g\n", db,
                  as.numeric(f$obj$fn(c(cc * sinh(b), b, p[-(1:2)]))) - f0))
    }
  }
}
cat("RESTART PROBE DONE\n")
