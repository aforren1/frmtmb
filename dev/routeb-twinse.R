# Lane routeb: at a boundary the held standard errors depend on the
# coordinates the correlation is held in (the SE check reads the rest of
# the Hessian with the correlation pulled back to the clamp). The slope's
# sd error and the fitted() errors of the default (D), the twin on the
# mean and sd (S) and the twin on the median and mad (R), on calib2's
# binlev cells (x = c0 + trt + 0.01 z, as dev/routeb-grid.R builds them)
# and on the proportional-slope design.
# Usage: Rscript dev/routeb-twinse.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
binlev <- function(c0, seed) {
  set.seed(seed)
  n <- 300
  g <- factor(rep(1:20, each = 15))
  trt <- rep(c(TRUE, FALSE), length.out = n)
  z <- rnorm(n)
  b0 <- rnorm(20, 0, 0.5)[g]
  b1 <- rnorm(20, 0, 0.5)[g]
  x <- c0 + trt + 0.01 * z
  y <- 0.5 + b0 + (0.3 + b1) * (x - c0) + rnorm(n)
  data.frame(g = g, x = x, y = y)
}
q <- function(expr) suppressWarnings(suppressMessages(expr))
cases <- list(list("binlev 2 x 4", binlev(2, 4), y ~ x + (1 + x | g)),
              list("binlev 3 x 4", binlev(3, 4), y ~ x + (1 + x | g)),
              list("binlev 1 x 4", binlev(1, 4), y ~ x + (1 + x | g)),
              list("binlev 0.5 x 8", binlev(0.5, 8), y ~ x + (1 + x | g)),
              list("bnd 1", bnd_data(1), y ~ 1 + (1 + x | g)),
              list("bnd 3", bnd_data(3), y ~ 1 + (1 + x | g)))
for (cs in cases) {
  d <- cs[[2]]
  out <- list()
  for (arm in c("D", "S", "R")) {
    m <- switch(arm, D = 0, S = mean(d$x), R = stats::median(d$x))
    s <- switch(arm, D = 1, S = stats::sd(d$x), R = stats::mad(d$x))
    dd <- d
    dd$x <- (d$x - m) / s
    f <- q(frm(cs[[3]], data = dd))
    out[[arm]] <- list(sd = q(VarCorr(f))$g$sd["x", "Est.Error"] * s,
                       fe = q(fitted(f))[, "Est.Error"],
                       lost = paste(names(ns$sdr_of(f)$se_lost),
                                    ns$sdr_of(f)$se_lost, collapse = ","),
                       ll = as.numeric(logLik(f)))
  }
  r <- function(u, v) max(abs(u - v)) / max(abs(v))
  cat(sprintf(paste("%-15s sd_x err D %.5g S %.5g R %.5g | rel D-S %.2e R-S %.2e",
                    "| fitted err rel D-S %.2e R-S %.2e | ll D-S %.1e R-S %.1e",
                    "| lost D [%s] S [%s] R [%s]\n"),
              cs[[1]], out$D$sd, out$S$sd, out$R$sd,
              r(out$D$sd, out$S$sd), r(out$R$sd, out$S$sd),
              r(out$D$fe, out$S$fe), r(out$R$fe, out$S$fe),
              out$D$ll - out$S$ll, out$R$ll - out$S$ll,
              out$D$lost, out$S$lost, out$R$lost))
}
cat("END\n")
