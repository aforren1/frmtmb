# rel085 key-table copy (lane gratia) of dev/gratia-seeds.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(<gratia lib unless user>, rellib-r24, user lib) (was the same with wt-gratia-lib, rellib-r23); the queue passes user
# ----- original script follows -----
# Lane gratia: the two assertions of the new
# "the max-deviation simulation is gratia's" test over 20 seed pairs,
# so the verdict is not one draw's. Seeds: curve_sim_crit seed 100 + k,
# gratia's confint() after set.seed(200 + k), k = 1..20.
# Usage: Rscript dev/gratia-seeds.R <gratia-lib or "user">
args <- commandArgs(TRUE)
user <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (args[1] != "user") args[1],
            "C:/Users/adf44/source/r/rellib-r24", user))
suppressPackageStartupMessages({ library(mgcv); loadNamespace("gratia") })
cat("lib: gratia", format(packageVersion("gratia")),
    dirname(find.package("gratia")), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
set.seed(7)
d <- data.frame(x = sort(stats::runif(300)))
d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + stats::rnorm(300, 0, 0.4)
gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0, 1, length.out = 60))
sm <- gm$smooth[[1L]]
cs <- sm$first.para:sm$last.para
Cg <- mgcv::PredictMat(sm, g)
Xp <- mgcv::predict.gam(gm, newdata = g, type = "lpmatrix")
Sfull <- Xp %*% gm$Vp %*% t(Xp)
div <- sqrt(diag(Sfull))
Ssm <- Cg %*% gm$Vp[cs, cs] %*% t(Cg)
nsim <- 100000L
csc <- frmtmb:::curve_sim_crit
for (k in 1:20) {
  mine <- csc(Sfull, div, nsim, 0.95, seed = 100 + k)
  old <- csc(Ssm, div, nsim, 0.95, seed = 100 + k)
  set.seed(200 + k)
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = g,
                       nsim = nsim, level = 0.95)
  th <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  tol <- 4 * sqrt(2) * mine$mcse
  cat(sprintf(paste0("SEED k=%02d mine=%.5f old=%.5f theirs=%.5f ",
                     "mcse=%.5f z_new=%+.2f z_old=%+.2f ",
                     "a1=%s a2=%s\n"),
              k, mine$crit, old$crit, th, mine$mcse,
              (th - mine$crit) / (sqrt(2) * mine$mcse),
              (th - old$crit) / (sqrt(2) * mine$mcse),
              abs(mine$crit - th) < tol, abs(old$crit - th) > tol))
}
