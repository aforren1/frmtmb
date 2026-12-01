# rel085 key-table copy (lane gratia) of dev/gratia-arms.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(<gratia lib unless user>, <frmtmb lib arg>, user lib) (was the same with rellib-r23 before the user lib); the queue passes user and rellib-r24
# ----- original script follows -----
# Lane gratia: which construction does each gratia's simultaneous
# critical value follow, on the inputs of test-curve-gratia.R?
#
# Usage: Rscript dev/gratia-arms.R <gratia-lib or "user"> <frmtmb-lib>
# Only gratia changes between the two runs: every other package
# (mgcv, mvnfast, ...) comes from the same user library, so a change in
# gratia's value with frmtmb's arms fixed isolates gratia.
args <- commandArgs(TRUE)
glib <- args[1]
flib <- args[2]
user <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (glib != "user") glib, flib, user))
suppressPackageStartupMessages({
  library(mgcv)
  library(frmtmb)
})
pv <- function(p) paste0(p, " ", format(packageVersion(p)), " ",
                         dirname(find.package(p)))
cat(paste("lib:", c(pv("gratia"), pv("frmtmb"), pv("mgcv"), pv("mvnfast"))),
    sep = "\n")

set.seed(7)
d <- data.frame(x = sort(stats::runif(300)))
d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + stats::rnorm(300, 0, 0.4)
gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0, 1, length.out = 60))
sm <- gm$smooth[[1L]]
cs <- sm$first.para:sm$last.para
Cg <- mgcv::PredictMat(sm, g)
Xp <- mgcv::predict.gam(gm, newdata = g, type = "lpmatrix")
Ssm <- Cg %*% gm$Vp[cs, cs] %*% t(Cg)
Sfull <- Xp %*% gm$Vp %*% t(Xp)
div_full <- sqrt(diag(Sfull))
div_own <- sqrt(diag(Ssm))
nsim <- 100000L
crit <- frmtmb:::curve_sim_crit
arm <- function(name, S, div) {
  r <- crit(S, div, nsim, 0.95, seed = 11)
  cat(sprintf("ARM %s crit=%.6f mcse=%.6f\n", name, r$crit, r$mcse))
  r
}
A <- arm("A_smooth_dev_full_se", Ssm, div_full)
B <- arm("B_smooth_dev_own_se", Ssm, div_own)
C <- arm("C_full_dev_full_se", Sfull, div_full)

se_g <- gratia::smooth_estimates(gm, select = "s(x)", data = g)$.se
cat(sprintf("SE gratia_se_vs_full max_rel=%.3e vs_smooth_only max_rel=%.4f\n",
            max(abs(se_g / div_full - 1)), max(abs(se_g / div_own - 1))))

for (s in c(1L, 2L, 3L)) {
  set.seed(s)
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = g,
                       nsim = nsim, level = 0.95)
  th <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  cat(sprintf(paste0("GRATIA seed=%d crit=%.6f n_unique=%d ",
                     "dA=%+.6f dB=%+.6f dC=%+.6f (in mcse: %+.1f %+.1f %+.1f)\n"),
              s, th[1], length(th), th[1] - A$crit, th[1] - B$crit,
              th[1] - C$crit, (th[1] - A$crit) / A$mcse,
              (th[1] - B$crit) / B$mcse, (th[1] - C$crit) / C$mcse))
}

# frmtmb's own user-facing band on its own fit of the same data. Its
# covariance is the joint precision's, not mgcv's Vp, so this is the
# end-to-end comparison, not the algorithm one.
fit <- frmtmb::frm(frmtmb::bf(y ~ s(x, k = 10)),
                   family = stats::gaussian(), data = d)
cv <- frm_curve(fit, newdata = g, simultaneous = TRUE, nsim = nsim,
                seed = 11)
cat(sprintf("FRM_CURVE crit_sim=%.6f\n", unique(cv$.crit_sim)))
