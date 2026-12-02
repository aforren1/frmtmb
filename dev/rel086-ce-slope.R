# Merge step 6 of the 0.86.0 consolidation: dev/smallsilent-ce-slope85.R
# on the merged build, with a read-out of the fit's centering (the
# `joint_center` of sdr_joint_of(), present only where autoscale centered
# a random slope; the release review of 0.85.0 asked for it). The lane's
# text: the boot band at an
# observed level of a random slope where 0.85.0's centering engages
# (x on the scale of years, 1990 to 2020, so the slope column is far
# from the intercept's), against the Wald band, and against the same
# design with x centered by hand. The record of each replicate's true
# effects and the shift of the refit's modes assume the fit, the
# simulation and the refits hold b in one parameterization.
#   Rscript dev/rel086-ce-slope.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "version",
    format(packageVersion("frmtmb")), "\n")
set.seed(31)
ng <- 20
d <- data.frame(g = factor(rep(seq_len(ng), each = 6)),
                yr = rep(seq(1990, 2020, length.out = 6), ng))
u0 <- rnorm(ng, 0, 1)
u1 <- rnorm(ng, 0, 0.05)
d$y <- 2 + 0.03 * (d$yr - 2005) + u0[d$g] + u1[d$g] * (d$yr - 2005) +
  rnorm(nrow(d), 0, 1)
d$yc <- d$yr - 2005
f4 <- function(v) paste(sprintf("%.3f", v), collapse = " ")
for (arm in c("raw", "centered")) {
  fm <- if (arm == "raw") y ~ yr + (1 + yr | g) else y ~ yc + (1 + yc | g)
  v <- if (arm == "raw") "yr" else "yc"
  fit <- withCallingHandlers(frm(fm, family = gaussian(), data = d),
    warning = function(w) {
      cat("WARNING:", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    })
  ic <- list(c(1990, 2005, 2020) - if (arm == "raw") 0 else 2005)
  names(ic) <- v
  w <- conditional_effects(fit, v, re_formula = NULL, int_conditions = ic,
                           conditions = data.frame(g = "5"))[[1]]
  b <- suppressMessages(conditional_effects(
    fit, v, re_formula = NULL, int_conditions = ic, band = "boot",
    boot = 200, seed = 3, conditions = data.frame(g = "5")))[[1]]
  r <- (b$upper__ - b$lower__) / (w$upper__ - w$lower__)
  mid <- ((b$upper__ + b$lower__) / 2 - w$estimate__) /
    (w$upper__ - w$lower__)
  cat(sprintf("SLOPE %-8s est %s wald width %s boot/wald %s midpoint off %s\n",
              arm, f4(w$estimate__), f4(w$upper__ - w$lower__), f4(r),
              f4(mid)))
  # read after the bands, so the read-out changes no call order
  sdr <- frmtmb:::sdr_joint_of(fit)
  jc <- sdr$joint_center
  cat(sprintf("CENTER %-8s joint_center %s Qc %s K %s Q %s\n", arm,
              !is.null(jc), !is.null(jc$Qc),
              paste(dim(jc$K), collapse = "x"),
              paste(dim(sdr$jointPrecision), collapse = "x")))
}
cat("done\n")
