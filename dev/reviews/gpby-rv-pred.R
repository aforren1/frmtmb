# Review of lane gpby (2026-12-03), item 1 (brms #1979), the paths the lane
# did not measure: frmtmb's own draws at new data (posterior_epred(),
# posterior_predict(), and the per-draw kriging path frmtmb.sample takes,
# `krige_draw = TRUE`), both term orders, exact and k = 20; and the term
# order's effect on the exact fit itself.
#   Rscript dev/reviews/gpby-rv-pred.R <arm before|after>
arm <- commandArgs(TRUE)[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
fitw <- function(fo, data) {
  w <- character(0)
  f <- withCallingHandlers(frm(fo, data = data),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  attr(f, "warn") <- unique(w)
  f
}
# the lane's data (dev/gpby-r87-pred2.R, seed 19790)
set.seed(19790)
n <- 90
d <- data.frame(x = runif(n, 0, 10), z = runif(n, 0, 10),
                g = factor(rep(c("a", "b", "c"), length.out = n)))
d$y <- 1 + sin(d$x) * c(1, -1, 0.5)[d$g] + 0.8 * cos(d$z) +
  rnorm(n, 0, 0.3)
nd <- data.frame(x = rep(seq(0.25, 9.75, length.out = 7), 3),
                 z = rep(seq(0.5, 9.5, length.out = 7), 3),
                 g = factor(rep(c("a", "b", "c"), each = 7)))
forms <- c(
  ex_z_by = "y ~ gp(z) + gp(x, by = g)",
  ex_by_z = "y ~ gp(x, by = g) + gp(z)",
  ex_x_by = "y ~ gp(x) + gp(x, by = g)",
  ex_by_x = "y ~ gp(x, by = g) + gp(x)",
  hs_z_by = "y ~ gp(z, k = 20) + gp(x, by = g, k = 20)",
  hs_by_z = "y ~ gp(x, by = g, k = 20) + gp(z, k = 20)")
fits <- list()
for (nm in names(forms)) {
  fit <- fitw(bf(stats::as.formula(forms[[nm]])), d)
  fits[[nm]] <- fit
  cat(sprintf("FIT %s %s | ll %.8f conv %d w [%s]\n", nm, forms[[nm]],
              as.numeric(logLik(fit)), fit$opt$convergence,
              paste(attr(fit, "warn"), collapse = ",")))
}
cat(sprintf("ORDER ex z|by %.8f vs by|z %.8f diff %.3e\n",
            logLik(fits$ex_z_by), logLik(fits$ex_by_z),
            as.numeric(logLik(fits$ex_z_by) - logLik(fits$ex_by_z))))
cat(sprintf("ORDER ex x|by %.8f vs by|x %.8f diff %.3e\n",
            logLik(fits$ex_x_by), logLik(fits$ex_by_x),
            as.numeric(logLik(fits$ex_x_by) - logLik(fits$ex_by_x))))
cat(sprintf("ORDER hs z|by %.8f vs by|z %.8f diff %.3e\n",
            logLik(fits$hs_z_by), logLik(fits$hs_by_z),
            as.numeric(logLik(fits$hs_z_by) - logLik(fits$hs_by_z))))
if (arm == "after") {
  set.seed(7)
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    mu <- as.numeric(frm_linpred(fit, newdata = nd))
    ep <- tryCatch(posterior_epred(fit, newdata = nd, ndraws = 4000),
                   error = function(e) e)
    if (inherits(ep, "error")) {
      cat("EPRED", nm, "ERROR", conditionMessage(ep), "\n")
    } else {
      zs <- (colMeans(ep) - mu) / (apply(ep, 2, sd) / sqrt(nrow(ep)))
      cat(sprintf("EPRED %s | max |z| %.2f | max |mean - linpred| / max |linpred| %.3e\n",
                  nm, max(abs(zs)), max(abs(colMeans(ep) - mu)) / max(abs(mu))))
    }
    pp <- tryCatch(posterior_predict(fit, newdata = nd, ndraws = 4000),
                   error = function(e) e)
    if (!inherits(pp, "error")) {
      zs <- (colMeans(pp) - mu) / (apply(pp, 2, sd) / sqrt(nrow(pp)))
      cat(sprintf("PPRED %s | max |z| %.2f\n", nm, max(abs(zs))))
    } else cat("PPRED", nm, "ERROR", conditionMessage(pp), "\n")
    # frmtmb.sample's per-draw route: the same estimates, a kriging draw
    # per call; its mean is the kriging mean, the other terms added
    fk <- fit
    fk[["krige_draw"]] <- TRUE
    dr <- t(vapply(seq_len(600), function(i) {
      fk$cache <- new.env(parent = emptyenv())
      as.numeric(frm_linpred(fk, newdata = nd))
    }, numeric(nrow(nd))))
    sdv <- apply(dr, 2, sd)
    use <- sdv > 1e-8
    zs <- (colMeans(dr) - mu)[use] / (sdv[use] / sqrt(nrow(dr)))
    cat(sprintf("KDRAW %s | rows drawn %d of %d | max |z| %s | max |mean - linpred| / max |linpred| %.3e\n",
                nm, sum(use), length(use),
                if (any(use)) sprintf("%.2f", max(abs(zs))) else "NA",
                max(abs(colMeans(dr) - mu)) / max(abs(mu))))
  }
  # the same model in either order reads the same field where the fits agree
  for (pr in list(c("hs_z_by", "hs_by_z"), c("ex_z_by", "ex_by_z"))) {
    a <- as.numeric(frm_linpred(fits[[pr[1]]], newdata = nd))
    b <- as.numeric(frm_linpred(fits[[pr[2]]], newdata = nd))
    cat(sprintf("SWAP %s vs %s | newdata max |a - b| / max |a| %.3e\n",
                pr[1], pr[2], max(abs(a - b)) / max(abs(a))))
  }
}
cat("PRED DONE\n")
