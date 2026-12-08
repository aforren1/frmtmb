# Lane aldglobal2, item 5 (backlog 6796): does
# frmtmb_control(optCtrl = list(rel.tol = )) reach a quantile_elf() fit?
# The earlier lane's parametric case (dev/squant-qgam.R at c5198119):
# mgcv::gamSim(1) data, seed 2, 400 rows, y ~ x0 + x1 + x2 + x3 with the
# quantile and sigma held, at qgam's smoothing for lsig = -2 at qu 0.5
# (sigma exp(-2), co read from the earlier run: smoothing 0.29... is not
# needed here, a fixed value shows the same).
#   Rscript dev/aldglobal2-reltol.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")
set.seed(2)
dat <- mgcv::gamSim(1, n = 400, dist = "normal", scale = 2, verbose = FALSE)
X <- stats::model.matrix(~ x0 + x1 + x2 + x3, dat)
for (qu in c(0.1, 0.5, 0.8)) for (sm in c(0.5, 2)) {
  sg <- exp(-2)
  score <- function(f) {
    b <- fixef(f)[, "Estimate"]
    r <- dat$y - drop(X %*% b)
    max(abs(crossprod(X, stats::plogis(r / (sm * sg)) - (1 - qu)))) / sg
  }
  fits <- list()
  for (rt in c(NA, 1e-14)) {
    ctl <- if (is.na(rt)) frmtmb_control() else
      frmtmb_control(optCtrl = list(iter.max = 1000, eval.max = 1000,
                                    rel.tol = rt))
    r <- cap(frm(bf(y ~ x0 + x1 + x2 + x3, quantile = qu, sigma = sg),
                 family = quantile_elf(smoothing = sm), data = dat,
                 control = ctl))
    f <- r$v
    fits[[length(fits) + 1L]] <- f
    o <- f$opt
    cat(sprintf(paste0("qu %.1f smoothing %.1f rel.tol %-6s: code %d iter %s ",
                       "evals %s | %s | max|score| %.3g | ll %.12f | %s\n"),
                qu, sm, format(rt), o$convergence,
                paste(o$iterations, collapse = ","),
                paste(o$evaluations, collapse = ","),
                substr(o$message %||% "", 1, 60), score(f),
                as.numeric(logLik(f)),
                paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  }
  cat(sprintf("  identical estimates: %s\n",
              identical(fits[[1]]$opt$par, fits[[2]]$opt$par)))
}
cat("DONE\n")
