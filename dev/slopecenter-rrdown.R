# Copy of dev/reviews/slopecenter-rr-down.R writing to the lane log (fix
# round 2, R5 and R6). Re-review of lane slopecenter, route (b): downstream readers of a fit
# reported at the pre-fit's mapped optimum. Item 5074's year (seed 2).
# Stage "fit": fit, record vcov, fixef SEs, fitted SEs, a population
# prediction SE, emmeans, the gradient verdict, diagnose(), confint
# (Wald and profile for the intercept), refit(), update(), the bootstrap
# and frm_multiple(); save the fit with saveRDS(). Stage "read" (a fresh
# process): readRDS() and the same readers; then compare.
# Usage: Rscript slopecenter-rr-down.R <fit|read|compare>
stage <- commandArgs(TRUE)[1]
od <- "dev/slopecenter-log/rrdown"
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
year_data <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(300))
}
run <- function(expr) {
  w <- character(0)
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(v = v, w = w)
}
readers <- function(f, d) {
  nd <- data.frame(x = c(1995, 2005), g = NA)
  out <- list()
  out$vcov <- run(vcov(f))
  out$fixef <- run(fixef(f))
  out$fitted <- run(fitted(f)[, "Est.Error"])
  out$fitted_new <- run(fitted(f, newdata = nd, re_formula = NA))
  out$grad <- run(ns$fit_outer_gr(f))
  out$diag <- run(utils::capture.output(diagnose(f)))
  out$ci_wald <- run(confint(f))
  out$ci_prof <- run(confint(f, parm = "b_Intercept", method = "profile"))
  out$emm <- if (requireNamespace("emmeans", quietly = TRUE)) {
    run(as.data.frame(emmeans::emmeans(f, ~ x, at = list(x = c(1995, 2005)))))
  }
  out
}
if (stage == "fit") {
  d <- year_data(2, 3)
  r <- run(frm(y ~ 1 + (1 + x | g), data = d))
  f <- r$v
  cat("fit warnings:", length(r$w), "; prefit_point:",
      !is.null(f$opt$prefit_point), "\n")
  fa <- frm(y ~ 1 + (1 + x | g), data = d,
            control = frmtmb_control(autoscale = FALSE))
  rd <- readers(f, d)
  # refit and update on the same data must give the same model point
  rf <- run(refit(f, newresp = d$y))
  up <- run(update(f, data = d))
  bt <- run(frm_bootstrap(f, nsim = 5, seed = 1))
  mi <- run(frm_multiple(y ~ 1 + (1 + x | g), data = list(d, d)))
  cmp <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-12))
  cat("refit: prefit_point", !is.null(rf$v$opt$prefit_point),
      "ll - fit", as.numeric(logLik(rf$v)) - as.numeric(logLik(f)),
      "fixef SE rel", cmp(fixef(rf$v)[, 2], fixef(f)[, 2]), "warn", length(rf$w),
      substr(paste(rf$w, collapse = " || "), 1, 150), "\n")
  cat("update: prefit_point", !is.null(up$v$opt$prefit_point),
      "ll - fit", as.numeric(logLik(up$v)) - as.numeric(logLik(f)),
      "warn", length(up$w), "\n")
  cat("bootstrap: class", class(bt$v)[1], "warn", length(bt$w),
      substr(paste(unique(bt$w), collapse = " || "), 1, 200), "\n")
  cat("frm_multiple: class", class(mi$v)[1], "warn", length(mi$w),
      substr(paste(unique(mi$w), collapse = " || "), 1, 200), "\n")
  for (nm in names(rd)) cat("reader", nm, "warn", length(rd[[nm]]$w),
                            if (inherits(rd[[nm]]$v, "error")) "ERROR" else "",
                            substr(paste(rd[[nm]]$w, collapse = " || "), 1, 150), "\n")
  fn1 <- file.path(od, "slopecenter-rr-down-fit.rds")
  fn2 <- file.path(od, "slopecenter-rr-down-fitF.rds")
  saveRDS(f, fn1)
  saveRDS(fa, fn2)
  cat("object.size route b", format(object.size(f), units = "MB"),
      "; autoscale = FALSE", format(object.size(fa), units = "MB"),
      "; file", file.size(fn1), "vs", file.size(fn2), "bytes\n")
  cat("prefit_point object.size", format(object.size(f$opt$prefit_point), units = "MB"), "\n")
  saveRDS(lapply(rd, `[[`, "v"), file.path(od, "slopecenter-rr-down-readers-fit.rds"))
} else if (stage == "read") {
  f <- readRDS(file.path(od, "slopecenter-rr-down-fit.rds"))
  d <- year_data(2, 3)
  rd <- readers(f, d)
  for (nm in names(rd)) cat("reader", nm, "warn", length(rd[[nm]]$w),
                            if (inherits(rd[[nm]]$v, "error"))
                              paste("ERROR", conditionMessage(rd[[nm]]$v)) else "",
                            substr(paste(rd[[nm]]$w, collapse = " || "), 1, 150), "\n")
  saveRDS(lapply(rd, `[[`, "v"), file.path(od, "slopecenter-rr-down-readers-read.rds"))
} else {
  a <- readRDS(file.path(od, "slopecenter-rr-down-readers-fit.rds"))
  b <- readRDS(file.path(od, "slopecenter-rr-down-readers-read.rds"))
  for (nm in names(a)) {
    x <- a[[nm]]; y <- b[[nm]]
    same <- if (is.character(x)) identical(x, y) else {
      xv <- suppressWarnings(as.numeric(unlist(x)))
      yv <- suppressWarnings(as.numeric(unlist(y)))
      if (length(xv) != length(yv)) "length differs" else
        signif(max(abs(xv - yv) / pmax(abs(xv), 1e-12), na.rm = TRUE), 3)
    }
    cat(sprintf("%-11s fit process vs readRDS process: %s\n", nm,
                paste(same, collapse = " ")))
  }
  if (!identical(a$diag, b$diag)) {
    cat("diagnose() in the fit process:\n"); cat(a$diag, sep = "\n")
    cat("diagnose() after readRDS:\n"); cat(b$diag, sep = "\n")
  }
}
