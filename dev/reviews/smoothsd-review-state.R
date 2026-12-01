# Review of lane smoothsd: the objective's state and every later reader
# after a lost run (the fit must equal the refit-off fit in every reader)
# and after a kept run (the state must sit at the kept optimum).
# Lane build only. Usage: Rscript <this>
source("dev/reviews/smoothsd-review-common.R")
source("dev/smoothsd-designs.R")
ns <- asNamespace("frmtmb")
on_fn <- ns$smooth_sd_refit
calls <- 0L
counting <- function(fit, ...) {
  calls <<- calls + 1L
  on_fn(fit, ...)
}
set_arm <- function(on) {
  utils::assignInNamespace("smooth_sd_refit",
                           if (on) counting else function(...) NULL, "frmtmb")
}
st <- function(f) {
  env <- f$obj$env
  lf <- env$lfixed()
  r <- env$random
  list(lp = env$last.par, lpb = env$last.par.best, vb = env$value.best,
       lf = lf, r = r)
}
readers <- function(f) {
  list(ll = logLik(f), vc = tryCatch(vcov(f), error = conditionMessage),
       # predict() draws; the same seed for both fits
       pr = tryCatch({ set.seed(42); suppressMessages(predict(f)) },
                     error = conditionMessage),
       vb = f$obj$env$value.best, lp = f$obj$env$last.par,
       fi = tryCatch(fitted(f), error = conditionMessage),
       re = tryCatch(ranef(f), error = conditionMessage),
       sm = tryCatch(utils::capture.output(summary(f)),
                     error = conditionMessage),
       sdr = tryCatch(f$obj$env$last.par.best, error = conditionMessage))
}
cases <- list(list("f11", 11), list("f11", 5), list("hetsig", 20),
              list("add4", 15), list("f11reml", 7), list("f11prof", 15),
              list("binom", 1), list("byfac", 3), list("t2", 2))
for (cs in cases) {
  ds <- smoothsd_design(cs[[1]], cs[[2]])
  set_arm(FALSE)
  f0 <- suppressWarnings(smoothsd_fit(ds))
  r0 <- readers(f0)
  set_arm(TRUE)
  calls <- 0L
  f1 <- suppressWarnings(smoothsd_fit(ds))
  ncall <- calls
  s1 <- st(f1)
  r1 <- readers(f1)
  kept <- !is.null(f1$opt$smooth_sd_refit)
  at_best <- identical(unname(s1$lpb[s1$lf]), unname(f1$opt$par))
  at_last <- identical(unname(s1$lp[s1$lf]), unname(f1$opt$par))
  vb_ok <- isTRUE(all.equal(s1$vb, f1$opt$objective, tolerance = 1e-12))
  # a fresh inner solve at the reported point: its random effects and
  # value against the fit's
  fresh <- f1$obj$fn(f1$opt$par)
  rr <- f1$obj$env$last.par[s1$r]
  est_r <- unlist(f1$obj$env$parList(f1$opt$par)[unique(names(s1$r))])
  same_readers <- vapply(names(r0), function(nm) identical(r0[[nm]], r1[[nm]]),
                         TRUE)
  cat(sprintf(paste0("%s seed %d calls %d kept %s ll0 %.6f ll1 %.6f ",
                     "state: best@opt %s last@opt %s value.best %s ",
                     "fresh-obj %.3g llfit+obj %.3g\n"),
              cs[[1]], cs[[2]], ncall, kept, as.numeric(r0$ll),
              as.numeric(r1$ll), at_best, at_last, vb_ok,
              fresh - f1$opt$objective,
              as.numeric(r1$ll) + f1$opt$objective))
  cat("  readers identical to refit-off fit:",
      paste(names(same_readers), same_readers, sep = "=", collapse = " "),
      "\n")
}
