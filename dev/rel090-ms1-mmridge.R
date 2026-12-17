# The 0.90.0 consolidation, merge step 1: test-fit-restart.R's "a ridge to
# a linear limit is said once" (lane certlow) on the merged build, where
# lane startchk's start check runs. Per ulp draw k: the first fit
# (starts = 0) and the default fit, each with its reasons, logLik,
# estimates, SEs and the start check's evidence.
#   bash dev/fitcorpus/rscript.sh dev/rel090-ms1-mmridge.R [k ...]
.libPaths(c("C:/Users/adf44/source/r/rellib-r32",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
# RT_NOMAX_DROP (comma list): those reasons off the start check's
# no-maximum list, in this session only (a dev-only mock)
ns <- asNamespace("frmtmb")
drop <- strsplit(Sys.getenv("RT_NOMAX_DROP"), ",", fixed = TRUE)[[1]]
if (length(drop)) {
  v <- setdiff(get("cert_starts_nomax_reasons", ns), drop)
  unlockBinding("cert_starts_nomax_reasons", ns)
  assign("cert_starts_nomax_reasons", v, envir = ns)
  lockBinding("cert_starts_nomax_reasons", ns)
}
cat("nomax list:", paste(get("cert_starts_nomax_reasons", ns), collapse = ","), "\n")
cat("RTMB", format(packageVersion("RTMB")), "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
a <- as.integer(commandArgs(TRUE))
ks <- if (length(a)) a else 0:19
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
set.seed(9002)
xp <- runif(200, 0.1, 5)
d0 <- data.frame(xp = xp, nt = 10L)
d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
one <- function(d, starts) {
  ctl <- frmtmb_control(nl_starts = FALSE, starts = starts)
  w <- character(0)
  f <- withCallingHandlers(suppressMessages(frm(fm, family = binomial(), data = d,
                                                control = ctl)),
                           warning = function(e) {
                             w <<- c(w, class(e)[1])
                             invokeRestart("muffleWarning")
                           })
  se <- suppressWarnings(sqrt(diag(vcov(f))))
  ev <- f$cert$evidence$starts
  sprintf("warn %s ll %.6f lev %s reasons %s est %s se %s conv %s | starts moved %s refit %s gain %s reach %s",
          paste(unique(w), collapse = ","), as.numeric(logLik(f)), f$cert$level,
          paste(names(f$cert$reasons), collapse = ","),
          paste(signif(f$opt$par, 5), collapse = ","),
          paste(signif(se, 3), collapse = ","), f$opt$convergence,
          format(ev$moved), format(ev$refit), format(ev$gain),
          format(ev$reach))
}
for (k in ks) {
  d <- d0
  d$xp <- d0$xp * (1 + 2e-15 * k)
  cat("k", k, "first  ", one(d, 0), "\n")
  cat("k", k, "default", one(d, NULL), "\n")
}
cat("MS1 DONE\n")
