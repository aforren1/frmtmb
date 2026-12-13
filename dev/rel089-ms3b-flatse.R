# Semantic step 8 (lane cert's findings, "the flat verdict and the SE
# NaN"): does an undetermined flat verdict leave the named parameters'
# standard errors finite? ?frmtmb-certificate says they are not finite.
# The corpus cases the flat test flags on 0.88.0's silent draws, draws
# 0..4 each.
#   Rscript dev/rel089-ms3b-flatse.R <libs separated by ;>
# Run from the release tree's root (reads dev/fitcorpus/).
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/lib.R")
for (id in c("d-alias-ri-reml", "d-gp-hsgp-sigz", "d-nl-ridge-weakprior")) {
  cs <- fc_load_cases(id)[[1]]
  for (k in 0:4) {
    w <- character(0)
    f <- withCallingHandlers(cs$fit(fc_draw_data(cs, k)),
      warning = function(x) {
        w <<- c(w, paste0(class(x)[1L], "{",
                          paste(ns$cert_reason(x), collapse = "+"), "}"))
        invokeRestart("muffleWarning")
      },
      message = function(x) invokeRestart("muffleMessage"))
    fl <- f$cert$evidence$flat
    sdr <- f$cache$sdr
    se <- if (!is.null(sdr)) sqrt(diag(sdr$cov.fixed)) else NULL
    bad <- if (!is.null(se)) names(se)[!is.finite(se)] else "no sdr"
    lost <- if (!is.null(sdr)) names(sdr$se_lost) else character(0)
    cat(sprintf("%s k=%d level=%s w=[%s] flat run=%s ratio=%s pars=%s | nonfinite SE: %s | se_lost: %s | fixef SE NaN: %d\n",
                id, k, f$cert$level, paste(w, collapse = ","), fl$run,
                signif(fl$ratio, 3), paste(fl$pars, collapse = "+"),
                paste(bad, collapse = "+"), paste(lost, collapse = "+"),
                sum(is.nan(tryCatch(fixef(f)[, "Est.Error"],
                                    error = function(e) NA_real_)))))
  }
}
cat("MS3B DONE\n")
