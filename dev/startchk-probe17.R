# Lane startchk probe 17: test-fit-restart's "a hole run that rises
# without end is not kept", with the start check on (the default): what
# the check did on each seed (moved, gain, reach, refit), and the gap
# cert_starts_gap_refused() reads on the refit it refused.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe17.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_gap_refused", where = ns, print = FALSE,
  exit = quote({
    g <- returnValue()
    cat(sprintf("  gap read on a refit at -logLik %.4f: %s\n", fit$opt$objective,
                if (is.null(g)) "none" else sprintf("%s in (%.3f, %.3f), se %s, span %.3f",
                  g$name, g$lo, g$hi, format(signif(g$se, 3)), g$span)))
  })))
band_data <- function(seed, inv = -2) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  data.frame(x = x, y = 1 / (x + inv) + rnorm(length(x), 0, 0.2))
}
band_body <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
for (seed in 2:4) {
  d <- band_data(seed)
  d$y <- as.integer(d$x > 2)
  cat("== seed", seed, "\n")
  fit <- suppressWarnings(suppressMessages(frm(band_body, family = bernoulli(), data = d)))
  e <- fit$cache$cert_starts %||% fit$cert$evidence$starts
  cat(sprintf("  reported -logLik %.4g; nomax %s; moved %s gain %s reach %s refit %s\n",
              fit$opt$objective, paste(fit$cache$cert_starts_nomax %||% "", collapse = ","),
              e$moved %||% NA, format(signif(e$gain %||% NA_real_, 4)), e$reach %||% NA,
              e$refit %||% NA))
}
cat("PROBE17 DONE\n")
