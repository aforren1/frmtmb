# Short check 2 of lane quadanchor: does a run-off fit's time grow with
# the number of groups? SYMSMALL's generator (symmetric errors, groups of
# 4, group sd 0.8), its 15 groups copied 1, 2 and 4 times (the profile
# is the copy count times SYMSMALL's, so it still has no finite maximum),
# alpha started at its stall.
#   Rscript quadanchor-short2-scale2.R <lib|base> <copies...>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
for (nc in as.integer(a[-1])) {
  set.seed(1001); ng <- 15L
  d <- data.frame(x = stats::rnorm(4 * ng), g = factor(rep(seq_len(ng),
                                                          each = 4)))
  d$y <- 0.5 * d$x + stats::rnorm(ng, 0, 0.8)[d$g] + stats::rnorm(4 * ng)
  d <- do.call(rbind, lapply(seq_len(nc), function(i) {
    di <- d
    di$g <- factor(paste0(i, "_", di$g))
    di
  }))
  ng <- 15L * nc
  ntape <- 0L
  if (a[1] == "lib") {
    trace(RTMB::MakeADFun, quote(if (!is.null(integrate)) ntape <<- ntape + 1L),
          print = FALSE, where = asNamespace("RTMB"))
  }
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1), family = skew_normal(),
        data = d, quadrature = TRUE, start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  if (a[1] == "lib") untrace(RTMB::MakeADFun, where = asNamespace("RTMB"))
  esc <- f$opt$stationary_escape
  cat(sprintf("SCALE groups %d rows %d time %.1f s rule tapes %d alpha %.5g ll %.6f pulled %s warn %s\n",
              ng, nrow(d), tm, ntape, f$opt$par[[length(f$opt$par) - 1L]],
              as.numeric(logLik(f)), format(if ("pulled" %in% names(esc)) esc[["pulled"]] else NA),
              if (length(w)) paste(unique(w), collapse = ",") else "none"))
}
cat("END\n")
