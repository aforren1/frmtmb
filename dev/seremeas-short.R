# Lane seremeas: the cumulative REML fits of dev/seremeas-routes-ref.R c5
# whose group sd ran to 0 (seeds 1, 3, 4): the package's stop against the
# same model without the group term (its limit), estimates and fitted()
# standard errors, and the log-likelihood a further run gains.
#   Rscript dev/seremeas-short.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")), "arm", arm, "\n")
for (seed in c(1, 3, 4)) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2), g = factor(rep(seq_len(30), length.out = 300)))
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  z <- stats::rlogis(300)
  d$yc <- factor(cut(0.8 * sin(3 * d$x) + z, c(-Inf, 0, 0.8, Inf), labels = c("lo", "mid", "hi")), ordered = TRUE)
  w <- character(0)
  fit <- withCallingHandlers(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d, family = cumulative(), REML = TRUE),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  ref <- suppressWarnings(suppressMessages(frm(yc ~ x1 + x2 + x3 + x4 + x5, data = d, family = cumulative(), REML = TRUE)))
  a <- suppressWarnings(fitted(fit))[, "Est.Error", ]
  b <- fitted(ref)[, "Est.Error", ]
  cat(sprintf("RESULT seed %d: code %d warn %d | tau fit %s ref %s | logLik fit %.6f ref %.6f | fitted SE max rel %.3e\n",
              seed, fit$opt$convergence, length(w),
              paste(format(fit$opt$par[names(fit$opt$par) == "tau_raw"], digits = 6), collapse = " "),
              paste(format(ref$opt$par[names(ref$opt$par) == "tau_raw"], digits = 6), collapse = " "),
              -fit$opt$objective, -ref$opt$objective, max(abs(a / b - 1), na.rm = TRUE)))
}
