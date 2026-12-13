# Lane nestq: candidate A of dev/nestq-ulpcand.R (6 x 2 groups, 24 rows,
# true alpha 3, seed 2), draw 0: full warnings, the estimates, and the
# independent integral (stats::integrate, the dstarts true_nll()) at the
# estimate, from alpha = 0 and from the default start.
# Run: NESTQ_LIB=<lib or empty> Rscript dev/nestq-candA.R
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/nestq-design.R")
eval(parse(text = src[grep("^ns <- ", src):(grep("^designs <- ", src) - 1)]))
s2 <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = s2[grep("^dsn <- ", s2):(grep("^fo <- ", s2) - 1)]))
d <- sim(2, 6, 4, 0.7, 0.6, 3)
for (arm in c("alpha0", "default")) {
  t0 <- proc.time()[[3]]
  fit <- withCallingHandlers(
    frm(fo, data = d, family = skew_normal(), quadrature = TRUE,
        start = if (arm == "alpha0") start0(d)),
    warning = function(c) {
      cat("  warning [", class(c)[1], "] ", gsub("\\s+", " ", conditionMessage(c)), "\n", sep = "")
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      cat("  message [", class(c)[1], "] ", gsub("\\s+", " ", conditionMessage(c)), "\n", sep = "")
      invokeRestart("muffleMessage")
    })
  el <- proc.time()[[3]] - t0
  p <- fit$opt$par
  ti <- true_nll(p, d)
  cat(sprintf("%s: %.1fs rounds %s settled %s code %d\n", arm, el,
              fit$quad_nested$rounds, fit$quad_nested$settled, fit$opt$convergence))
  cat("  par:", paste(names(p), format(p, digits = 7), collapse = "  "), "\n")
  cat(sprintf("  reported %.8f rule_at %.8f rule_31 %.8f integral %.8f  integral - reported %+.3g (rel %.3g)\n",
              fit$opt$objective, rule_at(fit, p), rule_at(fit, p, c(31L, 31L)), ti,
              ti - fit$opt$objective, (ti - fit$opt$objective) / ti))
}
cat("done\n")
