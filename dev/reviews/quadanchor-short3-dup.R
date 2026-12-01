# Short check 3 of lane quadanchor: how many of a run-off fit's rule
# tapes are taped again at a template already taped (a cheap cut if
# many are)? SYMSMALL (15 groups), alpha started at its stall; every
# MakeADFun(integrate =) call keyed by its parameter template.
#   Rscript quadanchor-short3-dup.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
rec <- new.env()
rec$keys <- character()
rec$secs <- numeric()
mk <- RTMB::MakeADFun
ns <- asNamespace("RTMB")
unlockBinding("MakeADFun", ns)
assign("MakeADFun", function(func, parameters, ..., integrate = NULL) {
  if (is.null(integrate)) return(mk(func, parameters, ...))
  key <- paste(sprintf("%a", unlist(parameters)), collapse = ",")
  t0 <- proc.time()[["elapsed"]]
  o <- mk(func, parameters, ..., integrate = integrate)
  rec$keys <- c(rec$keys, key)
  rec$secs <- c(rec$secs, proc.time()[["elapsed"]] - t0)
  o
}, ns)
set.seed(1001)
d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
d$y <- 0.5 * d$x + stats::rnorm(15, 0, 0.8)[d$g] + stats::rnorm(60)
t0 <- proc.time()[["elapsed"]]
f <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                          family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = c(0, 0))))
tm <- proc.time()[["elapsed"]] - t0
dup <- duplicated(rec$keys)
cat(sprintf("fit %.1f s; rule tapes %d (%.1f s), distinct templates %d, repeats %d (%.1f s)\n",
            tm, length(rec$keys), sum(rec$secs), length(unique(rec$keys)),
            sum(dup), sum(rec$secs[dup])))
cat("END\n")
