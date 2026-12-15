# Lane startchk probe 10: after the starts run on the centered tape, the
# test-slope-center.R cases with the default check: level, reach, warnings.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat/test-slope-center.R")
i0 <- grep("^slopecenter_data <- ", src); i1 <- i0 + 33
eval(parse(text = src[i0:i1]))
cases <- list(
  list("two_slopes", 2, y ~ 1 + (1 + x1 + x2 | g)),
  list("nested", 3, y ~ 1 + (1 + x | g1 / g2)),
  list("grby", 2, y ~ 1 + cs(1 + x | g)),
  list("grby", 7, y ~ 1 + (1 + x | gr(g, by = h))),
  list("fac", 2, y ~ trt + x + (1 + trt + x | g)))
for (cs in cases) {
  d <- slopecenter_data(cs[[1]], cs[[2]])
  w <- character(0)
  f <- withCallingHandlers(frm(cs[[3]], data = d),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  e <- f$cert$evidence$starts
  cat("\n==", cs[[1]], cs[[2]], deparse(cs[[3]]), "\n")
  cat("level", f$cert$level, "moved", e$moved, "reach", e$reach, "agree", e$agree,
      "tape", e$tape, "failed", e$failed, "refit", e$refit, "value", format(e$value, digits = 10), "\n")
  cat("ends - fit:", format(sort(e$values - e$value), digits = 4), "\n")
  cat("conv:", e$runs[, "conv"], " evals:", e$runs[, "evals"], "\n")
  cat("warnings:", length(w), if (length(w)) substr(w, 1, 100), "\n")
}
cat("PROBE10 DONE\n")
