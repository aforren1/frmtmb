# Lane startchk probe 7: why the start check says starts_disagree on
# fits the test suite shows at the maximum (test-slope-center.R cases).
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat/test-slope-center.R")
i0 <- grep("^slopecenter_data <- ", src); i1 <- i0 + 33
eval(parse(text = src[i0:i1]))
cases <- list(
  list("two_slopes", 2, y ~ 1 + (1 + x1 + x2 | g)),
  list("grby", 2, y ~ 1 + cs(1 + x | g)),
  list("grby", 7, y ~ 1 + (1 + x | gr(g, by = h))))
for (cs in cases) {
  d <- slopecenter_data(cs[[1]], cs[[2]])
  f <- suppressWarnings(frm(cs[[3]], data = d))
  e <- f$cert$evidence$starts
  cat("\n==", cs[[1]], cs[[2]], deparse(cs[[3]]), "\n")
  cat("level", f$cert$level, "moved", e$moved, "reach", e$reach, "agree", e$agree,
      "tape", e$tape, "failed", e$failed, "rejected", e$rejected, "refit", e$refit,
      "evals_fit", f$opt$evaluations[[1]] %||% NA, "conv_fit", f$opt$convergence, "\n")
  print(e$runs)
  # the ends on the user tape, from the fit's own state
  f0 <- suppressWarnings(frm(cs[[3]], data = d, control = frmtmb_control(starts = 0)))
  sc <- frmtmb:::cert_start_check(f0, 16L)
  cat("again: reach", sc$reach, "agree", sc$agree, "tape", sc$tape, "\n")
  # values of the ends: rerun the check's runs with the user tape only
  ff <- f0; ff$resolved_prior <- list(1)
  sc2 <- frmtmb:::cert_start_check(ff, 16L)
  cat("user tape: reach", sc2$reach, "agree", sc2$agree, "tape", sc2$tape, "\n")
}
cat("PROBE7 DONE\n")
