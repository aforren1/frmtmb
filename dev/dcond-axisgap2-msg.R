# Lane dcond, punch round 1: the warning texts of the default fits of
# dev/dcond-axisgap2.R on the draws where it is not the ascent clause.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/dcond-axisgap2.R")
eval(parse(text = src[grep("^gap_data <- ", src):grep("^fml <- ", src)]))
for (k in c(3L, 20L, 34L, 36L)) {
  withCallingHandlers(
    frm(fml, family = cumulative(), data = gap_data(k), REML = TRUE),
    warning = function(cnd) {
      cat("k =", k, class(cnd)[1L], ":", substr(conditionMessage(cnd), 1, 300), "\n")
      invokeRestart("muffleWarning")
    }, message = function(cnd) invokeRestart("muffleMessage"))
}
