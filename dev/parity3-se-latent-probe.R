# Lane parity3: the warnings of the two fits test-autocor-se-mi.R keeps
# beside the new se() refusal (cov = TRUE, and no se()), so the test
# allows exactly those, on the lane build.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-parity3/tests/testthat/test-autocor-se-mi.R")
e <- grep("^}", src)[1]
eval(parse(text = src[grep("^acse_data <- function", src):e]))
d <- acse_data()
for (f in list(bf(y | se(s, sigma = TRUE) ~ x + ar(t, g, cov = TRUE)),
               bf(y ~ x + ar(t, g)))) {
  w <- character()
  fit <- withCallingHandlers(frm(f, family = skew_normal(), data = d),
    warning = function(c) {w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")},
    message = function(c) {w <<- c(w, paste("MSG", conditionMessage(c))); invokeRestart("muffleMessage")})
  cat("----", deparse(f$formula), " logLik", as.numeric(logLik(fit)), "\n")
  cat(substr(w, 1, 160), sep = "\n")
}
