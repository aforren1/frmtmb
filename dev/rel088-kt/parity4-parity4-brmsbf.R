# brms 2.24.0 on a parameter given twice in bf()
.libPaths("C:/Users/adf44/AppData/Local/R/win-library/4.6")
suppressMessages(library(brms))
cat("brms", format(packageVersion("brms")), "\n")
show <- function(expr) {
  r <- withCallingHandlers(expr, message = function(m) {
    cat("MESSAGE:", conditionMessage(m)); invokeRestart("muffleMessage")
  })
  cat("pforms:", sapply(r$pforms, deparse1), " pfix:",
      paste(names(r$pfix), unlist(r$pfix)), "\n")
}
show(bf(y ~ x, sigma ~ z, sigma ~ w))
show(bf(bf(y ~ x, sigma ~ z), sigma ~ w))
show(bf(bf(y ~ x, sigma = 1), sigma = 2))
show(bf(y ~ x, sigma = 1, sigma ~ w))
show(bf(y ~ x, sigma ~ z, sigma = 1))
cat("DONE\n")
