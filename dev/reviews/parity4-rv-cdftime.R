# Reviewer of lane parity4: time one 320-bit reference call of the CDF check
suppressMessages(library(Rmpfr, lib.loc = "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
src <- readLines("dev/reviews/parity4-rv-cdf.R")
i0 <- grep("^PB <- ", src); i1 <- grep("^relerr <- ", src) - 1
eval(parse(text = src[i0:i1]))
for (pr in list(c(0.35, 5, 0.2, 0.5), c(0.35, 1e4, 0.2, 0.35), c(0.9999, 1e5, 0.01, 0.9999),
                c(1e-4, 1e-3, 1e-6, 1e-300))) {
  t <- system.time(r <- ref_xbeta_tails(pr[4], qlogis(pr[1]), log(pr[2]), log(pr[3])))
  cat(pr, ":", as.numeric(r$lF), as.numeric(r$lS), " s", t[["elapsed"]], "\n")
}
