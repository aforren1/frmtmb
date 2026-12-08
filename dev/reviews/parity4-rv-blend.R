# Reviewer of lane parity4: the xbeta CDF through log_ibeta_two's blend
# (z from 0.38 to 0.62) at mu 0.5, phi 1e4, against the 384-bit reference
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(Rmpfr)})
src <- readLines("dev/reviews/parity4-rv-cdf.R")
i0 <- grep("^PB <- ", src); i1 <- grep("^relerr <- ", src) + 3
eval(parse(text = src[i0:i1]))
fx <- xbeta()
kap <- 0.01; d <- 1 + 2 * kap
zz <- seq(0.38, 0.62, length.out = 61)
q <- zz * d - kap
n <- length(q)
r <- fx$cdf_log(q, list(mu = rep(0.5, n), phi = rep(1e4, n), kappa = rep(kap, n)), list())
eF <- eS <- pF <- numeric(n)
for (i in seq_len(n)) {
  rf <- ref_xbeta_tails(q[i], 0, log(1e4), log(kap), mud = 0.5)
  eF[i] <- relerr(r$lF[i], rf$lF); eS[i] <- relerr(r$lS[i], rf$lS)
  pF[i] <- relerr(stats::pbeta((q[i] + kap) / d, 5000, 5000, log.p = TRUE), rf$lF)
}
cat("lane max rel lF", signif(max(eF), 3), "lS", signif(max(eS), 3),
    "; R pbeta max rel lF", signif(max(pF), 3), "\n")
cat("DONE\n")
o <- order(-pmax(eF, eS))[1:4]
print(data.frame(z = zz[o], lF = r$lF[o], lS = r$lS[o], eF = eF[o], eS = eS[o]))
bc <- frmtmb::Beta()$cdf_log
rb <- bc((q + kap) / d, list(mu = rep(0.5, n), phi = rep(1e4, n)), list())
cat("Beta() cdf_log at the same z, max rel vs xbeta's:", signif(max(abs(rb$lF - r$lF) / abs(r$lF)), 3), "\n")
