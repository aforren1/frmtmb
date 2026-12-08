# which q puts xbeta's cdf_log off pxbeta() at (0.9, 300, 0.01)?
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
q <- c(0, 1e-9, 0.3, 0.8, 1 - 1e-9)
z <- (q + 0.01) / 1.02
fam <- xbeta()
for (d in list(list(mu = 0.9, phi = 300, kappa = 0.01),
               list(mu = 0.9, phi = 300, kappa = 0.01, .eta_mu = qlogis(0.9)))) {
  pl <- fam$cdf_log(q, lapply(d, rep, length.out = 5), list())
  print(cbind(q, lF = pl$lF, rF = pbeta(z, 270, 30, log.p = TRUE),
              lS = pl$lS, rS = pbeta(z, 270, 30, lower.tail = FALSE,
                                     log.p = TRUE)), digits = 17)
}
