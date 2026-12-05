# Lane ordinal, fix round 1: the probit tail against pnorm(log.p).
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
q <- frmtmb:::frmtmb_links$probit$logit_eta
far <- c(1001, 2000, 1e4, 1e6, 1e8)
print(cbind(far, q = q(-far), ref = pnorm(-far, log.p = TRUE),
            diff = q(-far) - pnorm(-far, log.p = TRUE)), digits = 17)
