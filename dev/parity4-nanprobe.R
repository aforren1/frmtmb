# Where does log_dbeta_blend() turn a shape of 0 into NaN?
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
tiny <- 2^-1074
print(ns$log_dbeta_blend(0.3, 0.7, 0, 1, 1))
print(ns$log_dbeta_dev(0.3, 0.7, tiny, 1, 1))
print(ns$lbeta_ad(tiny, 1))
print(ns$bd0_ad(tiny, 0.3))
print(ns$lgamma_binet_any(0))
print(ns$lgamma_binet_any(tiny))
print(ns$ad_max(0, tiny))
fam <- Beta()
print(fam$lpdf(0.3, list(mu = 0, phi = 1), list()))
print(body(ns$log_dbeta_blend))
