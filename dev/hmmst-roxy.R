# Roxygenise frmtmb.latent of this worktree against the lane's build.
.libPaths(c("C:/Users/adf44/source/r/wt-hmmst-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-hmmst/extensions/frmtmb.latent")
