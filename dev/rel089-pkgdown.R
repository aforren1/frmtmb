# pkgdown::check_pkgdown() for all nine packages on the release tree.
#   Rscript dev/rel089-pkgdown.R > dev/rel089-log/pkgdown.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r30", 
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
root <- "C:/Users/adf44/source/r/frmtmb-wt-rel089"
pk <- c("frmtmb", paste0("frmtmb.", c("coupling", "eam", "latent", "learn",
                                      "ode", "sample", "spatial", "survival")))
for (p in pk) {
  path <- if (p == "frmtmb") root else file.path(root, "extensions", p)
  r <- tryCatch({ pkgdown::check_pkgdown(path); "OK" },
                error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("PKGDOWN", p, r, "\n")
}
