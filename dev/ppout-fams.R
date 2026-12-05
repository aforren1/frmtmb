# Lane ppout: which core families carry which distribution slots.
# Run: Rscript dev/ppout-fams.R > dev/ppout-out/fams.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "brms", as.character(packageVersion("brms")), "\n")
reg <- frmtmb:::family_registry
for (nm in names(reg)) {
  f <- tryCatch(reg[[nm]](), error = function(e) NULL)
  if (is.null(f) || !is.list(f)) {
    cat(sprintf("%-28s (constructor needs args or deferred)\n", nm))
    next
  }
  if (is.function(f)) {
    cat(sprintf("%-28s deferred\n", nm)); next
  }
  cat(sprintf("%-28s type=%-11s cdf_log=%d cdf=%d lccdf=%d sim=%d extra=%d simplex=%d\n",
              nm, f[["type"]] %||% "?", !is.null(f[["cdf_log"]]),
              !is.null(f[["cdf"]]), !is.null(f[["lccdf"]]),
              !is.null(f[["sim"]]), !is.null(f[["extra_pars"]]),
              !is.null(f[["simplex"]])))
}
