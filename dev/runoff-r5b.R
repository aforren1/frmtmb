# Re-review R5: where an ordinal family keeps its link name, as
# thres_fit_check() reads it.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")), "\n")
for (fm in list(cumulative("probit"), cumulative(), acat(), sratio("cauchit"))) {
  cat("----", fm$family, "\n")
  cat("names:", names(fm), "\n")
  str(fm[["link"]]); str(fm[["links"]][["mu"]][["name"]])
  for (n in names(fm)) if (is.list(fm[[n]]) && !is.null(fm[[n]][["name"]])) cat(n, "name", fm[[n]][["name"]], "\n")
}
