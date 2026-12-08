# Regenerate codemeta.json at the release tree's root after the version
# bump (dev/release/checklist.md, step 3), with the release library.
# Adapted from dev/rel087-codemeta.R.
#   Rscript dev/rel088-codemeta.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel088")
codemetar::write_codemeta()
x <- jsonlite::fromJSON("codemeta.json", simplifyVector = FALSE)
cat("codemeta version", x$version, "\n")
cat("CODEMETA DONE\n")
