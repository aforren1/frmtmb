# Regenerate codemeta.json at the release tree's root after the version
# bump (dev/release/checklist.md, step 3), with the release library.
#   Rscript dev/rel087-codemeta.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r26", "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel087")
codemetar::write_codemeta()
x <- jsonlite::fromJSON("codemeta.json", simplifyVector = FALSE)
cat("codemeta version", x$version, "\n")
g <- Filter(function(d) identical(d$identifier, "mitml"), x$softwareSuggestions)
cat("mitml:", if (length(g)) g[[1]]$version else "absent", "\n")
cat("CODEMETA DONE\n")
