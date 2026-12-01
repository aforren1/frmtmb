# Load an extension from a scratch library over an older core, for
# dev/rel085-floor.sh: prints the core it found and whether the
# extension loaded.
#   Rscript dev/rel085-floor-load.R <lib> <base lib> <pkg>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[1], a[2], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("  frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
r <- tryCatch({
  suppressPackageStartupMessages(library(a[3], character.only = TRUE))
  paste("  LOADED", a[3], format(packageVersion(a[3])),
        dirname(find.package(a[3])))
}, error = function(e) paste("  LOAD ERROR:", conditionMessage(e)))
cat(r, "\n")
