# roxygenise core or extensions of the release tree against the library
# dev/rel089-install.sh names (REL089_LIB), so an extension's Rd sees the
# core it will be installed with, and brms 2.24.0 from the user library.
# Adapted from dev/rel088-rox.R.
args <- commandArgs(trailingOnly = TRUE)
LIB <- Sys.getenv("REL089_LIB")
stopifnot(nzchar(LIB))
.libPaths(c(LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("lib:", .libPaths()[1L], " brms", format(packageVersion("brms")),
    " mice", format(packageVersion("mice")), "\n")
root <- Sys.getenv("REL089_ROOT", "C:/Users/adf44/source/r/frmtmb-wt-rel089")
for (p in args) {
  path <- if (p == "frmtmb") root else file.path(root, "extensions", p)
  cat("== roxygenise", p, "\n")
  roxygen2::roxygenise(path)
}
cat("ROX DONE\n")
