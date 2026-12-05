# roxygenise core or extensions of the release tree against the library
# dev/rel087-install.sh names (REL087_LIB), so an extension's Rd sees the
# core it will be installed with, and brms 2.24.0 from uplib-r87 (the user
# library holds 2.23.0). Adapted from dev/rel086-rox.R.
args <- commandArgs(trailingOnly = TRUE)
LIB <- Sys.getenv("REL087_LIB")
stopifnot(nzchar(LIB))
.libPaths(c(LIB, "C:/Users/adf44/source/r/uplib-r87", "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
root <- Sys.getenv("REL087_ROOT", "C:/Users/adf44/source/r/frmtmb-wt-rel087")
for (p in args) {
  path <- if (p == "frmtmb") root else file.path(root, "extensions", p)
  cat("== roxygenise", p, "\n")
  roxygen2::roxygenise(path)
}
cat("ROX DONE\n")
