# The version and library of each package the 0.89.0 consolidation
# installs, read in the library dev/rel089-install.sh names (REL089_LIB),
# and of brms and mice, which come from the user library (brms 2.24.0,
# mice 3.20.0). Adapted from dev/rel088-libcheck.R.
#   Rscript dev/rel089-libcheck.R
.libPaths(c(Sys.getenv("REL089_LIB"),
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pk <- c("frmtmb", paste0("frmtmb.", c("eam", "latent", "ode", "survival",
                                      "spatial", "coupling", "sample",
                                      "learn")), "drmTMB", "brms", "mice")
for (p in pk) {
  cat(sprintf("%-16s %s %s\n", p, as.character(packageVersion(p)),
              dirname(find.package(p))))
}
