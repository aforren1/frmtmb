# The version and library of each package the 0.91.0 consolidation
# installs, read in the library dev/rel091-install.sh names (REL091_LIB),
# and of brms and mice, which come from the user library (brms 2.24.0,
# mice 3.20.0). Adapted from dev/rel090-libcheck.R.
#   Rscript dev/rel091-libcheck.R
.libPaths(c(Sys.getenv("REL091_LIB"),
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pk <- c("frmtmb", paste0("frmtmb.", c("eam", "latent", "ode", "survival",
                                      "spatial", "coupling", "sample",
                                      "learn")), "RTMB", "TMB", "drmTMB", "brms", "mice")
for (p in pk) {
  cat(sprintf("%-16s %s %s\n", p, as.character(packageVersion(p)),
              dirname(find.package(p))))
}
