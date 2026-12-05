# The version and library of each package the 0.87.0 consolidation
# installs, read in the library dev/rel087-install.sh names (REL087_LIB),
# and of brms and mice, which come from uplib-r87.
#   Rscript dev/rel087-libcheck.R
.libPaths(c(Sys.getenv("REL087_LIB"), "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pk <- c("frmtmb", paste0("frmtmb.", c("eam", "latent", "ode", "survival",
                                      "spatial", "coupling", "sample",
                                      "learn")), "drmTMB", "brms", "mice")
for (p in pk) {
  cat(sprintf("%-16s %s %s\n", p, as.character(packageVersion(p)),
              dirname(find.package(p))))
}
