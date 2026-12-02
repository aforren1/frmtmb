# The version and library of each package the 0.86.0 consolidation
# installs, read in the library dev/rel086-install.sh names (REL086_LIB).
#   Rscript dev/rel086-libcheck.R
.libPaths(c(Sys.getenv("REL086_LIB"),
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pk <- c("frmtmb", paste0("frmtmb.", c("eam", "latent", "ode", "survival",
                                      "spatial", "coupling", "sample",
                                      "learn")), "drmTMB")
for (p in pk) {
  cat(sprintf("%-16s %s %s\n", p, as.character(packageVersion(p)),
              dirname(find.package(p))))
}
