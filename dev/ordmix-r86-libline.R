# Lane ordmix: a lib: line for a log that has none of its own (R CMD
# check): where each package of the lane's .libPaths() resolves.
#   Rscript dev/ordmix-r86-libline.R
.libPaths(c("C:/Users/adf44/source/r/wt-ordmix-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
for (p in c("frmtmb", paste0("frmtmb.", c("coupling", "eam", "latent",
                                            "learn", "ode", "sample",
                                            "spatial", "survival")))) {
  cat("lib: ", p, " ", as.character(utils::packageVersion(p)), " ",
      dirname(find.package(p)), "\n", sep = "")
}
