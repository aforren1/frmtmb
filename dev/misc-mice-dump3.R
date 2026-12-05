.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("mice")
sink(commandArgs(trailingOnly = TRUE)[1])
for (n in grep("^d3", ls(ns, all.names = TRUE), value = TRUE)) {
  cat("\n#### ", n, "\n", sep = ""); print(get(n, ns))
}
cat("\n#### D3\n"); print(mice::D3)
sink()
