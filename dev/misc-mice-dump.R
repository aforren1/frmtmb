# Dump the D1/D2 code of the mice on the library path, so 3.19.0 and
# 3.20.0 can be compared. Usage: Rscript misc-mice-dump.R <arm> <out>
# arm "320": uplib-r87 first; arm "319": user library only.
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
.libPaths(c(if (arm == "320") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("mice")
nms <- c("D1", "D2", "D3", "pool.compare", "testModels", "calc.dfcom",
         "get.dfcom", "barnard.rubin")
nms <- c(nms, grep("D1|D2|dfcom|wald|Wald|mitml", ls(ns, all.names = TRUE),
                   value = TRUE))
nms <- unique(nms[nms %in% ls(ns, all.names = TRUE)])
sink(out)
cat("mice", as.character(packageVersion("mice")), "\n")
for (n in nms) {
  cat("\n#### ", n, "\n", sep = "")
  print(get(n, ns))
}
sink()
