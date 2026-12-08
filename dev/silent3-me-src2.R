# marginaleffects 1.0.0: myTryCatch() and who calls it.
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("marginaleffects")
print(get("myTryCatch", ns))
for (nm in ls(ns, all.names = TRUE)) {
  f <- get(nm, ns)
  if (is.function(f) && any(grepl("myTryCatch|suppressWarnings|muffleWarning",
                                  deparse(f)))) cat("uses:", nm, "\n")
}
