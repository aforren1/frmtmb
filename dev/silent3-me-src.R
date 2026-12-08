# Where marginaleffects 1.0.0 drops rows whose estimate is NA.
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("marginaleffects")
for (nm in ls(ns, all.names = TRUE)) {
  f <- get(nm, ns)
  if (!is.function(f)) next
  src <- deparse(f)
  hit <- grep("is.na\\(.*estimate|na.omit|complete.cases|na.rm = TRUE", src,
              value = TRUE)
  if (length(hit)) {
    cat("==", nm, "\n")
    cat(head(trimws(hit), 6), sep = "\n")
  }
}
