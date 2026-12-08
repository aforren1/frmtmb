# marginaleffects 1.0.0: which functions call get_predict_error() or
# myTryCatch(), and which call get_predict() directly.
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("marginaleffects")
for (nm in ls(ns, all.names = TRUE)) {
  f <- get(nm, ns)
  if (!is.function(f) || nm %in% c("get_predict_error", "myTryCatch")) next
  s <- deparse(f)
  h <- grep("get_predict_error|myTryCatch|get_predict[(]", s, value = TRUE)
  if (length(h)) {
    cat("==", nm, "\n")
    cat(trimws(h), sep = "\n")
  }
}
