# marginaleffects 1.0.0: the model hooks an extension can define, and
# where predictions() and comparisons() call sanitize_model_specific().
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("marginaleffects")
cat("exports:", grep("^(get_|set_|sanitize)", getNamespaceExports(ns),
                     value = TRUE), "\n")
for (nm in c("sanitize_model_specific", "sanitize_model")) {
  if (exists(nm, ns)) {
    cat("==", nm, "\n")
    print(get(nm, ns))
  }
}
for (nm in ls(ns, all.names = TRUE)) {
  f <- get(nm, ns)
  if (!is.function(f)) next
  s <- deparse(f)
  h <- grep("sanitize_model[(]|sanitize_model_specific[(]", s, value = TRUE)
  if (length(h)) {
    cat("== caller", nm, "\n")
    cat(trimws(h), sep = "\n")
  }
}
