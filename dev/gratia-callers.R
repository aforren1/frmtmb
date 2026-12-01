# List gratia functions whose body calls a given name, and print them.
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("gratia")
cat("gratia", format(packageVersion("gratia")), "\n")
for (target in args[-1]) {
  nm <- ls(ns, all.names = TRUE)
  hit <- Filter(function(f) is.function(ns[[f]]) &&
                  any(grepl(target, deparse(ns[[f]]), fixed = TRUE)), nm)
  cat("callers of", target, ":", hit, "\n")
  for (f in hit) { cat("\n#### ", f, "\n"); print(ns[[f]]) }
}
