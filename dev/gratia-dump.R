# Dump gratia's confint.gam and the functions it reaches for the
# simultaneous interval, from whichever gratia the library path finds.
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("gratia")
cat("gratia", format(packageVersion("gratia")), "from",
    find.package("gratia"), "\n")
nm <- ls(ns, all.names = TRUE)
hit <- nm[grepl("confint|simult|crit|max_dev|maxdev|sim_int|tube", nm,
                ignore.case = TRUE)]
cat("names:", hit, sep = "\n  ")
for (f in hit) if (is.function(ns[[f]])) {
  cat("\n#### ", f, "\n")
  print(ns[[f]])
}
