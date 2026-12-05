# Merge step 2 of the 0.87.0 consolidation: no lane's code may call a
# helper another lane removed as dead code. Every function of the
# installed frmtmb namespace (rellib-r26) is read with codetools; a
# called name that resolves nowhere (namespace, imports, base, the
# search path) is listed. Names an RTMB tape or a formula creates at run
# time show up too, so the list is read by hand against the base build's
# (rellib-r25), and only a name new to rellib-r26 is a finding.
#   Rscript dev/rel087-globals.R <lib> <out.txt>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[1], "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("frmtmb")
cat("lib: frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
miss <- character(0)
for (nm in ls(ns, all.names = TRUE)) {
  f <- get(nm, envir = ns)
  if (!is.function(f) || is.primitive(f)) next
  g <- codetools::findGlobals(f, merge = FALSE)$functions
  for (s in g) {
    if (!exists(s, envir = ns, inherits = TRUE)) {
      miss <- c(miss, paste(nm, s, sep = "\t"))
    }
  }
}
writeLines(sort(unique(miss)), a[2])
cat("unresolved calls:", length(unique(miss)), "\n")
