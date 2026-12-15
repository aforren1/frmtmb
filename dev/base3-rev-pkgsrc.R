# Reviewer of lane base3: does the frmtmb installed in each library hold the
# code of the commit the lane says? Compares every top-level function of
# the R sources at bb39de74 and a7d3a6d2 (git archive into
# dev/base3-rev-out/src088 and src0891) with the installed namespace.
#   Rscript dev/base3-rev-pkgsrc.R <library> <label>
# Run from the worktree root.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("frmtmb")
cat(a[2], "frmtmb", as.character(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
cat("RTMB", as.character(packageVersion("RTMB")), "at", find.package("RTMB"), "\n")
src_funs <- function(dir) {
  out <- list()
  for (f in list.files(dir, "[.][Rr]$", full.names = TRUE)) {
    ex <- parse(f, keep.source = FALSE)
    for (e in ex) {
      if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) &&
          is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
        out[[as.character(e[[2]])]] <- eval(e[[3]], baseenv())
      }
    }
  }
  out
}
same_fun <- function(f, g) {
  identical(deparse(args(f)), deparse(args(g))) && identical(deparse(body(f)), deparse(body(g)))
}
for (s in c("src088", "src0891")) {
  fs <- src_funs(file.path("dev/base3-rev-out", s, "R"))
  have <- names(fs)[vapply(names(fs), exists, NA, envir = ns, inherits = FALSE)]
  eq <- vapply(have, function(nm) {
    g <- get(nm, envir = ns, inherits = FALSE)
    is.function(g) && same_fun(fs[[nm]], g)
  }, NA)
  cat(sprintf("%s vs %s: source functions %d, in namespace %d, identical %d, differ %d\n",
              a[2], s, length(fs), length(have), sum(eq), sum(!eq)))
  if (sum(!eq) > 0 && sum(!eq) <= 10) cat("  differ:", paste(have[!eq], collapse = " "), "\n")
}
cat("PKGSRC DONE\n")
