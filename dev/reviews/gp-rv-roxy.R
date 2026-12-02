# Reviewer of lane gp, short check 3: does man/frmtmb-gp.Rd (edited by hand)
# match what roxygen2 writes from R/gp-by.R? roc_proc_text() on that one
# file, in memory (no file written), markdown on as DESCRIPTION sets it; the generated frmtmb-gp.Rd is compared
# line by line with the tracked one, header comment lines dropped.
suppressPackageStartupMessages(library(roxygen2))
cat("roxygen2", as.character(packageVersion("roxygen2")), "\n")
wt <- "C:/Users/adf44/source/r/frmtmb-wt-gp"
src <- paste(readLines(file.path(wt, "R/gp-by.R"), warn = FALSE), collapse = "\n")
roxygen2:::roxy_meta_set("markdown", TRUE)
out <- roc_proc_text(rd_roclet(), src)
cat("topics:", paste(names(out), collapse = " "), "\n")
gen <- strsplit(format(out[["frmtmb-gp.Rd"]]), "\n")[[1]]
cur <- readLines(file.path(wt, "man/frmtmb-gp.Rd"), warn = FALSE)
drop <- function(x) x[!grepl("^%", x)]
gen <- drop(gen); cur <- drop(cur)
cat("lines generated", length(gen), "tracked", length(cur), "\n")
if (identical(gen, cur)) {
  cat("RDMATCH identical\n")
} else {
  n <- max(length(gen), length(cur))
  d <- which(vapply(seq_len(n), function(i) !identical(gen[i], cur[i]), NA))
  cat("RDDIFF lines", length(d), "first at", d[1], "\n")
  for (i in head(d, 10)) cat(sprintf("  %d gen: %s\n  %d cur: %s\n", i, gen[i], i, cur[i]))
}
cat("DONE\n")
