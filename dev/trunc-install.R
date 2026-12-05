# Lane trunc: roxygenise and install core (and, given as arguments,
# extensions) from the worktree into the lane library, one after another.
#   Rscript dev/trunc-install.R [core] [frmtmb.sample ...]
lib <- "C:/Users/adf44/source/r/wt-trunc-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-trunc"
which <- commandArgs(TRUE)
if (!length(which)) which <- "core"
r <- file.path(R.home("bin"), "R")
for (w in which) {
  p <- if (w == "core") wt else file.path(wt, "extensions", w)
  cat("== roxygenise", w, "\n")
  roxygen2::roxygenise(p)
  cat("== install", w, "\n")
  out <- system2(r, c("CMD", "INSTALL", paste0("--library=", lib),
                      "--no-multiarch", shQuote(p)),
                 stdout = TRUE, stderr = TRUE)
  cat(tail(out, 3), sep = "\n")
  st <- attr(out, "status")
  if (!is.null(st) && st != 0) stop("install failed: ", w)
}
cat("INSTALLED", paste(which, collapse = " "), "\n")
