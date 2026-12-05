# parse-check lane misc's runner copies
for (f in c("misc-run-session.R", "misc-run-tests.R")) {
  invisible(parse(file.path("C:/Users/adf44/source/r/frmtmb-wt-misc/dev", f)))
  cat("parsed", f, "\n")
}
