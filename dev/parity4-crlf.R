# Rewrite the named files with CRLF line endings (their checkout form).
for (f in commandArgs(TRUE)) {
  x <- readLines(f, warn = FALSE)
  con <- file(f, "wb")
  writeLines(sub("\r$", "", x), con, sep = "\r\n")
  close(con)
  cat(f, length(x), "lines\n")
}
