# wrap the parity4 subsection's filed items at 80 columns, as the
# backlog's other items are (the CLOSED lines stay one line each)
f <- "dev/test-backlog.md"
raw <- readBin(f, "raw", file.size(f))
crlf <- any(raw == as.raw(13))
x <- sub("\r$", "", readLines(f, warn = FALSE))
s <- which(x == "### From lane parity4")
e <- which(x == "## Filed at the 0.87.0 release (2026-12-05)")
out <- character(0)
for (i in seq_along(x)) {
  if (i > s && i < e && startsWith(x[i], "- ")) {
    out <- c(out, strwrap(x[i], width = 78, exdent = 2))
  } else out <- c(out, x[i])
}
con <- file(f, "wb"); writeLines(out, con, sep = if (crlf) "\r\n" else "\n"); close(con)
cat("lines", length(x), "->", length(out), "\n")
