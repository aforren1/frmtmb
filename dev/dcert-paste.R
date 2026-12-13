# Lane dcert (design round d089): paste every generated block into the
# findings, so that no count in a block is typed by hand. A block is
#   <!-- gen:NAME -->
#   ...
#   <!-- /gen:NAME -->
# and its body becomes the content of dev/dcert-out/NAME.txt in a code
# fence. Run from the worktree root after the other dcert scripts:
#   Rscript dev/dcert-paste.R

root <- normalizePath(".", winslash = "/")
f <- file.path(root, "dev", "dcert-findings.md")
x <- readLines(f, warn = FALSE)
open <- grep("^<!-- gen:[A-Za-z0-9_-]+ -->$", x)
out <- character()
i <- 1L
done <- character()
while (i <= length(x)) {
  if (i %in% open) {
    nm <- sub("^<!-- gen:([A-Za-z0-9_-]+) -->$", "\\1", x[i])
    close <- which(x == paste0("<!-- /gen:", nm, " -->"))
    close <- close[close > i][1L]
    if (is.na(close)) stop("no closing marker for ", nm)
    src <- file.path(root, "dev", "dcert-out", paste0(nm, ".txt"))
    if (!file.exists(src)) {
      src <- file.path(root, "dev", "dcert-out", paste0(nm, ".log"))
    }
    if (!file.exists(src)) stop("missing ", src)
    out <- c(out, x[i], "```", readLines(src, warn = FALSE), "```", x[close])
    done <- c(done, nm)
    i <- close + 1L
  } else {
    out <- c(out, x[i])
    i <- i + 1L
  }
}
writeLines(out, f, useBytes = TRUE)
cat("pasted:", paste(done, collapse = ", "), "\n")
