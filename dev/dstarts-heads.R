# Lane dstarts: the first sentence of the roxygen block above each
# candidate function, for the triage. Writes dev/dstarts-out/heads.txt.
out <- "dev/dstarts-out"
cand <- read.delim(file.path(out, "candidates.tsv"), stringsAsFactors = FALSE)
cache <- list()
lines_of <- function(f) {
  if (is.null(cache[[f]])) cache[[f]] <<- readLines(f, warn = FALSE)
  cache[[f]]
}
res <- character(nrow(cand))
for (i in seq_len(nrow(cand))) {
  L <- lines_of(cand$file[i]); j <- cand$line1[i] - 1L; blk <- character(0)
  while (j >= 1L && grepl("^#'", L[j])) { blk <- c(L[j], blk); j <- j - 1L }
  txt <- paste(sub("^#' ?", "", blk), collapse = " ")
  txt <- sub("([.]) .*$", "\\1", txt)
  res[i] <- sprintf("%s %s:%d (%d) | %s", cand$key[i],
                    sub(".*/R/", "", cand$file[i]), cand$line1[i],
                    cand$nlines[i], substr(txt, 1, 200))
}
writeLines(res, file.path(out, "heads.txt"))
cat("wrote", length(res), "heads\n")
