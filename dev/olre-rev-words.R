# Reviewer: sentences over 25 words in the lane's new NEWS section and
# the check_olre / check_nlev_1 roxygen; short lines in NEWS bullets.
setwd("C:/Users/adf44/source/r/frmtmb-wt-olre")
news <- readLines("NEWS.md")
end <- which(news == "# frmtmb 0.89.1")[1] - 1L
sec <- news[2:end]
fit <- readLines("R/fit.R")
i0 <- grep("^#' @param check_nlev_1", fit)
i1 <- grep("^#' @param check_mi", fit)
rox <- sub("^#' ?", "", fit[i0:(i1 - 1L)])
long <- function(label, txt) {
  bul <- split(txt, cumsum(grepl("^(\\* |@param|  - |- )", txt)))
  for (b in bul) {
    s <- paste(trimws(b), collapse = " ")
    s <- gsub("`[^`]*`", "CODE", s)
    sents <- unlist(strsplit(s, "(?<=[.:;])\\s+(?=[A-Z`*(])", perl = TRUE))
    for (x in sents) {
      nw <- length(strsplit(trimws(x), "\\s+")[[1]])
      if (nw > 25) cat(label, nw, "words:", substr(x, 1, 110), "\n")
    }
  }
}
long("NEWS", sec)
long("ROX", rox)
cat("NEWS lines under 40 chars inside a bullet:\n")
for (k in seq_along(sec)) {
  if (nzchar(sec[k]) && nchar(sec[k]) < 40 && k < length(sec) &&
      nzchar(sec[k + 1]) && startsWith(sec[k + 1], "  ")) {
    cat("  ", k + 1, ":", sec[k], "\n")
  }
}
cat("roxygen lines over 80:", sum(nchar(fit[i0:(i1 - 1L)]) > 80), "\n")
