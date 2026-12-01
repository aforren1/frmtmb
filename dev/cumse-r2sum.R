# Lane cumse, fix round 2: the per-draw lines of dev/cumse-f1draws.R logs
# summarized (lost, NaN counts, the largest relative errors).
#   Rscript dev/cumse-r2sum.R <log> [<log> ...]
for (f in commandArgs(trailingOnly = TRUE)) {
  x <- grep("^k ", readLines(f), value = TRUE)
  num <- function(re) {
    m <- regmatches(x, regexpr(re, x))
    as.numeric(sub(".* ", "", m))
  }
  lost0 <- grepl("lost \\[\\]", x)
  cn <- as.integer(sub("coef NaN ([0-9]+).*", "\\1",
                       regmatches(x, regexpr("coef NaN [0-9]+", x))))
  fnn <- as.integer(sub("fitted NaN ([0-9]+).*", "\\1",
                        regmatches(x, regexpr("fitted NaN [0-9]+", x))))
  cr <- suppressWarnings(as.numeric(sub(".*finite rel max ", "",
    regmatches(x, regexpr("coef NaN [0-9]+ of 7, finite rel max [^;]+", x)))))
  fr <- suppressWarnings(as.numeric(sub(".*finite rel max ", "",
    regmatches(x, regexpr("fitted NaN [0-9]+ of 900, finite rel max [^;]+",
                          x)))))
  cat(sprintf(paste("%s: draws %d, nothing lost %d, coef NaN %d, fitted NaN",
                    "%d; coef max rel %.4g, fitted max rel %.4g;",
                    "no finite reference on %d (k = %s)\n"),
              basename(f), length(x), sum(lost0), sum(cn), sum(fnn),
              max(cr, na.rm = TRUE), max(fr, na.rm = TRUE), sum(is.na(fr)),
              paste(which(is.na(fr)) - 1L, collapse = ",")))
}
