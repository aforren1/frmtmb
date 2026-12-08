# Lane seremeas: replace se_axis_remeasure() in R/se-check.R with the text
# of dev/seremeas-newfun.txt, keeping the file's CRLF line endings.
#   Rscript dev/seremeas-splice.R
f <- "C:/Users/adf44/source/r/frmtmb-wt-seremeas/R/se-check.R"
x <- readLines(f, warn = FALSE)
x <- sub("\r$", "", x)
a <- grep("^se_axis_remeasure <- function", x)
stopifnot(length(a) == 1L)
b <- a - 1L + which(x[a:length(x)] == "}")[1L]
new <- readLines("C:/Users/adf44/source/r/frmtmb-wt-seremeas/dev/seremeas-newfun.txt",
                 warn = FALSE)
y <- c(x[seq_len(a - 1L)], new, x[(b + 1L):length(x)])
con <- file(f, "wb")
writeLines(y, con, sep = "\r\n")
close(con)
cat("replaced lines", a, "to", b, "with", length(new), "\n")
