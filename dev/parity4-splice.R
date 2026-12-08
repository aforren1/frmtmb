# Replace R/families.R from `lbeta_ad <- function` through the end of
# lgamma_binet_any() with dev/parity4-out/newblock.R, keeping line endings.
f <- "R/families.R"
raw <- readBin(f, "raw", file.size(f))
crlf <- any(raw == as.raw(13))
x <- readLines(f, warn = FALSE)
s <- grep("^lbeta_ad <- function", x)
e0 <- grep("^lgamma_binet_any <- function", x)
e <- e0 + which(x[e0:length(x)] == "}")[1] - 1L
stopifnot(length(s) == 1, length(e) == 1, e > s)
nb <- readLines("dev/parity4-out/newblock.R", warn = FALSE)
y <- c(x[seq_len(s - 1L)], nb, x[(e + 1L):length(x)])
con <- file(f, "wb")
writeLines(y, con, sep = if (crlf) "\r\n" else "\n")
close(con)
cat("replaced lines", s, "to", e, "with", length(nb), "lines; crlf", crlf, "\n")
