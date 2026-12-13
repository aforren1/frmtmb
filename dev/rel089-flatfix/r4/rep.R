rep <- function(p, a, b) {
  s <- readChar(p, file.size(p), useBytes = TRUE)
  if (grepl("\r\n", s, fixed = TRUE)) {
    a <- gsub("\n", "\r\n", a, fixed = TRUE)
    b <- gsub("\n", "\r\n", b, fixed = TRUE)
  }
  n <- lengths(regmatches(s, gregexpr(a, s, fixed = TRUE)))
  if (n != 1L) stop(p, ": ", n, " matches for: ", substr(a, 1, 80))
  s <- sub(a, b, s, fixed = TRUE)
  writeChar(s, p, eos = NULL, useBytes = TRUE)
}
