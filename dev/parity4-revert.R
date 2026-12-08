# Put the beta densities back to the base (259949fc): the four families
# on RTMB::dbeta(), xbeta() on 0.87.1's log_dbeta_blend(), and the helper
# block from lbeta_ad()'s doc to lgamma_binet_any() as at the base. The
# CDF slots and every other lane change stay. Keeps CRLF line endings.
rd <- function(f) sub("\r$", "", readLines(f, warn = FALSE))
wr <- function(x, f) {
  con <- file(f, "wb"); writeLines(x, con, sep = "\r\n"); close(con)
}
cur <- rd("R/families.R")
head <- rd("dev/parity4-out/families.head.R")
blk <- function(x, last_fun) {
  s <- grep("^#' `log B\\(a, b\\)` for the tape", x)
  e0 <- grep(paste0("^", last_fun, " <- function"), x)
  e <- e0 + which(x[e0:length(x)] == "}")[1L] - 1L
  stopifnot(length(s) == 1L, length(e) == 1L)
  c(s, e)
}
bc <- blk(cur, "lgamma_binet8")
bh <- blk(head, "lgamma_binet_any")
cur <- c(cur[seq_len(bc[1] - 1L)], head[bh[1]:bh[2]], cur[(bc[2] + 1L):length(cur)])
# the density lines of the four families and xbeta, by their base text
swap_lines <- function(x, old, new) {
  i <- which(vapply(seq_len(length(x) - length(old) + 1L), function(k) {
    identical(x[k:(k + length(old) - 1L)], old)
  }, NA))
  stopifnot(length(i) >= 1L)
  i <- i[1L]
  c(x[seq_len(i - 1L)], new, x[(i + length(old)):length(x)])
}
cur <- swap_lines(cur,
  c("      # pair off the log-odds keeps both shapes strictly positive.",
    "      # RTMB::dbeta() on the tape is the written-out lgamma() form, which",
    "      # loses digits in proportion to phi (log_dbeta_ad())",
    "      mp <- dpar_complement(dpars, \"mu\", lk)",
    "      log_dbeta_ad(y, 1 - y, mp$p, mp$q, dpars[[\"phi\"]])"),
  c("      # pair off the log-odds keeps both shapes strictly positive.",
    "      mp <- dpar_complement(dpars, \"mu\", lk)",
    "      RTMB::dbeta(y, mp$p * dpars[[\"phi\"]], mp$q * dpars[[\"phi\"]], log = TRUE)"))
for (k in 1:2) {
  cur <- swap_lines(cur,
    "                      log_dbeta_ad(ya, 1 - ya, mp$p, mp$q, dpars[[\"phi\"]]))",
    c("                      RTMB::dbeta(ya, mp$p * dpars[[\"phi\"]],",
      "                                  mp$q * dpars[[\"phi\"]], log = TRUE))"))
}
cur <- swap_lines(cur,
  c("      # (log_dbeta_ad())",
    "      out <- (1 - ib) * (log_dbeta_ad(z, zc, mp$p, mp$q, phi) - log(d))"),
  c("      # (log_dbeta_blend())",
    "      out <- (1 - ib) * (log_dbeta_blend(z, zc, mp$p, mp$q, phi) - log(d))"))
wr(cur, "R/families.R")
ob <- rd("R/families-ordbeta.R")
ob <- swap_lines(ob,
  c("        p <- (pr[[\"p\"]] + 0 * y)[w]",
    "        q <- (pr[[\"q\"]] + 0 * y)[w]",
    "        # not RTMB::dbeta(), whose tape form loses digits with phi",
    "        out[w] <- out[w] +",
    "          log_dbeta_ad(y[w], 1 - y[w], p, q, (phi + 0 * y)[w])"),
  c("        a <- (pr[[\"p\"]] * phi + 0 * y)[w]",
    "        b <- (pr[[\"q\"]] * phi + 0 * y)[w]",
    "        out[w] <- out[w] + RTMB::dbeta(y[w], a, b, log = TRUE)"))
wr(ob, "R/families-ordbeta.R")
cat("reverted\n")
