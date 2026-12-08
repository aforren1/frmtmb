# After the user's rule (<= 1.5x per fit, else revert) reverted the beta
# densities: the lane's beta-digits item becomes an open MEDIUM with the
# measured cost, 9136's CLOSED line goes, and the dirichlet item names
# the cost. Keeps CRLF.
f <- "dev/test-backlog.md"
x <- sub("\r$", "", readLines(f, warn = FALSE))
s <- grep("^- MEDIUM. \\*\\*The beta families' densities lost digits", x)
e <- grep("^  CLOSED in the round of 2026-12-05 \\(lane parity4\\): all five beta", x)
stopifnot(length(s) == 1L, length(e) == 1L, e > s)
item <- paste(
  "- MEDIUM. **The beta families' densities lose digits with `phi` on the",
  "tape.** `Beta()`, `zero_inflated_beta()`, `zero_one_inflated_beta()` and",
  "`ordbeta()` read `RTMB::dbeta()`, TMB's written-out lgamma() form: 1.0e-11",
  "at phi 1e4, 4.4e-10 at 1e6 and 3.4e-8 at 1e8 against 256 bits, where R's",
  "dbeta() on the same doubles is 7.1e-15, 6.0e-14 and 3.5e-11, so the",
  "objective and log_lik() disagree by up to n times that",
  "(dev/parity4-betadigits.R, seed 20261205). The deviance form at every phi",
  "with R's bd0() series (the round of 2026-12-05) held 1.8e-14 everywhere",
  "but costs 537 tape operations a row against 53, and a `Beta()` fit with",
  "(1 | g) 5.1 times as long at n 10000 (76.86 s against 15.14 s, the same",
  "31 iterations; dev/parity4-prof.R). The user's rule was at most 1.5 times",
  "a fit, so it was reverted. The deviance form without the series and with",
  "Binet's remainder from lgamma() costs 145 operations and 1.44 times, but",
  "lgamma() of a large shape is the same loss again. A form that keeps the",
  "digits at about 1.5 times needs a cheaper Binet remainder or an atomic.",
  "0.87.1's `xbeta()` blend keeps its own form. 0.87.1 follow-up.")
item <- strwrap(item, width = 78, exdent = 2)
x <- c(x[seq_len(s - 1L)], item, x[(e + 1L):length(x)])
i9 <- grep("^  CLOSED in the round of 2026-12-05 \\(lane parity4\\): the Beta\\(\\) and inflated Beta part only", x)
stopifnot(length(i9) == 1L)
x <- x[-i9]
j <- grep("^  families now pay\\. Not done in the round of 2026-12-05 pending the user's$", x)
stopifnot(length(j) == 1L)
x[j] <- "  families cost (5.1 times a fit, above). Not done in the round of"
stopifnot(x[j + 1L] == "  decision on that cost.")
x[j + 1L] <- "  2026-12-05, for that cost."
con <- file(f, "wb"); writeLines(x, con, sep = "\r\n"); close(con)
cat("done\n")
