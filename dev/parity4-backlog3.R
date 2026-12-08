# Fix round of lane parity4 (review of 2026-12-06): the gp one-position
# level is refused, not fitted (M1); the bf() repeat of a body-defined
# parameter is replaced too (M2). Keeps CRLF.
f <- "dev/test-backlog.md"
x <- sub("\r$", "", readLines(f, warn = FALSE))
s <- grep("^- LOW. [*][*]`gp[(]x, by = g, scale = FALSE[)]` with a one-value level stops at false$", x)
stopifnot(length(s) == 1L, x[s + 4L] == "  no data. brms samples it from its prior. Owner: gp.")
item <- strwrap(paste(
  "- MEDIUM. **`gp(x, by = g, scale = FALSE)` cannot fit a level with one",
  "distinct position; it is refused by name.** brms 2.24.0 fits the model",
  "(its standata() has Nsubgp_1 = 15 15 1) from the length scale's prior.",
  "With the one-position block's 1 x 1 shape kept on the tape, the fit ran",
  "and was only its start point (review of 2026-12-06,",
  "dev/reviews/parity4-rv-gp.R and parity4-rv-misc.R, seed 1, the",
  "backlog's reproducer): the start the fit hands to nlminb has level c's",
  "log length scale at -Inf, as the block's one distance is 0, where the",
  "objective's template has 0 and is finite there (31.32425, gradient",
  "finite); nlminb stopped after 1 iteration and 2 evaluations at false",
  "convergence (8), every sdgp at its start 1.33 with NaN standard errors,",
  "lscale(c) 0, and levels a and b, with 15 distinct positions each, never",
  "fitted. So the -Inf comes from the gp start of a zero-distance block,",
  "not from the likelihood. With level c at x = 4, 5, 6 the fit converges",
  "(code 0, logLik 11.9095504466) on 0.87.1 and the lane alike. Support",
  "needs a start that leaves a one-position block's length scale finite",
  "and a likelihood with no information on it handled (a fixed or profiled",
  "length scale, or a refusal kept for maximum likelihood). Owner: gp;",
  "recheck after the gp start rewrite of the round of 2026-12-05."),
  width = 78, exdent = 2)
x <- c(x[seq_len(s - 1L)], item, x[(s + 5L):length(x)])
i <- grep("^  CLOSED in the round of 2026-12-05 [(]lane parity4[)]: gp_corr[(][)] keeps a one-position", x)
stopifnot(length(i) == 1L)
x[i] <- paste0("  CLOSED in the round of 2026-12-05 (lane parity4): the one-position ",
               "level is refused before the fit, naming the term and the level; ",
               "fitting it is filed MEDIUM in this round.")
j <- grep("^  CLOSED in the round of 2026-12-05 [(]lane parity4[)]: a repeated parameter replaces", x)
stopifnot(length(j) == 1L)
x[j] <- paste0("  CLOSED in the round of 2026-12-05 (lane parity4): a repeated parameter, ",
               "one an nlf() body defines included, replaces the earlier one with ",
               "brms 2.24.0's message, which names each replaced definition.")
con <- file(f, "wb"); writeLines(x, con, sep = "\r\n"); close(con)
cat("done\n")
