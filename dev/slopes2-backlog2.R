# Lane slopes2, fix round: the backlog lines this round changes in the
# lane's own entries, and the items it files. Run once.
p <- "dev/test-backlog.md"
s <- readLines(p)
one <- function(pat) {
  i <- grep(pat, s, fixed = TRUE)
  stopifnot(length(i) == 1L)
  i
}
i <- one("CLOSED in the round of 2026-12-05 (lane slopes2): for the default")
s[i] <- paste0("  CLOSED in the round of 2026-12-05 (lane slopes2): for the ",
               "default, which fits such a slope from up to three starts and ",
               "keeps the best; short of the best of four fits 70 to 21 of 240 ",
               "and 57 to 2 of 120. `autoscale = FALSE` filed below.")
i <- one("  fresh (`dev/slopes2-memo.R`): `joint_root` (sdr_unwhiten(), and")
s[i] <- "  fresh (`dev/slopes2-memo.R`): `joint_root` (sdr_unwhiten()) is"
j <- one("  sdr_centered_joint() for a centered fit) is dense up to")
s[j] <- "  dense up to"
k <- one("- **LOW (unmeasured). predict()'s draws of the group effects of a")
stopifnot(grepl("Not measured.", s[k + 3L], fixed = TRUE))
s <- s[-(k:(k + 3L))]
new <- c(
  "- **LOW. predict()'s draws of the group effects of a centered fit read",
  "  conditional blocks of the mapped joint precision in the user's",
  "  coordinates** (predict_b_drawer()). The lane's review measured the",
  "  conditional variance of b 3.4e-5 off at a year's sd of 0.01, below",
  "  Monte Carlo error; the reader check runs there again and says so",
  "  above 1e-5 of a variance. Drawing in the centered coordinates",
  "  (`Qc`, `K`) would be exact.",
  "- **MEDIUM. A random slope in a block with no intercept stops at a",
  "  lower maximum with no warning.** `y ~ x + (0 + x | g)` with x a dose",
  "  of 5 + 0.1 z and 3 rows at 50 (the review's `noint`,",
  "  `dev/reviews/slopes2-rv-bulk.R`, seeds 1 to 20): short of the best of",
  "  four fits on 16 of 20, all silent, by up to 24.5, before and after",
  "  this round. Such a block cannot be centered exactly (no column absorbs",
  "  the shift), so the default's starts do not run there; a start that",
  "  scales the column by its median absolute deviation would.",
  "- **MEDIUM. The default's starts cost a median of 3.2 times the single",
  "  fit, at worst 6.3 times** (`dev/slopes2-mscost.R`), on every fit with",
  "  a random slope centered exactly, most of which reach the same maximum",
  "  from every start (256 of 360 measured). A cheap detector that a",
  "  second start can matter (a slope sd or a correlation at its limit in",
  "  some coordinates, a bimodal column) would let the others keep the",
  "  single fit; it needs its false-negative rate measured on the sweep of",
  "  `dev/slopes2-ms.R` first.",
  "- **LOW. Short fits left after the default's starts, all warned.** On",
  "  the review's `grby` (a year with 30 percent zeros in each level of",
  "  `gr(g, by = h)`) 5 of 20, up to 2.27 (10 before, 5 silent); on",
  "  `year_zero30` 2 of 40, up to 0.374 (9 before, 5 silent), against the",
  "  best of four fits (`dev/slopes2-mssum.R`).")
s <- append(s, new, after = k - 1L)
writeLines(s, p)
cat("done\n")
