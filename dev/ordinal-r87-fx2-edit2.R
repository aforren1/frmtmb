# Lane ordinal, fix round 2 (short check LOW B): the stale acat("cloglog") one-step claims.
r <- function(f, a, b) {
  s <- paste(readLines(f), collapse = "\n")
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1, gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
}
W <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/"
r(paste0(W, "tests/testthat/test-ordinal-tails.R"),
"      # the one-step density reads the same values where every category
      # is a double (acat(\"cloglog\") from eta = 1000 has categories
      # below -1.8e308); the hurdle has no one-step density",
"      # the one-step density reads the same values, at the etas where
      # every category's log probability is a double; the hurdle has no
      # one-step density")
r(paste0(W, "dev/reviews/2026-12-03-ordinal-fix.md"),
"- acat OSA (`acat_general_lp()`): finite except where another category
  is below -1.8e308 (acat(\"cloglog\") at eta >= 1000). This is filed in
  the backlog.",
"- acat OSA (`acat_general_lp()`): partial sums of finite log odds.")
r(paste0(W, "dev/ordinal-findings.md"),
"- OSA for acat(\"cloglog\") at eta >= 1000 (4 points), where the other
  categories' log probabilities are below -1.8e308; the data path is
  finite there.
", "")
cat("E DONE\n")
