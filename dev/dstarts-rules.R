# Lane dstarts, punch round 1: the rules by which a later point replaces
# a fit, read off the `concludes` column of
# dev/design-d089/dstarts-inventory.tsv. Each rule is a pattern in that
# column (the patterns are typed here; which paths carry each rule is
# generated). Prints one line per rule with its paths, the number of
# rules that at least one path carries, and the paths that move a fit and
# match no rule (so that a missed rule shows).
# Run: Rscript dev/dstarts-rules.R  (after dev/dstarts-merge.R)
inv <- read.delim("dev/design-d089/dstarts-inventory.tsv",
                  stringsAsFactors = FALSE, quote = "", comment.char = "")
rules <- list(
  c("any decrease (strict, or a tie kept)",
    "strictly below|strict <|<= opt[$]objective|objective <= best|v < best_v|strictly lower|objective <= opt"),
  c("1e-10 relative", "1e-10"),
  c("1e-8 relative", "1e-8 [*x] max"),
  c("Newton step: predicted gain > 1e-6 x fs", "1e-6 x fs"),
  c("grad_tol (1e-3) absolute", "- grad_tol|more than grad_tol|gains more than grad_tol|by more than grad_tol"),
  c("grad_tol x mean case weight", "mean case weight"),
  c("nl_probe_gain = max(1e-2, 1e-9 |f|)", "nl_probe_gain"),
  c("quad_settle_tol = 1e-5 absolute", "quad_settle_tol"),
  c("10 x the tape noise (route (b))", "se_noise_mult"),
  c("grad_tol^2 x max(|ll0|, 1) (hmm_starts)", "grad_tol\\^2"),
  c("min(conv_at_max_tol = 2e-5, grad_tol) plus 1e-12 relative (ald_polish)",
    "conv_at_max_tol"),
  c("restart relabel: rel.tol x max(1, |f|) and x.tol move", "restart_rel_tol"),
  c("importance re-anchoring ends: move < imp_move_tol = 1e-3", "imp_move_tol"),
  c("tier before likelihood (mixture degeneracy tiers)", "[Tt]ier"))
short <- sub("^frmtmb::", "", inv$key)
hit <- sapply(rules, function(r) grepl(r[2], inv$concludes, perl = TRUE))
colnames(hit) <- vapply(rules, `[`, "", 1)
cat("RULES (rule: paths whose concludes column states it)\n")
for (j in seq_along(rules))
  cat(sprintf("%2d. %s: %s\n", j, rules[[j]][1],
              paste(short[hit[, j]], collapse = ", ")))
cat("\nrules carried by at least one path:", sum(colSums(hit) > 0), "of",
    length(rules), "\n")
moving <- inv$group %in% c("G2", "G3", "G4", "G5", "G6", "G7", "G8")
cat("paths of G2 to G8 that match no rule:",
    paste(short[moving & rowSums(hit) == 0], collapse = ", "), "\n")
cat("paths that carry more than one rule:",
    paste(short[rowSums(hit) > 1], collapse = ", "), "\n")
