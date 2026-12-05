# The verdict moves of the 0.87.0 consolidation (brms 2.24.0) in bin 2
# of the ported brms suite, as dev/rel072-bin2-moves.R and its successors
# made them: dev/brmsport-bin2-verdicts-2p.R sources this after the
# earlier moves and before it writes its two manual tables. First run on
# the merged build: the ledger stopped on "VALUE CHECK HOLDS but has
# manual verdict" for exactly these two rows.
#
# Returns function(X, kind): kind "2p" edits the row verdicts, kind
# "values" the value-check verdicts.
function(X, kind) {
  drop <- function(X, ids) {
    stopifnot(all(ids %in% X$id))
    cat("bin-2", kind, "verdicts removed (now hold):", ids, "\n")
    X[!X$id %in% ids, , drop = FALSE]
  }
  if (kind == "values") {
    # log_lik:462 (cumulative at tied thresholds) and log_lik:478 (the
    # empty hurdle_cumulative category) were divergences in the cells
    # where one side was NaN. On the merged build with brms 2.24.0, whose
    # ordinal log densities changed (#1962), the value checks hold
    X <- drop(X, c("log_lik:462", "log_lik:478"))
  }
  X
}
