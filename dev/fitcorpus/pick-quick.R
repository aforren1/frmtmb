# Picks the quick subset from a run's per-case table and writes
# data/quick.tsv (id, why). For every outcome class the run saw, the two
# cheapest cases that showed it in any draw; then every case whose draws
# take more than one outcome; then the cheapest scored
# control of each family group and of each extension. The estimated wall
# time (20 draws at the case's median fit time, times 2 for summary(),
# diagnose() and the reference gaps, on two processes) is printed.
#   Rscript dev/fitcorpus/pick-quick.R <out-dir>
# Run from the worktree root, after summarize.R wrote <out-dir>/per-case.tsv.
out <- commandArgs(TRUE)[1]
source("dev/fitcorpus/lib.R")
pc <- fc_read_tsv(file.path(out, "per-case.tsv"))
pc$cost <- pmax(as.numeric(pc$fit_sec_med), 0.05) * as.numeric(pc$draws)
pick <- list()
add <- function(ids, why) {
  for (i in ids) if (is.null(pick[[i]])) pick[[i]] <<- why
}
for (o in fc_outcomes) {
  has <- pc[grepl(paste0("(^| )", o, "="), pc$outcomes), ]
  if (!nrow(has)) next
  add(head(has$id[order(has$cost)], 2), paste("outcome", o))
}
# every case whose draws take more than one outcome: the stability check
add(pc$id[pc$unstable %in% c(TRUE, "TRUE")], "outcome changes with the ulp draw")
ctl <- pc[pc$kind == "CONTROL" & pc$majority != "UNSCORED", ]
for (g in unique(ctl$family_group)) {
  x <- ctl[ctl$family_group == g, ]
  add(x$id[which.min(x$cost)], paste("family group", g))
}
for (e in unique(ctl$extension)) {
  x <- ctl[ctl$extension == e, ]
  add(x$id[which.min(x$cost)], paste("extension", e))
}
q <- data.frame(id = names(pick), why = unlist(pick))
fc_write_tsv(q, file.path(fc_root(), "data", "quick.tsv"))
est <- sum(pc$cost[match(q$id, pc$id)]) * 2 / 2 / 60
cat(sprintf("QUICK: %d cases, estimated %.1f min on two processes\n",
            nrow(q), est))
