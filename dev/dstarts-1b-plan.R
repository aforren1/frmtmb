# Lane dstarts, phase 1b: the sample of the "decides" runs, from the join.
# For each switch of ds_switch (dev/dstarts-1b-lib.R), the draws where one
# of its functions ACTED in the join (or, for a switch whose functions
# record no act, where they ran): every DEFECT and NOREPRO case where it
# acted, its first 3 such draws; and CONTROL cases where it acted, its
# first such draw, at most 15 cases drawn with set.seed(20261211).
#   Rscript dev/dstarts-1b-plan.R <out-dir>
# Writes <out-dir>/decide-plan.tsv (id, k, switch).
a <- commandArgs(TRUE); out <- a[1]
source("dev/dstarts-1b-lib.R")
fs <- list.files(file.path(out, "join"), "[.]tsv$", full.names = TRUE)
J <- do.call(rbind, lapply(fs, function(f) {
  x <- fc_read_tsv(f); x[] <- lapply(x, as.character); x }))
parse_tr <- function(s) {
  if (is.na(s) || !nzchar(s)) return(NULL)
  p <- strsplit(strsplit(s, ";", fixed = TRUE)[[1]], "[=/]")
  data.frame(fn = vapply(p, `[`, "", 1),
             calls = as.integer(vapply(p, `[`, "", 2)),
             acted = as.integer(vapply(p, `[`, "", 3)), stringsAsFactors = FALSE)
}
# functions whose act decides the switch's sample; run-only ones use calls
signal <- list(autoscale = "autoscale_decide",
               autoscale_starts = "autoscale_starts",
               nl_fit_off_saddle = "nl_fit_off_saddle",
               restart_loop = "restart_result")
runonly <- c("nl_fit_off_saddle")
plan <- list()
set.seed(20261211)
for (sw in names(ds_switch)) {
  fns <- signal[[sw]] %||% ds_switch[[sw]]
  hit <- vapply(seq_len(nrow(J)), function(i) {
    t <- parse_tr(J$ds_trace[i]); if (is.null(t)) return(FALSE)
    t <- t[t$fn %in% fns, ]
    if (!nrow(t)) return(FALSE)
    if (sw %in% runonly) any(t$calls > 0) else any(t$acted > 0)
  }, NA)
  H <- J[hit, c("id", "kind", "k")]
  if (!nrow(H)) next
  H$k <- as.integer(H$k)
  H <- H[order(H$id, H$k), ]
  d <- do.call(rbind, lapply(split(H, H$id), function(x) {
    if (x$kind[1] == "CONTROL") x[1, ] else x[seq_len(min(3, nrow(x))), ]
  }))
  ctl <- unique(d$id[d$kind == "CONTROL"])
  if (length(ctl) > 15) {
    keep <- sample(ctl, 15)
    d <- d[d$kind != "CONTROL" | d$id %in% keep, ]
  }
  d$switch <- sw
  plan[[sw]] <- d[, c("id", "k", "switch", "kind")]
  cat(sprintf("%-22s acted draws %4d in %3d cases; sample %3d draws\n", sw,
              nrow(H), length(unique(H$id)), nrow(d)))
}
P <- do.call(rbind, plan)
fc_write_tsv(P, file.path(out, "decide-plan.tsv"))
cat("PLAN DONE", nrow(P), "runs over", length(unique(P$id)), "cases\n")
