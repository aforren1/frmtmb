# Reviewer: d-nl-ridge-weakprior and d-gp-hsgp-sigz silent draws: gap vs Newton decrement, g_opt, eig.
base <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv", stringsAsFactors = FALSE)
for (id in c("d-nl-ridge-weakprior", "d-gp-hsgp-sigz", "d-gp-hbypois", "d-alias-ri-reml")) {
  P <- read.delim(sprintf("dev/dcert-1b/probe/%s.tsv", id), stringsAsFactors = FALSE)
  m <- merge(P[, c("k", "nd", "eig_min_rel", "g_opt", "ss3_gain", "ss3w_gain")],
             base[base$id == id, c("k", "outcome", "gap", "short_floor", "warned")], by = "k")
  cat("==", id, "\n"); print(m, digits = 3, row.names = FALSE)
}
