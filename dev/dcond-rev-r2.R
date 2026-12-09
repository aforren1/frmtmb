# Reviewer re-check 2 (d089 dcond): read harvest2 detail for
# mixture-starts#34 before (run3-pre-punch2) and after the zero-difference
# fix, and count, over the whole third harvest, "flat" directions whose
# eigenvalue is large against the system's largest and repeats (the
# pattern of the design-offset #18/#20 full-scan failure, which would let
# a system read "resolved" with a direction it could not measure).
options(width = 200)
show34 <- function(f, lab) {
  if (!file.exists(f)) { cat(lab, "missing", f, "\n"); return(invisible()) }
  h <- readRDS(f); d <- h$detail[["test-mixture-starts#34"]]
  cat("\n==", lab, f, "\n")
  for (s in c("units", "optimizer", "white_start")) {
    x <- d[[s]]; if (is.null(x)) { cat(s, ": none\n"); next }
    print(cbind(system = s, x[nrow(x) - 0:1, c("k", "lambda", "c", "u", "s", "path", "verdict", "repeats")]))
  }
}
pre <- Sys.glob("dev/dcond-out/run3-pre-punch2/*mixture*")
cat("pre-punch2 files:", pre, "\n")
for (f in pre) if (grepl("rds$", f)) show34(f, "before")
show34("dev/dcond-out/harvest2/test-mixture-starts.R.rds", "after")

fs <- sort(Sys.glob("dev/dcond-out/harvest2/*.rds"))
n_flat <- 0; sus <- list()
for (f in fs) {
  h <- readRDS(f)
  for (id in names(h$detail)) for (s in names(h$detail[[id]])) {
    d <- h$detail[[id]][[s]]
    if (!is.data.frame(d) || !nrow(d)) next
    fl <- d$verdict == "flat"; n_flat <- n_flat + sum(fl)
    big <- fl & abs(d$lambda) > 1e-6 * max(abs(d$lambda)) & abs(d$lambda) > 100 * d$R &
      (d$repeats %in% TRUE | s == "package")
    if (any(big)) sus[[length(sus) + 1]] <- data.frame(id = id, system = s, k = d$k[big],
      lambda = signif(d$lambda[big], 3), c = signif(d$c[big], 3), u = signif(d$u[big], 3),
      rel = signif(abs(d$lambda[big]) / max(abs(d$lambda)), 2))
  }
}
S <- if (length(sus)) do.call(rbind, sus) else NULL
cat("\nflat directions in harvest2:", n_flat, "\n")
cat("flat with |lambda| > 1e-6 max and > 100 R and repeating:", if (is.null(S)) 0 else nrow(S),
    " in fits:", if (is.null(S)) 0 else length(unique(S$id)), "\n")
if (!is.null(S)) {
  cat("by system:\n"); print(table(S$system))
  cat("with |lambda| > 1e-3 max:", sum(S$rel > 1e-3), " fits:", length(unique(S$id[S$rel > 1e-3])), "\n")
  print(utils::head(S[order(-S$rel), ], 25), row.names = FALSE)
}
saveRDS(S, "dev/dcond-rev-r2.rds")
cat("DONE\n")
