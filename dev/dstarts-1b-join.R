# Lane dstarts, phase 1b, item 5 (the join): one case, every draw, with the
# 54 paths traced (dev/dstarts-1b-lib.R). Each draw is classified as the
# corpus baseline classifies it (run.R's run_draw), and compared with the
# baseline row of the same draw.
#   Rscript dev/dstarts-1b-join.R <out-dir> <case-id>
# Writes <out-dir>/join/<id>.tsv.
a <- commandArgs(TRUE)
out <- a[1]; id <- a[2]
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
tr <- ds_trace_install()
cat("traced", length(tr), "of", length(ds_paths) + length(ds_extra), "\n")
cs <- ds_wrap_fit(cs)
ref <- read_ref(cs$id)
dir.create(file.path(out, "join"), showWarnings = FALSE, recursive = TRUE)
rows <- list()
nd <- min(cs$draws, suppressWarnings(as.integer(Sys.getenv("DS_MAX_DRAWS", cs$draws))))
for (k in seq_len(nd) - 1L) {
  ds_reset()
  r <- ds_run(cs, k, ref)
  b <- ds_base(cs$id, k)
  rows[[length(rows) + 1L]] <- data.frame(
    id = cs$id, kind = cs$kind, k = k, outcome = r$outcome,
    base_outcome = if (nrow(b)) b$outcome else NA,
    gap = r$gap %||% NA, base_gap = if (nrow(b)) b$gap else NA,
    fn_fit = r$fn_fit %||% NA,
    fn_diff = if (nrow(b) && is.numeric(r$fn_fit %||% NULL))
      r$fn_fit - as.numeric(b$fn_fit) else NA,
    warned = isTRUE(r$warned), wcls = r$wcls %||% NA,
    fit_sec = r$fit_sec %||% NA,
    value_settled = isTRUE(r$value_settled),
    ds_trace = ds_trace_string(),
    ds_warn = paste(ds_env$warn, collapse = ";"),
    mechanism = cs$mechanism %||% "", stringsAsFactors = FALSE)
  cat(sprintf("%s k=%d %s (base %s)\n", cs$id, k, r$outcome,
              rows[[length(rows)]]$base_outcome))
}
fc_write_tsv(do.call(rbind, rows), file.path(out, "join", paste0(id, ".tsv")))
cat("JOIN CASE DONE", id, "\n")
