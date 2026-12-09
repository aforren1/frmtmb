# Lane dstarts, phase 1b, item 5 ("decides"): one case, the planned draws
# (decide-plan.tsv), each fitted once as it is ("on") and once per planned
# switch with that path's body replaced by its input (ds_disable(),
# "off"), in one process, untraced. Both are classified as the corpus
# baseline classifies a draw.
#   Rscript dev/dstarts-1b-decide.R <out-dir> <case-id>
# Writes <out-dir>/decide/<id>.tsv.
a <- commandArgs(TRUE); out <- a[1]; id <- a[2]
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
P <- fc_read_tsv(file.path(out, "decide-plan.tsv"))
P <- P[P$id == id, ]
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
ref <- read_ref(id)
dir.create(file.path(out, "decide"), showWarnings = FALSE, recursive = TRUE)
rows <- list()
# a first fit in a fresh process pays for loading and byte compiling:
# one warm-up fit, discarded, so that "on" and "off" times compare
invisible(ds_run(cs, min(P$k), ref))
for (k in sort(unique(P$k))) {
  on <- ds_run(cs, k, ref)
  for (sw in P$switch[P$k == k]) {
    ds_disable(sw)
    off <- tryCatch(ds_run(cs, k, ref), finally = ds_restore())
    rows[[length(rows) + 1L]] <- data.frame(
      id = id, kind = cs$kind, k = k, switch = sw,
      on = on$outcome, off = off$outcome,
      gap_on = on$gap %||% NA, gap_off = off$gap %||% NA,
      fn_on = on$fn_fit %||% NA, fn_off = off$fn_fit %||% NA,
      sec_on = on$fit_sec %||% NA, sec_off = off$fit_sec %||% NA,
      wcls_on = on$wcls %||% NA, wcls_off = off$wcls %||% NA,
      err_off = off$err_msg %||% NA, stringsAsFactors = FALSE)
    cat(sprintf("%s k=%d %-20s on %s off %s\n", id, k, sw, on$outcome,
                off$outcome))
  }
}
fc_write_tsv(do.call(rbind, rows), file.path(out, "decide", paste0(id, ".tsv")))
cat("DECIDE CASE DONE", id, "\n")
