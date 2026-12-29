# One corpus case with some fit paths off.
#   Rscript dev/prune-run.R <lib> <out-dir> <id> <none|all|path,path>
# run.R does the fitting and the scoring; FC_MAX_DRAWS caps the draws.
# Writes <out-dir>/calls/<id>.tsv: the calls of each path over the draws.
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
source("dev/prune-lib.R")
pr_install(pr_arg(a[4]))
commandArgs <- function(trailingOnly = FALSE) c(a[1:3], "0")
source("dev/fitcorpus/run.R", local = new.env(parent = globalenv()))
dir.create(file.path(a[2], "calls"), showWarnings = FALSE, recursive = TRUE)
fc_write_tsv(data.frame(id = a[3], path = pr_paths, calls = vapply(pr_paths,
  function(p) pr_calls[[p]] %||% 0L, 0L)),
  file.path(a[2], "calls", paste0(a[3], ".tsv")))
