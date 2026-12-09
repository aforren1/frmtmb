# Writes dev/fitcorpus/data/controls-ext.tsv from the c-ext-* case files,
# their references (dev/fitcorpus/data/refs/<id>.meta.tsv) and the check
# run's rows (dev/dcorpus-out/c-check/rows/<id>.tsv), so every cell but
# the note comes from a file.
#   Rscript dev/dcorpus-c-table.R <library>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
.libPaths(c(a[1], fc_user_lib))
notes_file <- "dev/dcorpus-c-notes.tsv"
notes <- if (file.exists(notes_file)) fc_read_tsv(notes_file) else
  data.frame(id = character(0), note = character(0))
files <- list.files("dev/fitcorpus/cases", "^c-ext-.*[.]R$", full.names = TRUE)
rows <- lapply(files, function(f) {
  cs <- fc_load_case(f)
  mf <- file.path("dev/fitcorpus/data/refs", paste0(cs$id, ".meta.tsv"))
  ref <- if (file.exists(mf)) {
    m <- fc_read_tsv(mf)
    if (isTRUE(m$settled)) "SETTLED" else paste("UNSETTLED:", m$why)
  } else "NO REFERENCE"
  rf <- file.path("dev/dcorpus-out/c-check/rows", paste0(cs$id, ".tsv"))
  chk <- ""; sec <- NA_real_
  if (file.exists(rf)) {
    r <- fc_read_tsv(rf)
    tb <- table(r$outcome)
    chk <- paste(names(tb), tb, sep = "=", collapse = " ")
    sec <- round(mean(as.numeric(r$fit_sec) +
                        ifelse(is.na(as.numeric(r$post_sec)), 0,
                               as.numeric(r$post_sec))), 2)
  }
  nt <- notes$note[match(cs$id, notes$id)]
  data.frame(id = cs$id, extension = cs$extension,
             family_group = cs$family_group, re = cs$re, method = cs$method,
             source = cs$source, ref = ref, check_outcome = chk,
             seconds_per_draw = sec, note = ifelse(is.na(nt), "", nt))
})
tab <- do.call(rbind, rows)
tab <- tab[order(tab$extension, tab$id), ]
fc_write_tsv(tab, "dev/fitcorpus/data/controls-ext.tsv")
cat("wrote", nrow(tab), "rows\n")
print(table(tab$extension))
