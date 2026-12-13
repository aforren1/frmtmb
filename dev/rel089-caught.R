# Which check of the 0.89.0 certificate catches each of the 197 DEFECT
# draws that 0.88.0 fitted wrong with no warning (baseline-088.tsv,
# SHORT-SILENT and SE-WRONG-SILENT): each is fitted again on the build
# named, and its certificate level, the reasons of its warnings and the
# flat test's reading are written out.
#   Rscript dev/rel089-caught.R <libs separated by ;> <out.tsv>
# Run from the release tree's root.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/lib.R")
base <- fc_read_tsv("dev/fitcorpus/data/baseline-088.tsv")
pick <- base[base$kind == "DEFECT" &
               base$outcome %in% c("SHORT-SILENT", "SE-WRONG-SILENT"), ]
cat("draws:", nrow(pick), " cases:", length(unique(pick$id)), "\n")
rows <- list()
for (i in unique(pick$id)) {
  cs <- fc_load_cases(i)[[1]]
  for (k in as.integer(pick$k[pick$id == i])) {
    w <- character(0)
    f <- tryCatch(withCallingHandlers(cs$fit(fc_draw_data(cs, k)),
      warning = function(x) {
        r <- ns$cert_reason(x)
        w <<- c(w, paste0(sub("^frmtmb_", "", class(x)[1L]),
                          if (length(r)) paste0("{", paste(r, collapse = "+"), "}")))
        invokeRestart("muffleWarning")
      },
      message = function(x) invokeRestart("muffleMessage")),
      error = function(e) e)
    if (inherits(f, "error")) {
      rows[[length(rows) + 1L]] <- data.frame(id = i, k = k, level = "error",
        warnings = conditionMessage(f), flat_run = NA, flat_ratio = NA,
        flat_coords = NA)
      next
    }
    fl <- f$cert$evidence$flat
    rows[[length(rows) + 1L]] <- data.frame(
      id = i, k = k, level = f$cert$level,
      warnings = paste(w, collapse = ";"),
      flat_run = isTRUE(fl$run), flat_ratio = signif(fl$ratio %||% NA_real_, 3),
      flat_coords = fl$coords %||% NA_character_)
    cat(i, k, f$cert$level, paste(w, collapse = ";"), "\n")
  }
}
out <- do.call(rbind, rows)
fc_write_tsv(out, a[2])
cat("\n== level by case\n")
print(table(out$id, out$level))
cat("\n== warnings by case\n")
print(table(paste(out$id, ifelse(nzchar(out$warnings), out$warnings, "(none)"))))
cat("CAUGHT DONE\n")
