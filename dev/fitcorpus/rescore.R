# Scores a run again from its results.tsv and the current references,
# without fitting: each draw's SE fields from the SEs it stored (se_pkg)
# against the references' se_use, the reference flags from the meta
# files, then fc_classify(). Writes <out-file> (the rescored rows) and
# prints every case whose outcome changes.
#   Rscript dev/fitcorpus/rescore.R <results.tsv> <out-file>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
r <- fc_read_tsv(a[1])
refdir <- file.path(fc_root(), "data", "refs")
lg <- function(x) x %in% c(TRUE, "TRUE")
num <- function(x) suppressWarnings(as.numeric(x))
meta_of <- list()
tab_of <- list()
for (id in unique(r$id)) {
  mf <- file.path(refdir, paste0(id, ".meta.tsv"))
  tf <- file.path(refdir, paste0(id, ".tsv"))
  meta_of[[id]] <- if (file.exists(mf)) fc_read_tsv(mf)
  tab_of[[id]] <- if (file.exists(tf)) fc_read_tsv(tf)
}
old <- r$outcome
for (i in seq_len(nrow(r))) {
  m <- meta_of[[r$id[i]]]
  if (is.null(m)) next
  r$ref_settled[i] <- lg(m$settled)
  r$value_settled[i] <- lg(m$value_settled)
  r$se_settled[i] <- lg(m$se_settled)
  r$se_scored[i] <- !identical(as.character(m$se_scored), "FALSE")
  sp_txt <- r$se_pkg[i]
  tb <- tab_of[[r$id[i]]]
  if (!is.na(sp_txt) && nzchar(sp_txt) && !is.null(tb$se_use)) {
    kv <- strsplit(strsplit(sp_txt, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
    sp <- stats::setNames(num(vapply(kv, `[`, "", 2)),
                          vapply(kv, `[`, "", 1))
    sr <- stats::setNames(num(tb$se_use), tb$key)
    kk <- intersect(names(sp), names(sr))
    kk <- kk[!is.na(sr[kk])]
    s <- sp[kk]; f <- sr[kk]
    lost <- !is.finite(s)
    both <- is.finite(s) & is.finite(f) & f > 0
    r$se_keys_scored[i] <- length(kk)
    r$se_rel[i] <- if (any(both)) max(abs(s[both] / f[both] - 1)) else NA
    r$se_lost_wrong[i] <- paste(kk[lost & is.finite(f)], collapse = ";")
    r$se_finite_wrong[i] <- paste(kk[!lost & is.infinite(f)], collapse = ";")
  }
  row <- as.list(r[i, ])
  row$warned <- lg(row$warned)
  row$no_max <- lg(row$no_max)
  row$value_settled <- lg(row$value_settled)
  row$se_settled <- lg(row$se_settled)
  row$se_scored <- !identical(as.character(row$se_scored), "FALSE")
  row$gap <- num(row$gap)
  row$short_floor <- num(row$short_floor)
  row$se_rel <- num(row$se_rel)
  r$outcome[i] <- fc_classify(row)
}
fc_write_tsv(r, a[2])
ch <- unique(r$id[r$outcome != old])
cat(sprintf("RESCORE: %d rows; %d rows change outcome in %d cases\n",
            nrow(r), sum(r$outcome != old), length(ch)))
for (id in ch) {
  i <- r$id == id
  cat(sprintf("%-32s %s | %s\n", id,
              paste(names(table(old[i])), table(old[i]), sep = "=",
                    collapse = " "),
              paste(names(table(r$outcome[i])), table(r$outcome[i]),
                    sep = "=", collapse = " ")))
}
