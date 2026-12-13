# Lane cert: the draws of the [JOIN] sample whose verdict changed under the
# user's rule of 2026-12-10 (any non-zero code measured at the maximum is
# certified): the run before it against the run after it, draw by draw,
# with the corpus's distance from the maximum.
#   Rscript dev/cert-d2-diff.R <out-before> <out-after>
source("dev/cert-corpus/lib.R")
a <- commandArgs(TRUE)
old <- fc_read_tsv(file.path(a[1], "results.tsv"))
new <- fc_read_tsv(file.path(a[2], "results.tsv"))
key <- function(x) paste(x$id, x$k)
m <- match(key(old), key(new))
cat("rows before", nrow(old), " after", nrow(new), " unmatched",
    sum(is.na(m)), "\n")
has_short <- function(w) grepl("frmtmb_cert_short", as.character(w))
s0 <- has_short(old$wcls)
s1 <- has_short(new$wcls[m])
ch <- (as.character(old$wcls) != as.character(new$wcls[m])) %in% TRUE |
  (as.character(old$outcome) != as.character(new$outcome[m])) %in% TRUE |
  (as.character(old$mcls) != as.character(new$mcls[m])) %in% TRUE
cat("draws whose conditions or outcome changed:", sum(ch), "\n")
if (any(ch)) {
  print(data.frame(id = old$id[ch], k = old$k[ch], conv = new$conv[m][ch],
                   gap = signif(as.numeric(new$gap[m][ch]), 4),
                   out_before = old$outcome[ch], out_after = new$outcome[m][ch],
                   wcls_before = old$wcls[ch], wcls_after = new$wcls[m][ch],
                   mcls_after = new$mcls[m][ch]), right = FALSE)
}
gone <- s0 & !s1
short_now_quiet <- gone & grepl("^SHORT", as.character(new$outcome[m]))
cat("draws that lost their short warning:", sum(gone), "\n")
cat("CERTIFIED-SHORT", sum(short_now_quiet), "\n")
