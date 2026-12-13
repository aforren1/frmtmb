# Reviewer's own join of the lane's [JOIN] rows against baseline-088,
# comparing outcome AND the warning classes, message classes, lost SEs,
# convergence code and se_rel, draw by draw. Base R only (no corpus lib).
rd <- function(f) {
  x <- utils::read.delim(f, colClasses = "character", quote = "",
                         na.strings = character(0), comment.char = "")
  x
}
base <- rd("dev/sedrop-corpus/data/baseline-088.tsv")
new <- rbind(rd("dev/sedrop-out/join-def/results.tsv"),
             rd("dev/sedrop-out/join-ctl/results.tsv"))
sel <- function(x) x[(x$kind == "DEFECT" & as.integer(x$k) <= 4L) |
                       (x$kind == "CONTROL" & as.integer(x$k) == 0L), ]
base <- sel(base); new <- sel(new)
cat("baseline rows", nrow(base), " lane rows", nrow(new), "\n")
cat("DEFECT", sum(base$kind == "DEFECT"), sum(new$kind == "DEFECT"),
    " CONTROL", sum(base$kind == "CONTROL"), sum(new$kind == "CONTROL"), "\n")
cat("lane frmtmb:", unique(new$frmtmb), "\n")
cols <- c("outcome", "warned", "wcls", "mcls", "se_lost", "conv", "status",
          "err_class")
m <- merge(base[, c("id", "kind", "k", cols)], new[, c("id", "kind", "k", cols)],
           by = c("id", "kind", "k"), suffixes = c(".b", ".l"), all = TRUE)
cat("merged", nrow(m), " unmatched", sum(is.na(m$outcome.b) | is.na(m$outcome.l)), "\n")
for (kd in c("DEFECT", "CONTROL")) {
  x <- m[m$kind == kd, ]
  cat("\n==", kd, "\n")
  print(table(base = x$outcome.b, lane = x$outcome.l, useNA = "ifany"))
}
for (cc in cols) {
  d <- m[m[[paste0(cc, ".b")]] != m[[paste0(cc, ".l")]], ]
  cat("\n== differ in", cc, ":", nrow(d), "\n")
  if (nrow(d) && nrow(d) <= 40) {
    print(d[, c("id", "k", paste0(cc, ".b"), paste0(cc, ".l"))], row.names = FALSE)
  }
}
ctl <- m[m$kind == "CONTROL", ]
cat("\ncontrols warned: base", sum(ctl$warned.b == "TRUE"), " lane",
    sum(ctl$warned.l == "TRUE"), "of", nrow(ctl), "\n")
cat("REVIEW JOIN DONE\n")
