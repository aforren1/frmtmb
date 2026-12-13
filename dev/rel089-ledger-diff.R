# The ported brms ledgers (bin 1 and bin 2) at bb39de74 (0.88.0), as the
# lanes left them merged, and as regenerated on the merged build of 0.89.0:
# outcome counts, rows only in one, and every shared row whose outcome,
# class or reason moved. Same brms release (2.24.0), so ids match as
# they are. Adapted from dev/rel088-ledger-diff.R.
#   Rscript dev/rel089-ledger-diff.R > dev/rel089-log/ledger-diff.txt
rd <- function(f) utils::read.delim(f, quote = "", colClasses = "character",
                                    na.strings = NULL)
L <- "dev/rel089-log"
for (bin in c("brmsport-ledger", "brmsport-bin2-ledger")) {
  a <- rd(file.path(L, paste0(bin, "-before.tsv")))
  m <- rd(file.path(L, paste0(bin, "-lanes.tsv")))
  b <- rd(file.path("dev", paste0(bin, ".tsv")))
  cat("\n##", bin, "\n\ncolumns:", paste(names(b), collapse = ", "), "\n")
  key <- intersect(c("id", "file", "line"), names(b))
  k <- function(x) do.call(paste, c(x[key], sep = ":"))
  oc <- intersect(c("outcome", "class", "reason", "verdict"), names(b))
  cat("rows: 0.88.0", nrow(a), " lanes merged", nrow(m), " 0.89.0", nrow(b),
      "\n")
  if ("outcome" %in% names(b)) {
    print(rbind(`0.88.0` = table(factor(a$outcome, unique(b$outcome))),
                lanes = table(factor(m$outcome, unique(b$outcome))),
                `0.89.0` = table(factor(b$outcome, unique(b$outcome)))))
  }
  for (pair in list(list("0.88.0", a), list("lanes merged", m))) {
    x <- pair[[2]]
    cat("\nagainst", pair[[1]], ": only before", sum(!k(x) %in% k(b)),
        "; only after", sum(!k(b) %in% k(x)), "\n")
    for (id in setdiff(k(x), k(b))) cat("  only before:", id, "\n")
    for (id in setdiff(k(b), k(x))) cat("  only after:", id, "\n")
    sh <- intersect(k(x), k(b))
    xa <- x[match(sh, k(x)), oc, drop = FALSE]
    xb <- b[match(sh, k(b)), oc, drop = FALSE]
    # the reason text alone moving is a re-wording (provenance: lane
    # names and dev/ paths taken out of the hand-written verdicts)
    oc2 <- intersect(c("outcome", "class"), oc)
    big <- apply(xa[, oc2, drop = FALSE] != xb[, oc2, drop = FALSE], 1, any)
    rs <- which(apply(xa != xb, 1, any) & !big)
    cat("  shared rows whose reason text alone moved:", length(rs), "\n")
    if (length(rs)) {
      cat("    e.g.", sh[rs[1]], ":", xa[rs[1], "reason"], " -> ",
          xb[rs[1], "reason"], "\n")
    }
    mv <- which(big)
    cat("  shared rows whose outcome or class moved:", length(mv), "\n")
    for (i in mv) {
      cat("   ", sh[i], ":", paste(oc, xa[i, ], sep = "=", collapse = " | "),
          " -> ", paste(xb[i, ], collapse = " | "), "\n")
    }
  }
}
cat("LEDGER DIFF DONE\n")
