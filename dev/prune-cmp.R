# Compares corpus arms draw by draw with a base arm.
#   Rscript dev/prune-cmp.R <out-root> <base> <arm> [<arm> ...]
# "worse" ranks outcomes as dev/r2cases-percase.sh does; within one
# outcome, a value more than 1e-3 lower is worse too (an unscored or a
# warned short fit that loses more height).
a <- commandArgs(TRUE)
rk <- c("CORRECT-QUIET" = 0, "WRONG-REFUSED-RIGHTLY" = 0, "CORRECT-WARNED" = 1,
        "CORRECT-REFUSED" = 1, "SE-WRONG-WARNED" = 2, "SHORT-WARNED" = 2,
        "SE-WRONG-SILENT" = 3, "SHORT-SILENT" = 3)
rd <- function(arm) {
  fs <- list.files(file.path(a[1], arm, "rows"), "[.]tsv$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) {
    x <- utils::read.delim(f, colClasses = "character", quote = "")
    x[c("id", "k", "outcome", "gap", "fn_fit", "wcls", "fit_sec")]
  }))
}
num <- function(x) suppressWarnings(as.numeric(x))
b <- rd(a[2])
cat("base", a[2], length(unique(b$id)), "cases", nrow(b), "draws\n")
print(table(b$outcome))
for (arm in a[-(1:2)]) {
  m <- merge(b, rd(arm), by = c("id", "k"), suffixes = c("_b", "_a"))
  dr <- rk[m$outcome_a] - rk[m$outcome_b]
  dv <- num(m$fn_fit_a) - num(m$fn_fit_b)
  m$dv <- signif(dv, 4)
  worse <- (dr > 0) %in% TRUE | ((dr == 0 | is.na(dr)) & dv > 1e-3) %in% TRUE
  better <- (dr < 0) %in% TRUE | ((dr == 0 | is.na(dr)) & dv < -1e-3) %in% TRUE
  unr <- is.na(dr) & m$outcome_a != m$outcome_b & !worse & !better
  wc <- !worse & !better & !unr & (m$wcls_a != m$wcls_b) %in% TRUE
  cat(sprintf(paste("\n== %s: %d draws, worse %d, better %d, unranked %d,",
                    "warning class only %d; fit time %.0f s against %.0f s\n"),
              arm, nrow(m), sum(worse), sum(better), sum(unr), sum(wc),
              sum(num(m$fit_sec_a), na.rm = TRUE),
              sum(num(m$fit_sec_b), na.rm = TRUE)))
  for (w in c("worse", "better", "unr", "wc")) {
    x <- m[get(w), ]
    if (!nrow(x)) next
    x$ch <- paste(x$outcome_b, "->", x$outcome_a)
    if (w == "wc") x$ch <- paste(x$ch, "[", x$wcls_b, "=>", x$wcls_a, "]")
    for (id in unique(x$id)) {
      y <- x[x$id == id, ]
      cat(sprintf("  %-7s %-26s k %-10s dv %-24s %s\n", w, id,
                  paste(y$k, collapse = ","),
                  paste(range(y$dv), collapse = " to "),
                  paste(unique(y$ch), collapse = " | ")))
    }
  }
}
