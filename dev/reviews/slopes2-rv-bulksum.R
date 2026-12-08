# Summary of dev/reviews/slopes2-rv-bulk.R: per design and arm, the
# default's decision, the fits short of the best arm by more than 1e-4
# (silent = no warning), and whether a fit the base reached moved.
# Usage: Rscript dev/reviews/slopes2-rv-bulksum.R <arm> ... (reads bulk-<arm>.tsv)
arms <- commandArgs(TRUE)
rd <- function(a) {
  x <- read.delim(file.path("dev/reviews/slopes2-rv-out", paste0("bulk-", a, ".tsv")),
                  quote = "", stringsAsFactors = FALSE)
  x$key <- paste(x$design, x$seed)
  x
}
L <- lapply(arms, rd)
names(L) <- arms
b <- L[["base"]]
best <- pmax(b$ll_ref, b$ll_F, na.rm = TRUE)
for (a in arms) {
  m <- match(b$key, L[[a]]$key)
  best <- pmax(best, L[[a]]$ll_D[m], L[[a]]$ll_ref[m], na.rm = TRUE)
}
tol <- 1e-4
cat(sprintf("%-8s %-5s %8s %8s %6s %6s %6s %9s %5s\n", "design", "arm",
            "ratio", "engaged", "short", "silent", "maxgap", "bdmsg", "warn"))
for (dn in unique(b$design)) {
  i <- which(b$design == dn)
  for (a in arms) {
    x <- L[[a]][match(b$key[i], L[[a]]$key), ]
    gap <- best[i] - x$ll_D
    sh <- gap > tol
    r1 <- suppressWarnings(as.numeric(sub(",.*", "", x$ratio)))
    cat(sprintf("%-8s %-5s %8s %8d %6d %6d %8.3g %6d %5d\n", dn, a,
                if (all(is.na(r1))) "NA" else format(stats::median(r1), digits = 3),
                sum(x$as_D), sum(sh, na.rm = TRUE),
                sum(sh & x$w_D == 0, na.rm = TRUE), max(gap, na.rm = TRUE),
                sum(x$bd_D > 0, na.rm = TRUE), sum(x$w_D > 0, na.rm = TRUE)))
  }
  gF <- best[i] - b$ll_F[i]
  cat(sprintf("%-8s %-5s %8s %8s %6d %6d %8.3g %6d %5d\n", dn, "F", "", "",
              sum(gF > tol, na.rm = TRUE), sum(gF > tol & b$w_F[i] == 0, na.rm = TRUE),
              max(gF, na.rm = TRUE), sum(b$bd_F[i] > 0, na.rm = TRUE),
              sum(b$w_F[i] > 0, na.rm = TRUE)))
  gr <- best[i] - b$ll_ref[i]
  cat(sprintf("%-8s %-5s %8s %8s %6d %6s %8.3g\n", dn, "ref", "", "",
              sum(gr > tol, na.rm = TRUE), "", max(gr, na.rm = TRUE)))
}
# fits the change moved: same decision on both arms but different result
if (all(c("base", "lib") %in% arms)) {
  x <- L[["lib"]][match(b$key, L[["lib"]]$key), ]
  samedec <- b$as_D == x$as_D
  cat("\nbase vs lib: decision moved on", sum(!samedec), "of", nrow(b), "\n")
  cat("same decision, par not identical:", sum(samedec & b$par_D != x$par_D), "\n")
  cat("same decision, SE strings differ:", sum(samedec & b$se_D != x$se_D), "\n")
  mv <- which(!samedec)
  if (length(mv)) {
    dd <- data.frame(key = b$key[mv], ratio_b = b$ratio[mv], ratio_l = x$ratio[mv],
                     gap_b = signif(best[mv] - b$ll_D[mv], 3),
                     gap_l = signif(best[mv] - x$ll_D[mv], 3),
                     w_b = b$w_D[mv], w_l = x$w_D[mv], bd_b = b$bd_D[mv],
                     bd_l = x$bd_D[mv], wt_l = substr(x$wt_D[mv], 1, 70))
    print(dd, row.names = FALSE)
  }
  ws <- which(samedec & (b$w_D != x$w_D | b$bd_D != x$bd_D))
  cat("same decision, warnings or boundary message differ:", length(ws), "\n")
}
