# Review of lane slopes2: threshold-free alternatives on the bulk sweep.
# "two" = the better of the plain start (base F) and the standardized
# pre-fit (lib1 D, engaged on every qualifying column); "rob" = engaged on
# every column with median/MAD centering. Short = more than 1e-3 below the
# best of every arm and twin (the lane's own cut).
rd <- function(a) {
  x <- read.delim(file.path("dev/reviews/slopes2-rv-out", paste0("bulk-", a, ".tsv")),
                  quote = "", stringsAsFactors = FALSE)
  x[order(x$design, x$seed), ]
}
b <- rd("base"); l <- rd("lib"); l1 <- rd("lib1"); r <- rd("rob")
stopifnot(identical(b$seed, r$seed), identical(b$design, r$design))
best <- pmax(b$ll_ref, b$ll_F, b$ll_D, l$ll_D, l$ll_ref, l1$ll_D, l1$ll_ref,
             r$ll_D, r$ll_ref, na.rm = TRUE)
two <- pmax(b$ll_F, l1$ll_D, na.rm = TRUE)
arms <- list(base = b$ll_D, lib = l$ll_D, lib1 = l1$ll_D, rob = r$ll_D, two = two)
cat(sprintf("%-8s", "design"), sprintf("%14s", names(arms)), "\n")
for (dn in unique(b$design)) {
  i <- b$design == dn
  cat(sprintf("%-8s", dn), vapply(names(arms), function(a) {
    g <- best[i] - arms[[a]][i]
    sprintf("%5d (%7.3g)", sum(g > 1e-3), max(g))
  }, ""), "\n")
}
cat("total   ", vapply(names(arms), function(a) {
  sprintf("%5d of %3d  ", sum(best - arms[[a]] > 1e-3), length(best))
}, ""), "\n")
