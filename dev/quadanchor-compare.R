# Lane quadanchor: per fit, the lane's sweep (sw-after-*) against
# rellib-r23's (sw-before-*): exact marginal log-likelihood at each
# reported estimate, and whether a wrong value (more than 1e-3 from the
# exact one) carries a warning about the rule (unanchored or unsettled).
#   Rscript dev/quadanchor-compare.R
fld <- function(l, key) {
  vapply(strsplit(l, " +"), function(v) v[which(v == key)[1] + 1], "")
}
rd <- function(f) {
  x <- grep("^FIT ", readLines(f), value = TRUE)
  data.frame(k = as.integer(fld(x, "k")), ex = as.numeric(fld(x, "exact")),
             dif = as.numeric(fld(x, "diff")), cls = fld(x, "classes"))
}
for (ver in c("ref", "0.3.32", "0.3.26")) {
  for (cs in c("alphax", "symsmall", "weak")) {
    b <- rd(sprintf("dev/quadanchor-log/sw-before-%s-%s.txt", ver, cs))
    a <- rd(sprintf("dev/quadanchor-log/sw-after-%s-%s.txt", ver, cs))
    m <- merge(b, a, by = "k", suffixes = c(".b", ".a"))
    d <- m$ex.a - m$ex.b
    wa <- abs(m$dif.a) > 1e-3
    named <- grepl("quad_unanchored|quad_unsettled", m$cls.a)
    cat(sprintf(paste0("%-6s %-8s n %2d exact lane-base: below by >1e-3 %2d",
                       " (min %+.4f) above by >1e-3 %2d (max %+.4f);",
                       " lane wrong %2d, wrong without a rule warning %d\n"),
                ver, cs, nrow(m), sum(d < -1e-3), min(d), sum(d > 1e-3),
                max(d), sum(wa), sum(wa & !named)))
    if (any(d < -1e-3)) {
      cat("   below at k:", paste(m$k[d < -1e-3], collapse = ","), "\n")
    }
  }
}
