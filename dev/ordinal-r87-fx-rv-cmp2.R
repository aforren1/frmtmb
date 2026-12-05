# Lane ordinal, fix round 1: dev/reviews/ordinal-rv-cmp2.R writing to
# dev/ordinal-r87-out/rv instead of the review's own output directory.
# Reviewer: compare cmp-base.rds and cmp-lane.rds (ordinal-rv-cmp.R).
out <- "dev/ordinal-r87-out/rv"
b <- readRDS(file.path(out, "cmp-base.rds"))
l <- readRDS(file.path(out, "cmp-lane.rds"))
rows <- list()
for (id in names(b)) {
  bb <- b[[id]]
  ll <- l[[id]]
  if (!is.null(bb$err) || !is.null(ll$err)) {
    cat(sprintf("%-40s base %s | lane %s\n", id,
                if (is.null(bb$err)) "ok" else substr(bb$err, 1, 60),
                if (is.null(ll$err)) "ok" else substr(ll$err, 1, 60)))
    next
  }
  rf <- max(abs(ll$fn - bb$fn) / abs(bb$fn))
  rg <- max(mapply(function(g1, g2) {
    max(abs(g1 - g2)) / max(abs(g1), 1)
  }, bb$gr, ll$gr))
  fin <- all(is.finite(unlist(ll$gr))) && all(is.finite(ll$fn))
  finb <- all(is.finite(unlist(bb$gr))) && all(is.finite(bb$fn))
  rows[[id]] <- data.frame(id = id, rel_fn = rf, rel_gr = rg,
                           bitwise = identical(bb, ll), fin_base = finb,
                           fin_lane = fin)
}
tab <- do.call(rbind, rows)
rownames(tab) <- NULL
tab <- tab[order(-pmax(tab$rel_fn, tab$rel_gr)), ]
options(width = 160)
print(tab, digits = 3)
cat("models compared", nrow(tab), "| bitwise", sum(tab$bitwise),
    "| rel_fn > 1e-12", sum(tab$rel_fn > 1e-12),
    "| rel_gr > 1e-12", sum(tab$rel_gr > 1e-12),
    "| max rel_fn", format(max(tab$rel_fn), digits = 3),
    "| max rel_gr", format(max(tab$rel_gr), digits = 3), "\n")
