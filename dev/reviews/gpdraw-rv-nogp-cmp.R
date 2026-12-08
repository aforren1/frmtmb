# Compare gpdraw-rv-nogp.R's base and lane outputs.
o <- "C:/Users/adf44/source/r/frmtmb-wt-gpdraw/dev/reviews/gpdraw-rv-out/"
b <- readRDS(paste0(o, "nogp-base.rds"))
l <- readRDS(paste0(o, "nogp-lane.rds"))
for (nm in union(names(b), names(l))) {
  for (call in union(names(b[[nm]]), names(l[[nm]]))) {
    pb <- b[[nm]][[call]]$p
    pl <- l[[nm]][[call]]$p
    if (is.character(pb) || is.character(pl)) {
      cat(sprintf("CMP %-9s %-8s | base %s | lane %s\n", nm, call,
                  if (is.character(pb)) paste("ERR", pb) else "ok",
                  if (is.character(pl)) paste("ERR", pl) else "ok"))
      next
    }
    same_dim <- identical(dim(pb), dim(pl))
    md <- if (same_dim) max(abs(pb - pl), na.rm = TRUE) else NA
    rel <- if (same_dim) md / max(abs(pb), na.rm = TRUE) else NA
    cat(sprintf(paste0("CMP %-9s %-8s | dim %s | identical %s | max|diff| ",
                       "%.3g (rel %.3g) | seed identical %s\n"),
                nm, call, paste(dim(pl), collapse = "x"), identical(pb, pl),
                md, rel, identical(b[[nm]][[call]]$seed,
                                   l[[nm]][[call]]$seed)))
  }
}
