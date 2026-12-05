# Reviewer of lane trunc: compare sweep-base.rds and sweep-lane.rds.
out_dir <- "C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/out/trunc"
b <- readRDS(file.path(out_dir, "sweep-base.rds"))$res
l <- readRDS(file.path(out_dir, "sweep-lane.rds"))$res
stopifnot(identical(b$fam, l$fam), identical(b$case, l$case))
rel <- function(x, y) {
  out <- abs(x - y) / pmax(1, abs(y))
  out[x == y] <- 0
  out
}
gnum <- function(s) lapply(strsplit(s, ";"), as.numeric)
gb <- gnum(b$grad)
gl <- gnum(l$grad)
grel <- mapply(function(x, y) {
  if (anyNA(x) || anyNA(y)) return(NA_real_)
  if (!all(is.finite(x)) || !all(is.finite(y))) {
    return(if (identical(is.finite(x), is.finite(y))) -1 else Inf)
  }
  max(abs(x - y) / pmax(abs(y), 1e-8 * max(1, abs(y))))
}, gl, gb)
d <- data.frame(fam = b$fam, case = b$case, base = b$val, lane = l$val,
                dval = rel(l$val, b$val), dtape = rel(l$tape, l$val),
                dgrad = grel)
cat("== rows where either arm is not finite\n")
nf <- !is.finite(d$base) | !is.finite(d$lane)
print(d[nf, c("fam", "case", "base", "lane")], row.names = FALSE)
cat("\n== finite rows: value lane vs base, relative (per family max)\n")
f <- d[!nf, ]
agg <- do.call(rbind, lapply(split(f, f$fam), function(x) {
  data.frame(fam = x$fam[1], n = nrow(x), dval_max = max(x$dval),
             at = x$case[which.max(x$dval)],
             dgrad_max = max(x$dgrad, na.rm = TRUE),
             gat = x$case[which.max(x$dgrad)],
             tape_vs_dbl = max(x$dtape, na.rm = TRUE))
}))
agg <- agg[order(-agg$dval_max), ]
print(agg, row.names = FALSE, digits = 3)
cat("\nrows with dval > 1e-12:", sum(f$dval > 1e-12), "of", nrow(f), "\n")
print(f[f$dval > 1e-12, c("fam", "case", "base", "lane", "dval")],
      row.names = FALSE, digits = 15)
cat("rows with dgrad > 1e-9:", sum(f$dgrad > 1e-9, na.rm = TRUE), "\n")
print(f[which(f$dgrad > 1e-9), c("fam", "case", "dgrad")], row.names = FALSE)
cat("rows with tape != doubles beyond 1e-14:",
    sum(d$dtape > 1e-14, na.rm = TRUE), "\n")
print(d[which(d$dtape > 1e-14), c("fam", "case", "lane", "dtape")],
      row.names = FALSE)
lt <- readRDS(file.path(out_dir, "sweep-lane.rds"))$res
cat("lane tape values not finite:", sum(!is.finite(lt$tape)), "\n")
print(lt[!is.finite(lt$tape), c("fam", "case", "val", "tape")],
      row.names = FALSE)
cat("lane gradients not finite:",
    sum(vapply(gl, function(g) !all(is.finite(g)), NA)), "\n")
print(lt[vapply(gl, function(g) !all(is.finite(g)), NA),
         c("fam", "case", "val", "grad")], row.names = FALSE)
cat("DONE compare\n")
