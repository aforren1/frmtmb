# Fits with two or more exact gp() length scales on the rows of
# dev/gpjoint-data.R: how far below the best of 40 random starts, and what
# was said.
#   Rscript dev/gpcross-grid.R <libs;...> <rows file> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/gpjoint-data.R")
g <- read.table(a[2], col.names = c("set", "cl", "cn", "n", "seed"))
for (i in which(seq_len(nrow(g)) %% as.integer(a[4]) == as.integer(a[3]))) {
  r <- g[i, ]; w <- gpj_row(r$set, r$cl, r$cn, r$n, r$seed); k <- character()
  t <- system.time(f <- withCallingHandlers(tryCatch(frm(w$fo, data = w$d, family = w$fam), error = function(e) NULL),
    warning = function(c) { k <<- c(k, class(c)[1]); invokeRestart("muffleWarning") }, message = function(c) invokeRestart("muffleMessage")))[[3]]
  if (is.null(f)) { cat("GC", unlist(r), "ERROR\n"); next }
  o <- f$obj; p <- f$opt$par; set.seed(1); th <- names(p) %in% c("theta", "betad")
  b <- vapply(1:40, function(j) { q <- p; q[th] <- q[th] + rnorm(sum(th), 0, 1.5)
    z <- tryCatch(suppressWarnings(nlminb(q, o$fn, o$gr, control = list(iter.max = 200, eval.max = 300))), error = function(e) NULL)
    if (is.null(z) || max(abs(o$gr(z$par))) > 0.01) Inf else z$objective }, 0)
  cat("GC", r$set, r$cl, r$cn, r$n, r$seed, "obj", format(f$opt$objective, digits = 9), "short", signif(f$opt$objective - min(b), 4), "found", sum(b < min(b) + 1e-3), "sec", t, "check", round(sum(unlist(f$cache$cert_starts$seconds)), 2), f$cert$level, paste(k, collapse = ","), "\n")
}
