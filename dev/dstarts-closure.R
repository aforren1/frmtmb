# Lane dstarts: the optimizer closure, cut at frm(). A function that calls
# frm() refits the whole model from the user level (update(), kfold);
# those are listed apart. Reads dev/dstarts-out/*.tsv from
# dev/dstarts-inventory.R.
out <- "dev/dstarts-out"
fns <- read.delim(file.path(out, "functions.tsv"), stringsAsFactors = FALSE)
edges <- read.delim(file.path(out, "edges.tsv"), stringsAsFactors = FALSE)
sites <- read.delim(file.path(out, "sites.tsv"), stringsAsFactors = FALSE)

cut <- c("frmtmb::frm")
e2 <- edges[!edges$to_key %in% cut, ]
radj <- split(e2$from, e2$to_key)
bfs <- function(seed, g) {
  seen <- seed; fr <- seed
  while (length(fr)) {
    nx <- setdiff(unique(unlist(g[fr], use.names = FALSE)), seen)
    seen <- c(seen, nx); fr <- nx
  }
  seen
}
direct <- unique(sites$key[sites$kind == "optimizer"])
cat("DIRECT optimizer sites (function, call, line):\n")
s <- sites[sites$kind == "optimizer", ]
print(s[order(s$key), c("key", "what", "line")], row.names = FALSE)
below <- bfs(direct, radj)
cat("\ncallers closure cut at frm():", length(below), "\n")
frm_callers <- unique(edges$from[edges$to_key == "frmtmb::frm"])
cat("direct callers of frm():", length(frm_callers), "\n")
print(sort(frm_callers))
fa <- unique(edges$from[edges$to_key == "frmtmb::fit_assembled"])
cat("\ndirect callers of fit_assembled():", length(fa), "\n"); print(sort(fa))
ro <- unique(edges$from[edges$to_key == "frmtmb::run_optimizer"])
cat("\ndirect callers of run_optimizer():", length(ro), "\n"); print(sort(ro))
oo <- unique(edges$from[edges$to_key == "frmtmb::optimize_obj"])
cat("\ndirect callers of optimize_obj():", length(oo), "\n"); print(sort(oo))
writeLines(sort(below), file.path(out, "closure-cut-frm.txt"))
fns$below <- fns$key %in% below
cat("\nclosure by package:\n"); print(table(fns$pkg[fns$below]))
