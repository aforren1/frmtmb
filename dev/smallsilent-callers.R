# Lane smallsilent, item 6062: every function in frmtmb's namespace and
# in each extension's that calls ad_min() or ad_max(), directly and
# through other functions (closures inside family constructors
# included, by walking every function's body for nested functions).
#   Rscript dev/smallsilent-callers.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
pkgs <- c("frmtmb", "frmtmb.coupling", "frmtmb.eam", "frmtmb.latent",
          "frmtmb.learn", "frmtmb.ode", "frmtmb.sample", "frmtmb.spatial",
          "frmtmb.survival")
calls_of <- function(e) {
  out <- character()
  walk <- function(x) {
    if (is.call(x)) {
      h <- x[[1]]
      if (is.name(h)) out <<- c(out, as.character(h))
      if (is.call(h) && identical(h[[1]], as.name(":::")))
        out <<- c(out, as.character(h[[3]]))
      for (a in as.list(x)[-1]) if (!missing(a)) walk(a)
    }
  }
  walk(e)
  unique(out)
}
graph <- list()
for (p in pkgs) {
  ns <- asNamespace(p)
  for (nm in ls(ns, all.names = TRUE)) {
    f <- get(nm, ns)
    if (is.function(f) && !is.primitive(f)) {
      graph[[paste0(p, "::", nm)]] <- calls_of(body(f))
    }
  }
}
targets <- c("ad_min", "ad_max")
reach <- character()
frontier <- targets
repeat {
  hit <- names(graph)[vapply(graph, function(g) any(g %in% frontier), NA)]
  new <- setdiff(hit, reach)
  if (!length(new)) break
  reach <- c(reach, new)
  frontier <- sub("^.*::", "", new)
}
direct <- names(graph)[vapply(graph, function(g) any(g %in% targets), NA)]
cat("DIRECT", length(direct), "\n")
cat(sort(direct), sep = "\n")
cat("\nTRANSITIVE", length(reach), "\n")
cat(sort(setdiff(reach, direct)), sep = "\n")
