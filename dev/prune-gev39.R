# Is there a fit at a true maximum within 1e-3 of xi = -1 (the message
# gev_xi_near_edge), and what is said there without gev_xi_slope()?
#   Rscript dev/prune-gev39.R <lib> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/prune-lib.R"); ns <- asNamespace("frmtmb")
o <- get("gev_xi_slope", ns)
g <- expand.grid(seed = 1:60, xi = c(-0.9, -0.95, -1), n = c(300, 1000))
for (i in which(seq_len(nrow(g)) %% as.integer(a[3]) == as.integer(a[2]))) {
  r <- g[i, ]; set.seed(r$seed); y <- ((-log(runif(r$n)))^(-r$xi) - 1) / r$xi
  res <- list()
  for (z in c("on", "off")) {
    f <- o; if (z == "off") body(f) <- pr_off$gev_xi_slope
    unlockBinding("gev_xi_slope", ns); assign("gev_xi_slope", f, ns); k <- character(0)
    m <- withCallingHandlers(tryCatch(frm(y ~ 1, family = gen_extreme_value(link_xi = "identity"), data = data.frame(y)), error = function(e) NULL),
      warning = function(c) { k <<- c(k, paste0("W:", class(c)[1])); invokeRestart("muffleWarning") },
      message = function(c) { k <<- c(k, paste0("M:", class(c)[1])); invokeRestart("muffleMessage") })
    res[[z]] <- list(m, paste(sort(unique(k)), collapse = ";"))
    if (z == "on" && !grepl("gev_xi_(near_)?edge", res$on[[2]])) break
  }
  x <- if (is.null(res$on[[1]])) NA else frm_linpred(res$on[[1]], dpar = "xi", type = "response")[1]
  cat("G39", r$xi, r$n, r$seed, format(x, digits = 7), "code", res$on[[1]]$opt$convergence, "|", res$on[[2]], "|", res$off[[2]], "\n")
}
