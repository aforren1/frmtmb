# autoscale_starts() on and off, on the defaults, over the outlier and
# zero-block slope columns of its own test (test-autoscale.R).
#   Rscript dev/prune-slope-sweep.R <lib> <out> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/prune-lib.R")
ns <- asNamespace("frmtmb")
f_on <- get("autoscale_starts", ns)
f_off <- f_on
body(f_off) <- pr_off$autoscale_starts
bulk <- function(seed, kind) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300); b0 <- rnorm(20, 0, 0.5); b1 <- rnorm(20, 0, 0.5)
  y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + rnorm(300)
  x <- if (kind == "dose") 5 + 0.1 * z else 2000 + 3 * z
  if (kind == "dose") x[c(7, 150, 290)] <- 50 else x[seq_len(300) %% 10 < 3] <- 0
  data.frame(g = g, x = x, y = y)
}
one <- function(arm, form, d) {
  unlockBinding("autoscale_starts", ns)
  assign("autoscale_starts", if (arm == "on") f_on else f_off, ns)
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(form, data = d), error = function(e) NULL),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  data.frame(ll = if (is.null(f)) NA else as.numeric(logLik(f)),
             sec = proc.time()[[3]] - t0, w = paste(unique(w), collapse = ";"))
}
g <- expand.grid(seed = 1:40, kind = c("dose", "year"), form = 1:3)
g <- g[seq_len(nrow(g)) %% as.integer(a[4]) == as.integer(a[3]), ]
forms <- list(y ~ x + (1 + x | g), y ~ 1 + (1 + x | g), y ~ x + (0 + x | g))
r <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  d <- bulk(g$seed[i], as.character(g$kind[i])); fo <- forms[[g$form[i]]]
  on <- one("on", fo, d); off <- one("off", fo, d)
  cbind(g[i, ], on = on, off = off)
}))
write.table(r, sprintf("%s-%s.tsv", a[2], a[3]), sep = "\t", row.names = FALSE, quote = FALSE)
