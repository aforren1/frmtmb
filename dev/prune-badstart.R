# optimizer_from_best() on and off from a caller's poor `start`, where the
# optimizer is likeliest to raise. Rscript dev/prune-badstart.R <lib> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/prune-lib.R"); ns <- asNamespace("frmtmb")
p <- "optimizer_from_best"; o <- get(p, ns); hit <- 0L
put <- function(f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
fams <- list(pois = poisson(), nb = negbinomial(), gamma = Gamma("log"), gid = Gamma("identity"), wei = weibull(), stu = student(), beta = Beta(), gev = gen_extreme_value(), sn = skew_normal(), cum = cumulative())
g <- expand.grid(f = names(fams), re = c("none", "ri", "ar"), size = c(3, 10), s = 1:8, stringsAsFactors = FALSE)
for (i in which(seq_len(nrow(g)) %% as.integer(a[3]) == as.integer(a[2]))) {
  r <- g[i, ]; set.seed(r$s); n <- 100; x <- rnorm(n); k <- factor(rep(1:10, 10)); tt <- factor(rep(1:10, each = 10)); e <- 0.4 * x + rnorm(10, 0, 0.4)[k]
  y <- switch(r$f, pois = rpois(n, exp(1 + e)), nb = rnbinom(n, mu = exp(1 + e), size = 2), gamma = rgamma(n, 4, 4 / exp(e)), gid = rgamma(n, 5, 5 / (4 + e)), wei = rweibull(n, 2, exp(e)),
    stu = e + rt(n, 4), beta = rbeta(n, 5 * plogis(e), 5 * plogis(-e)), gev = e - log(-log(runif(n))), sn = e + abs(rnorm(n)) + 0.3 * rnorm(n), cum = as.integer(cut(e + rlogis(n), c(-Inf, -1, 0, 1, Inf))))
  d <- data.frame(x, y, k, tt); fo <- switch(r$re, none = y ~ x, ri = y ~ x + (1 + x | k), ar = y ~ x + ar1(tt + 0 | k))
  th <- tryCatch(length(frm(fo, data = d, family = fams[[r$f]], dry_run = "frame")$par_template$beta), error = function(e) 1L)
  st <- list(beta = r$size * runif(th, -1, 1)); z <- list()
  for (arm in c("on", "off")) {
    f <- o; if (arm == "off") body(f) <- pr_off[[p]] else body(f) <- bquote({ .(function() hit <<- hit + 1L)(); .(body(o)) }); put(f); if (arm == "on") hit <- 0L
    w <- character(0)
    m <- withCallingHandlers(tryCatch(frm(fo, data = d, family = fams[[r$f]], start = st), error = function(e) e), warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") }, message = function(c) invokeRestart("muffleMessage"))
    z[[arm]] <- if (inherits(m, "error")) list(NA, paste("ERR", substr(gsub("\n", " ", conditionMessage(m)), 1, 70))) else list(m$opt$objective, paste(unique(w), collapse = ";"))
  }
  v <- if (is.na(z$on[[1]]) && is.na(z$off[[1]])) "botherr" else if (is.na(z$off[[1]])) "OFFERR" else if (is.na(z$on[[1]])) "ONERR" else if (z$off[[1]] - z$on[[1]] > 1e-3) "OFFSHORT" else if (z$on[[1]] - z$off[[1]] > 1e-3) "OFFHIGHER" else "same"
  cat(paste0("BS ", if (hit) "hit " else "nohit ", v, " ", r$f, " ", r$re, " ", r$size, " ", r$s, " | ", format(z$on[[1]]), " ", z$on[[2]], " | ", format(z$off[[1]]), " ", z$off[[2]], "\n"))
}
