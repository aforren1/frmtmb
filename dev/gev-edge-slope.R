# The slope d logLik / d xi of a GEV fit within 1e-3 of xi = -1, at the
# stop and one Newton step from it. An interior maximum has a point of
# zero slope there; a stop on the edge has none.
#   Rscript dev/gev-edge-slope.R <libs;...> <shard> <shards>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1]], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); ns <- asNamespace("frmtmb")
g <- expand.grid(seed = 1:40, xi = c(-0.9, -0.99, -1), n = c(50, 200, 1000), link = c("log1p", "identity"), kind = "sim", stringsAsFactors = FALSE)
g <- rbind(g, expand.grid(seed = 1:60, xi = -0.99, n = 1000, link = "identity", kind = "ulp", stringsAsFactors = FALSE))
for (i in which(seq_len(nrow(g)) %% as.integer(a[3]) == as.integer(a[2]))) {
  r <- g[i, ]
  if (r$kind == "ulp") {
    set.seed(1030138); y <- (rexp(1000)^0.99 - 1) / -0.99
    set.seed(r$seed); y <- y * (1 + sample(-1:1, 1000, TRUE) * 2^-52)
  } else { set.seed(r$seed); y <- (rexp(r$n)^(-r$xi) - 1) / r$xi }
  f <- suppressMessages(suppressWarnings(tryCatch(frm(y ~ 1, family = gen_extreme_value(link_xi = r$link), data = data.frame(y), control = frmtmb_control(starts = 0)), error = function(e) NULL)))
  if (is.null(f)) next
  xi <- frm_linpred(f, dpar = "xi", type = "response")[1]
  if (!(xi < -1 + 1e-3)) next
  lp <- f$frame$linpreds[[ns$linpred_key(names(f$spec$responses)[1], "xi")]]
  p <- f$opt$par; H <- f$obj$he(p); gr <- drop(f$obj$gr(p)); me <- lp$link$mu_eta
  st <- tryCatch(solve(H, gr), error = function(e) rep(NA, 3)); q <- p - st
  x1 <- lp$link$linkinv(q[3]); g1 <- suppressWarnings(drop(f$obj$gr(q))); df <- suppressWarnings(f$obj$fn(p) - f$obj$fn(q))
  cat("GE", r$kind, r$link, r$xi, r$n, r$seed, "xi+1", signif(xi + 1, 4), "dll", signif(-gr[3] / me(p[3]), 3), "pd", all(eigen(H, TRUE, TRUE)$values > 0), "xi+1.newton", signif(x1 + 1, 4), "dll.newton", signif(-g1[3] / me(q[3]), 3), "gain", signif(df, 3), "\n")
}
