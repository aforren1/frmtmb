# Second short check of lane parity3 (fix round 2), item 2: a whitened
# REML or profile = TRUE fit above joint_root_limit() now takes route
# "jc". Does ranef()/coef() stay within the fix-round-1 memory bound?
# y ~ poly(x, 7, raw = TRUE) + (1 | g), gaussian, 3 rows per level,
# seed 7. Peak R heap from gc() max used; each method on a fresh fit (the
# fit's cache is shared by copies). Also the route, whether the joint
# covariance is held sparse, whether Vjoint stays in the cache, and
# coef()'s Intercept Est.Error against fitted() at x = 0 on 50 levels.
#   P3R_LEVELS=1000,5000 P3R_MODE=reml|profile Rscript \
#     dev/reviews/parity3-short2-bigwhite.R
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
`%||%` <- function(a, b) if (is.null(a)) b else a
levs <- as.integer(strsplit(Sys.getenv("P3R_LEVELS", "1000,5000"), ",")[[1]])
mode <- Sys.getenv("P3R_MODE", "reml")
cat("mode", mode, " joint_root_limit", get("joint_root_limit", ns)(), "\n")
peak_mb <- function() sum(gc()[, 6L])
timed <- function(label, expr) {
  invisible(gc(reset = TRUE))
  ws <- character()
  t <- system.time(val <- withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, class(w)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")))[["elapsed"]]
  cat(sprintf("  %-14s %8.2f s   peak heap %7.0f MB  %s\n", label, t,
              peak_mb(), paste(unique(ws), collapse = ",")))
  invisible(val)
}
for (L in levs) {
  set.seed(7)
  n <- 3L * L
  g <- factor(rep(seq_len(L), each = 3L))
  x <- runif(n, 0, 10)
  y <- 1 + 0.3 * x - 0.02 * x^2 + rnorm(L, 0, 0.7)[g] + rnorm(n)
  dd <- data.frame(y, x, g)
  cat(sprintf("levels %d rows %d\n", L, n))
  mk <- function() suppressWarnings(suppressMessages(
    if (mode == "reml") {
      frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g)), family = gaussian(),
          data = dd, REML = TRUE)
    } else {
      frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g)), family = gaussian(),
          data = dd, control = frmtmb_control(profile = TRUE))
    }))
  fit <- timed("frm()", mk())
  sdr <- get("sdr_of", ns)(fit)
  ctx <- get("re_cov_ctx", ns)(fit)
  cat(sprintf(paste0("  whiten %s  joint_root %s (rows attr %d)  ",
                     "white_wanted %s  P %d  route %s  sparse jc %s\n"),
              !is.null(fit$beta_whiten), !is.null(sdr$joint_root),
              length(attr(sdr$joint_root, "rows")),
              get("jcs_white_wanted", ns)(fit), length(fit$obj$env$par),
              ctx$route %||% "NULL",
              isTRUE(tryCatch(get("jc_is_sparse", ns)(ctx),
                              error = function(e) NA))))
  rm(ctx)
  fit$cache$Vjoint <- NULL
  re <- timed("ranef()", ranef(fit))
  cat("  Vjoint in cache after ranef():", !is.null(fit$cache$Vjoint), "\n")
  fit2 <- mk()
  cf <- timed("coef()", coef(fit2))
  k <- min(50L, L)
  nd <- data.frame(x = 0, g = factor(levels(g)[seq_len(k)], levels(g)))
  fv <- suppressWarnings(fitted(fit2, newdata = nd, scale = "linear"))
  cat(sprintf("  coef Intercept / fitted Est.Error - 1, max over %d: %.2e;",
              k, max(abs(cf$g[seq_len(k), "Est.Error", "Intercept"] /
                           fv[, "Est.Error"] - 1))),
      "NA cells:", sum(is.na(cf$g[, "Est.Error", ])), "of",
      length(cf$g[, "Est.Error", ]), "\n")
  rm(fit, fit2, re, cf)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
cat("done\n")
