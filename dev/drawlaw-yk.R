# Lane drawlaw, backlog 6474: a check on predict()'s own draws, measured
# before it is built. For each fit, predict() on the training rows (1000
# draws, seed 1) and per row the Pareto k of the tail of |y - median(y)|
# (loo::psis() on its log, the draws equal to the median left out), on
# the rows a screen passes (the largest deviation's share of their sum
# above DRAWLAW_SCR, default 0.01). Prints per fit: rows, rows screened,
# rows with k > 0.7, the largest k, and where the generator has one,
# predict()'s mean error against the truth beside fitted()'s.
# Usage: Rscript dev/drawlaw-yk.R <lib or "base"> <group> [...]
#   groups: p28, mix40g, mix40p, mix40c and the groups of
#   dev/drawdir-cases.R and dev/predraw2-cases.R (mixg, mixp, wb, zip,
#   sweep, gglm, gglmm, kd, partR)
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawdir-cases.R")
scr <- as.numeric(Sys.getenv("DRAWLAW_SCR", "0.01"))
q <- function(expr) suppressMessages(suppressWarnings(expr))
k_rows <- function(P) {
  med <- apply(P, 2, stats::median)
  A <- abs(sweep(P, 2, med))
  A[!is.finite(A)] <- NA
  sh <- apply(A, 2, function(a) {
    s <- sum(a, na.rm = TRUE)
    if (s > 0) max(a, na.rm = TRUE) / s else 0
  })
  rows <- which(sh > scr)
  k <- rep(NA_real_, ncol(P))
  for (j in rows) {
    a <- A[, j]
    a <- a[is.finite(a) & a > 0]
    if (length(a) < 50) next
    k[j] <- suppressWarnings(loo::psis(log(a), r_eff = 1))$diagnostics$pareto_k
  }
  list(k = k, sh = sh, screened = length(rows))
}
truth_of <- function(id, r) {
  if (!is.null(r$truth_mean)) return(r$truth_mean)
  if (grepl("mixture_poisson:boundary", id)) return(exp(1 + 0.3 * r$d$x))
  if (grepl("mixture_gaussian:boundary", id)) return(0.5 * r$d$x)
  NULL
}
ids_of <- function(g) {
  switch(g,
    p28 = c("mix40:mixture_poisson:boundary:1",
            "mix40:mixture_poisson:boundary:28"),
    mix40g = paste0("mix40:mixture_gaussian:boundary:", 1:40),
    mix40p = paste0("mix40:mixture_poisson:boundary:", 1:40),
    mix40c = paste0("mix40:mixture_cumulative:interior:", 1:40),
    dc_ids(g))
}
for (g in args[-1]) {
  for (id in ids_of(g)) {
    t0 <- proc.time()[[3]]
    r <- tryCatch(q(dc_fit(id)), error = function(e) NULL)
    fit <- r$fit
    if (is.null(fit)) {
      cat(sprintf("%-44s no fit\n", id))
      next
    }
    fam <- fit$spec$responses[[1]]$family
    if (ns$fam_is_category_valued(fam)) {
      cat(sprintf("%-44s category-valued\n", id))
      next
    }
    set.seed(1)
    P <- tryCatch(q(predict(fit, ndraws = 1000, summary = FALSE)),
                  error = function(e) NULL)
    if (is.null(P) || length(dim(P)) != 2L) {
      cat(sprintf("%-44s no draws\n", id))
      next
    }
    kr <- k_rows(P)
    tm <- truth_of(id, r)
    err <- if (!is.null(tm)) mean(abs(colMeans(P) - tm)) else NA_real_
    fv <- if (!is.null(tm)) {
      mean(abs(q(fitted(fit))[, "Estimate"] - tm))
    } else NA_real_
    chk <- fit$cache[["draw_check"]]
    cat(sprintf("%-44s %-22s rows %4d screened %4d k>0.7 %4d max k %6.3f | mae %10.4g fitted %.4g | fire %s | %.0f s\n",
                id, fam[["family"]], ncol(P), kr$screened,
                sum(kr$k > 0.7, na.rm = TRUE),
                if (any(is.finite(kr$k))) max(kr$k, na.rm = TRUE) else NA,
                err, fv, isTRUE(chk$fire), proc.time()[[3]] - t0))
  }
}
cat("DONE\n")
