# Review of lane drawlaw (backlog 6486, 5464): the per-fit pool of the
# reweighting. On slpw:12 (a mixed fire, reweighted) and the test file's
# pdc_mix_fit() (a weakly identified mixture): reproducibility under
# set.seed(), the stream after a call, copies, saveRDS(), update(), the
# pool's effective sample size and distinct draws at large ndraws, and
# how far the new level's widths move with the pool's own seed (lane) or
# with the call's seed (base), at 20000 draws.
# Usage: Rscript drawlaw-rv-pool.R <lib|base> <tag>
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-drawlaw")
cat("lib:", dirname(find.package("frmtmb")), "tag", args[2], "\n")
ns <- asNamespace("frmtmb")
lane <- exists("draw_pool", envir = ns)
source("dev/drawlaw-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
w <- function(p, a) unname(diff(stats::quantile(p, c(a / 2, 1 - a / 2))))
mix_fit <- function() {
  set.seed(101)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
}
cs <- q(dl_case("slpw:12"))
fits <- list(slpw12 = cs$fit, mix = mix_fit())
tmp <- file.path(tempdir(), "rv-pool.rds")
for (nm in names(fits)) {
  fit <- fits[[nm]]
  set.seed(5); a <- q(predict(fit, ndraws = 400, summary = FALSE))
  rs_a <- .Random.seed
  set.seed(5); b <- q(predict(fit, ndraws = 400, summary = FALSE))
  rs_b <- .Random.seed
  set.seed(6); cc <- q(predict(fit, ndraws = 400, summary = FALSE))
  cat(sprintf("%s fire %s wo %s | same seed identical %s, stream after identical %s, stream sum %.0f | other seed differs %s\n",
              nm, isTRUE(fit$cache[["draw_check"]]$fire),
              isTRUE(fit$cache[["draw_check"]]$warn_only), identical(a, b),
              identical(rs_a, rs_b), sum(as.numeric(rs_a)), !identical(a, cc)))
  # the parameter draws themselves, not the response noise
  set.seed(5)
  dr1 <- q(ns$predict_par_drawer(fit, TRUE, 400))
  set.seed(6)
  dr2 <- q(ns$predict_par_drawer(fit, TRUE, 400))
  D1 <- environment(dr1)$D
  D2 <- environment(dr2)$D
  key <- function(D) apply(D, 2, function(v) paste(format(v, digits = 17), collapse = ","))
  shared <- sum(unique(key(D2)) %in% key(D1))
  cat(sprintf("%s param draws seeds 5 vs 6: distinct in 5 %d of 400, in 6 %d, columns shared %d\n",
              nm, sum(!duplicated(t(D1))), sum(!duplicated(t(D2))), shared))
  f2 <- fit
  set.seed(5); a2 <- q(predict(f2, ndraws = 400, summary = FALSE))
  saveRDS(fit, tmp)
  f3 <- readRDS(tmp)
  has3 <- is.environment(f3$cache) && !is.null(f3$cache[["draw_pool"]])
  set.seed(5); a3 <- tryCatch(q(predict(f3, ndraws = 400, summary = FALSE)),
                              error = function(e) conditionMessage(e))
  cat(sprintf("%s copy identical %s | saveRDS %.2f MB pool kept %s, predict identical %s\n",
              nm, identical(a, a2), file.size(tmp) / 2^20, has3,
              if (is.character(a3)) a3 else identical(a, a3)))
  if (lane) {
    pool <- fit$cache[["draw_pool"]]
    if (!is.null(pool)) {
      ess <- tapply(pool$w, pool$stratum, function(x) 1 / sum(x^2))
      cat(sprintf("%s pool p %d n %d strata %d ess %s k %.3f size %.2f MB\n",
                  nm, nrow(pool$D), ncol(pool$D), length(ess),
                  paste(round(ess, 1), collapse = "/"), pool$k,
                  as.numeric(object.size(pool)) / 2^20))
      set.seed(1)
      dr <- q(ns$predict_par_drawer(fit, TRUE, 20000))
      D <- environment(dr)$D
      cat(sprintf("%s ndraws 20000: distinct parameter draws %d\n", nm,
                  sum(!duplicated(t(D)))))
    }
  }
  fu <- q(update(fit))
  cat(sprintf("%s update(): pool before predict %s\n", nm,
              !is.null(fu$cache[["draw_pool"]])))
}
# widths at 20000 draws: lane over 8 pool seeds (call seed 1), base over 8
# call seeds; brms 2.23.0 on slpw:12 gave w90 119.255 w98 169.064
fit <- fits$slpw12
nd <- cs$nd
for (r in 1:8) {
  if (lane) {
    unlockBinding("draw_pool_seed", ns)
    assign("draw_pool_seed", 20261130L + r - 1L, envir = ns)
    lockBinding("draw_pool_seed", ns)
    if (exists("draw_pool", envir = fit$cache, inherits = FALSE)) {
      rm("draw_pool", envir = fit$cache)
    }
    set.seed(1)
  } else {
    set.seed(r)
  }
  p <- q(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 20000,
                 summary = FALSE))[, 1]
  k <- if (lane) fit$cache[["draw_pool"]]$k else NA
  cat(sprintf("slpw12 rep %d w90 %.3f w98 %.3f | pool k %.3f\n", r,
              w(p, 0.1), w(p, 0.02), k))
}
cat("DONE\n")
