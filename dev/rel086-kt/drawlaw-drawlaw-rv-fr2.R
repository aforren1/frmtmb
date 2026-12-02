# Review of lane drawlaw, fix round 2: the prefix rule of the pool. On
# pdc_mix_fit() and slpw:12 (both reweighted): (1) the weights over a
# prefix are normalized within each stratum; (2) which pool columns a
# call's parameter draws come from (a 400-draw call only from the first
# 4000, before and after the pool grew; a 6000-draw call from the grown
# columns too, in proportion to their weight); (3) distinct parameter
# vectors and the prefix's effective sample size at 400 and 20000 draws.
# Usage: Rscript drawlaw-rv-fr2.R <lib>
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel086")
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
source("dev/rel086-kt/drawlaw-drawlaw-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
mix_fit <- function() {
  set.seed(101)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
}
pd <- function(fit, seed, n) {
  set.seed(seed)
  environment(q(ns$predict_par_drawer(fit, TRUE, n)))$D
}
key <- function(D) apply(D, 2, function(v) paste(format(v, digits = 17),
                                                 collapse = ","))
fits <- list(mix = mix_fit(), slpw12 = q(dl_case("slpw:12"))$fit)
for (nm in names(fits)) {
  fit <- fits[[nm]]
  a <- pd(fit, 5, 400)
  pool <- fit$cache[["draw_pool"]]
  kp <- key(pool$D)
  src <- match(key(a), kp)
  w4 <- ns$draw_weights(pool$lw[1:4000], pool$stratum[1:4000])$w
  sums <- tapply(w4, pool$stratum[1:4000], sum)
  ess4 <- sum(vapply(split(w4, pool$stratum[1:4000]),
                     function(x) 1 / sum(x^2), 0))
  cat(sprintf("%s pool %d k %.3f | prefix 4000 stratum weight sums %s ess %.1f | 400-draw call: unmatched %d, max source index %d, distinct %d\n",
              nm, ncol(pool$D), pool$k, paste(format(sums, digits = 15),
                                              collapse = "/"), ess4,
              sum(is.na(src)), max(src, na.rm = TRUE), sum(!duplicated(src))))
  b <- pd(fit, 6, 6000)
  pool <- fit$cache[["draw_pool"]]
  kp <- key(pool$D)
  srcb <- match(key(b), kp)
  w6 <- ns$draw_weights(pool$lw[1:6000], pool$stratum[1:6000])$w
  cat(sprintf("%s after 6000-draw call: pool %d k %.3f | call draws from columns > 4000: %.4f, their weight in the 6000 prefix %.4f | unmatched %d\n",
              nm, ncol(pool$D), pool$k, mean(srcb > 4000, na.rm = TRUE),
              sum(w6[4001:6000]), sum(is.na(srcb))))
  a2 <- pd(fit, 5, 400)
  cat(sprintf("%s 400-draw call after growth identical %s, max source index %d\n",
              nm, identical(a, a2), max(match(key(a2), kp), na.rm = TRUE)))
  c20 <- pd(fit, 1, 20000)
  pool <- fit$cache[["draw_pool"]]
  w20 <- ns$draw_weights(pool$lw[1:20000], pool$stratum[1:20000])$w
  ess20 <- sum(vapply(split(w20, pool$stratum[1:20000]),
                      function(x) 1 / sum(x^2), 0))
  cat(sprintf("%s ndraws 20000: pool %d distinct parameter draws %d, prefix ess %.1f | ndraws 400 distinct %d, ess at 4000 %.1f\n",
              nm, ncol(pool$D), sum(!duplicated(t(c20))), ess20,
              sum(!duplicated(t(a))), ess4))
  said <- character(0)
  set.seed(1)
  withCallingHandlers(predict(fit, ndraws = 20000, summary = FALSE),
    warning = function(w) {
      said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  cat(sprintf("%s said at 20000: %s\n", nm,
              sub(".*(from [0-9]+ proposals with an effective sample size of [0-9.]+).*",
                  "\\1", said[grepl("proposals", said)][1])))
}
cat("DONE\n")
