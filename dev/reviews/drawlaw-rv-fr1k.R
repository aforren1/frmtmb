# Review of lane drawlaw, fix round 1: does the pool's margin (message
# only at k <= 0.5) warn on fits whose k is truly below 0.7? Per fit of a
# design that reweights: predict() (1000 draws, seed 1) on the library
# as built, the pool's k (first 4000 proposals) and what is said; then a
# reference k on 32000 proposals of another private seed (draw_pool_n and
# draw_pool_seed set in the namespace, the pool cleared).
# Usage: Rscript drawlaw-rv-fr1k.R <lib> <design> <from> <to>
#   design: mixture_gaussian:boundary, mixture_poisson:boundary,
#           mixture_cumulative:interior, zinb, A1, A4, zib3269
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-drawlaw")
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
n <- 300L
source("dev/ppdraw-sweep-gen.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
design <- args[2]
seeds <- as.integer(args[3]):as.integer(args[4])
setns <- function(nm, v) {
  unlockBinding(nm, ns); assign(nm, v, envir = ns); lockBinding(nm, ns)
}
n0 <- get("draw_pool_n", ns); s0 <- get("draw_pool_seed", ns)
mkfit <- function(seed) {
  if (design == "zinb") {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(80))
    d$y <- stats::rnbinom(80, mu = exp(1.5 + 0.5 * d$x), size = 0.5) *
      (stats::runif(80) > 0.4)
    return(q(frm(bf(y ~ x), family = zero_inflated_negbinomial(), data = d)))
  }
  p <- strsplit(design, ":")[[1]]
  d <- gen(p[1], p[2], seed)
  s <- spec(p[1])
  q(frm(s[[1]], family = s[[2]], data = d))
}
for (seed in seeds) {
  fit <- tryCatch(mkfit(seed), error = function(e) NULL)
  if (is.null(fit)) { cat("==", design, seed, "fit failed\n"); next }
  said <- character(0)
  set.seed(1)
  t0 <- proc.time()[[3]]
  withCallingHandlers(predict(fit, ndraws = 1000, summary = FALSE),
    warning = function(w) {
      said <<- c(said, class(w)[1]); invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, class(m)[1]); invokeRestart("muffleMessage")
    })
  t1 <- proc.time()[[3]] - t0
  chk <- fit$cache[["draw_check"]]
  pool <- fit$cache[["draw_pool"]]
  if (is.null(pool)) {
    cat(sprintf("== %s:%d fire %s wo %s | no pool | said %s\n", design, seed,
                isTRUE(chk$fire), isTRUE(chk$warn_only),
                paste(unique(said), collapse = ",")))
    next
  }
  kref <- numeric(0)
  for (r in 1:1) {
    setns("draw_pool_n", 16000L); setns("draw_pool_seed", 777000L + r)
    rm("draw_pool", envir = fit$cache)
    set.seed(1)
    q(predict(fit, ndraws = 10, summary = FALSE))
    kref <- c(kref, fit$cache[["draw_pool"]]$k)
    setns("draw_pool_n", n0); setns("draw_pool_seed", s0)
  }
  cat(sprintf("== %s:%d fire %s | k4000 %.3f ess %.1f | kref16000 %.3f | said %s | first %.1f s\n",
              design, seed, isTRUE(chk$fire), pool$k, pool$ess, kref[1],
              paste(unique(said), collapse = ","), t1))
}
cat("DONE\n")
