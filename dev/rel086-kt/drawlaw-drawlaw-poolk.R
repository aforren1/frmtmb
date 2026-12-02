# Lane drawlaw, fix round 1 (review findings 3 and 4): how the pool's
# Pareto k and effective sample size move with the pool's own seed and
# its size. Per fit, 8 pool seeds (20261130 + 0..7), 4000 proposals each,
# read on their first 1000, 2000 and 4000: k (draw_weights(), the
# largest over strata), the share of seeds with k above 0.7, and the
# effective sample size (summed over strata), and the time of the 4000
# evaluations.
# Usage: Rscript dev/drawlaw-poolk.R <lib> <id> [...]
#   ids: slpw:12, mix101 (the test file's pdc_mix_fit()), mix40 ids
args <- commandArgs(TRUE)
.libPaths(c(args[1], "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/rel086-kt/drawlaw-drawlaw-cases.R")
source("dev/drawdir-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
fit_of <- function(id) {
  if (id == "slpw:12") return(dl_case(id)$fit)
  if (id == "mix101") {
    set.seed(101)
    x <- stats::rnorm(300)
    invisible(stats::runif(300))
    d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
    return(q(frm(bf(y ~ x), family = mixture(poisson(), poisson()),
                 data = d)))
  }
  q(dc_fit(id))$fit
}
real <- ns$draw_reweight
cap <- new.env()
for (id in args[-1]) {
  fit <- fit_of(id)
  assignInNamespace("draw_reweight", function(object, dw) {
    dw$off <- length(dw$v0) - length(object$opt$par)
    cap$dw <- dw
    dw$D
  }, ns = "frmtmb")
  set.seed(1)
  q(ns$predict_par_drawer(fit, TRUE, 2L))
  assignInNamespace("draw_reweight", real, ns = "frmtmb")
  dw <- cap$dw
  chk <- q(ns$draw_check(fit, dw))
  cat(sprintf("== %s fire %s warn_only %s p %d\n", id, chk$fire,
              chk$warn_only, length(dw$v0)))
  res <- list()
  t0 <- proc.time()[[3]]
  for (i in 0:7) {
    Z <- ns$draw_check_z(length(dw$v0), 4000L, 20261130L + i)
    D <- dw$v0 + if (is.null(dw$law)) crossprod(dw$L, Z) else
      ns$draw_edge_apply(dw$law, dw$L, Z)
    if (length(dw$held)) D[dw$held, ] <- dw$v0[dw$held]
    r <- ns$draw_logratio(fit, dw, D, Z)
    for (n in c(1000L, 2000L, 4000L)) {
      j <- seq_len(n)
      ws <- ns$draw_weights(r$lw[j], r$stratum[j])
      ess <- sum(tapply(ws$w, r$stratum[j], function(x) 1 / sum(x^2)))
      res[[length(res) + 1L]] <- data.frame(seed = i, n = n, k = ws$k,
                                            ess = ess)
    }
  }
  t1 <- proc.time()[[3]] - t0
  res <- do.call(rbind, res)
  for (n in c(1000L, 2000L, 4000L)) {
    s <- res[res$n == n, ]
    cat(sprintf("  n %4d | k %s | mean %.3f sd %.3f, > 0.7 on %d of 8 | ess %s\n",
                n, paste(sprintf("%.3f", s$k), collapse = " "), mean(s$k),
                stats::sd(s$k), sum(s$k > 0.7),
                paste(sprintf("%.1f", s$ess), collapse = " ")))
  }
  cat(sprintf("  32000 evaluations %.1f s\n", t1))
}
cat("DONE\n")
