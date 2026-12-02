# Lane drawlaw, backlog 6474: mixture(poisson(), poisson()) on
# one-component data (the sweep generator, 300 rows, seeds given), the
# near-empty component's slope. Per seed: the estimates and standard
# errors; predict()'s row means (1000 draws, seed 1) and fitted()'s
# against the truth exp(1 + 0.3 x); the expected response E[y | theta_s]
# of each parameter draw (sum of weight times mean), its mean against
# the truth, and the Pareto k of its upper tail per row
# (posterior::pareto_khat); the check's verdict. Writes
# dev/drawlaw-out/p28-<lib>-<seed>.rds.
# Usage: Rscript dev/drawlaw-p28.R <lib or "base"> <seed> [...]
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
n <- 300L
source("dev/ppdraw-sweep-gen.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
tag <- if (lib == "base") "base" else "lane"
for (seed in as.integer(args[-1])) {
  d <- gen("mixture_poisson", "boundary", seed)
  truth <- exp(1 + 0.3 * d$x)
  fit <- q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
  V <- vcov(fit, full = TRUE)
  cat("\n== seed", seed, "logLik", format(as.numeric(logLik(fit)),
                                          digits = 10), "\n")
  print(round(cbind(est = fit$opt$par, sd = sqrt(diag(V))), 4))
  set.seed(1)
  said <- character(0)
  p <- withCallingHandlers(predict(fit, ndraws = 1000, summary = FALSE),
    warning = function(w) {
      said <<- c(said, class(w)[1])
      invokeRestart("muffleWarning")
    }, message = function(m) {
      said <<- c(said, class(m)[1])
      invokeRestart("muffleMessage")
    })
  fv <- fitted(fit)[, "Estimate"]
  chk <- fit$cache[["draw_check"]]
  cat(sprintf("predict mae %.4f fitted mae %.4f | said %s | fire %s excess %.3f dir %.3f (%s)\n",
              mean(abs(colMeans(p) - truth)), mean(abs(fv - truth)),
              paste(unique(said), collapse = ","), chk$fire, chk$excess,
              chk$dir %||% NA, chk$dir_par %||% NA))
  set.seed(1)
  dr <- q(ns$predict_par_drawer(fit, TRUE, 1000L))
  # two components: theta1 is component 1's weight on the logit scale
  # (component 2 the reference); checked against fitted() below
  ey <- function(f) {
    dpv <- ns$eval_dpars(f)[[1]]
    w1 <- stats::plogis(dpv$theta1)
    w1 * dpv$mu1 + (1 - w1) * dpv$mu2
  }
  cat(sprintf("E at the estimates against fitted(): max rel diff %.2e\n",
              max(abs(ey(fit) / fv - 1))))
  E <- vapply(seq_len(1000), function(s) ey(dr(s)), numeric(nrow(d)))
  kh <- apply(E, 1, function(v) posterior::pareto_khat(v, tail = "right"))
  big <- order(-d$x)[1:3]
  cat(sprintf("E draws: mae of mean %.4f | khat rows median %.3f max %.3f, > 0.7 on %d of %d rows | at the 3 largest x: %s\n",
              mean(abs(rowMeans(E) - truth)), stats::median(kh), max(kh),
              sum(kh > 0.7), length(kh),
              paste(sprintf("x %.2f khat %.2f mean %.4g truth %.4g", d$x[big],
                            kh[big], rowMeans(E)[big], truth[big]),
                    collapse = "; ")))
  saveRDS(list(d = d, p = p, E = E, kh = kh, par = fit$opt$par, V = V),
          sprintf("dev/drawlaw-out/p28-%s-%d.rds", tag, seed))
}
cat("DONE\n")
