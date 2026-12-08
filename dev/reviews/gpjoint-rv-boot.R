# Reviewer of lane gpjoint: what refit()'s gp readings cost a parametric
# bootstrap (frm_bootstrap() refits each draw). Lane build; arm "old"
# wraps fit_assembled() to drop `gp_relin`, which is 0.87.1's refit();
# arm "lane" is the build. Both in one process, order alternating.
#   Rscript gpjoint-rv-boot.R <nsim> <reps>
args <- commandArgs(TRUE)
nsim <- as.integer(args[1]); reps <- as.integer(args[2])
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM boot | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real_fa <- ns$fit_assembled
old_fa <- function(..., gp_relin = NULL) real_fa(...)
environment(old_fa) <- ns
mk <- function(seed, n, cn) {
  set.seed(12000 + seed + n)
  x <- sort(round(runif(n, 0, 10), 4)); z <- rnorm(n)
  f <- switch(cn, step = 2 * (x > 5) - 1, mix = 2 * sin(3 * x) + 0.5 * x)
  data.frame(x = x, z = z, y = f + 0.05 * exp(0.5 * z) * rnorm(n))
}
cases <- list(
  gsig = function(d) frm(bf(y ~ gp(x), sigma ~ z), data = d),
  gp1 = function(d) frm(bf(y ~ gp(x)), data = d),
  hs = function(d) frm(bf(y ~ gp(x, k = 12)), data = d))
for (cn in names(cases)) for (cv in c("step", "mix")) {
  d <- mk(1, 60, cv)
  fit <- suppressWarnings(cases[[cn]](d))
  for (r in seq_len(reps)) {
    arms <- if (r %% 2) c("old", "lane") else c("lane", "old")
    res <- list()
    for (a in arms) {
      put("fit_assembled", if (a == "old") old_fa else real_fa)
      t0 <- proc.time()[[3]]
      b <- suppressWarnings(frm_bootstrap(fit, nsim = nsim, seed = 5,
        FUN = function(f) c(ll = as.numeric(logLik(f)))))
      el <- proc.time()[[3]] - t0
      put("fit_assembled", real_fa)
      res[[a]] <- list(el = el, ll = as.numeric(b$t[, 1]))
    }
    dl <- res$lane$ll - res$old$ll
    cat(sprintf("BOOT %s %s rep %d | wall old %.2f lane %.2f ratio %.3f | ll lane-old: higher %d lower %d max %.4f min %.4f\n",
                cn, cv, r, res$old$el, res$lane$el,
                res$lane$el / res$old$el, sum(dl > 1e-6, na.rm = TRUE),
                sum(dl < -1e-6, na.rm = TRUE), max(dl, na.rm = TRUE),
                min(dl, na.rm = TRUE)))
    flush.console()
  }
}
cat("BOOT DONE\n")
