# Review of lane ordmix (round of 2026-11-30), backlog 5597: the gap floor
# 1e-60. Per arm: fits of the plain ordinal families (cumulative, sratio,
# cratio, acat; logit, probit, cloglog, cauchit) and of ordinal mixtures
# without a tie, their opt$par and logLik, and fn / gr / he at 10 points
# near the optimum (par + N(0, 0.3^2), seed 99), saved for an identical()
# comparison across arms.
#   Rscript dev/reviews/ordmix-rv-floor.R <arm> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
out <- args[2]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
mk <- function(seed, n = 400) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep_len(1:20, n)))
  u <- rnorm(20, 0, 0.5)[d$g]
  d$y <- cut(0.8 * d$x + u + rlogis(n), c(-Inf, -1.2, -0.2, 0.7, 1.8, Inf),
             labels = FALSE)
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rlogis(n)
  d$ym <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
  d
}
q <- function(e) suppressWarnings(suppressMessages(e))
specs <- list()
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  for (lk in c("logit", "probit", "cloglog", "cauchit")) {
    specs[[paste(fn, lk)]] <- list(f = bf(y ~ x), fam = get(fn)(lk))
  }
  specs[[paste(fn, "re")]] <- list(f = bf(y ~ x + (1 | g)), fam = get(fn)())
}
specs[["sratio cs"]] <- list(f = bf(y ~ cs(x)), fam = sratio())
specs[["mix cum_cum"]] <- list(f = bf(ym ~ x), fam = mixture(cumulative(),
                                                             cumulative()))
specs[["mix cum_sratio"]] <- list(f = bf(ym ~ x + z),
                                  fam = mixture(cumulative(), sratio()))
specs[["mix cauchit"]] <- list(f = bf(ym ~ x),
                               fam = mixture(cumulative("cauchit"),
                                             cumulative()))
specs[["mix cum_cum re"]] <- list(f = bf(ym ~ x + (1 | g)),
                                  fam = mixture(cumulative(), cumulative()))
res <- list()
for (seed in 1:3) {
  d <- mk(seed)
  for (nm in names(specs)) {
    s <- specs[[nm]]
    f <- tryCatch(q(frm(s$f, family = s$fam, data = d,
                        control = frmtmb_control(starts = 0))),
                  error = function(e) e)
    key <- paste(nm, seed)
    if (inherits(f, "error")) {
      res[[key]] <- list(err = conditionMessage(f))
      next
    }
    set.seed(99)
    pts <- lapply(1:10, function(i) {
      f$opt$par + rnorm(length(f$opt$par), 0, 0.3)
    })
    re <- length(f$obj$env$random) > 0L
    ev <- lapply(pts, function(p) {
      list(fn = tryCatch(f$obj$fn(p), error = function(e) NA),
           gr = tryCatch(f$obj$gr(p), error = function(e) NA),
           he = if (re) NULL else tryCatch(f$obj$he(p), error = function(e) NA))
    })
    res[[key]] <- list(par = f$opt$par, ll = as.numeric(logLik(f)),
                       code = f$opt$convergence, ev = ev)
    cat(key, sprintf("ll %.6f code %d", res[[key]]$ll, res[[key]]$code), "\n")
  }
}
saveRDS(res, out)
cat("ORDMIX-RV floor", arm, "done", format(Sys.time()), "\n")
