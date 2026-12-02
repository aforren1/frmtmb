# Lane ordmix (round of 2026-11-30), backlog 5653: does a fit move with
# the scale of constant case weights? Per seed, weights 1, 1/1000 and 10,
# the per-unit logLik (logLik / w) and the largest parameter difference
# from weights 1. The construction of dev/reviews/ordstarts-short-p9.R
# (cum_sratio without random effects, n = 1000, arms A0 = starts = 0 and
# D = the default), and one family outside the ordinal mixtures:
#   gaugau  mixture(gaussian(), gaussian()), y ~ x, n = 500, two classes
#           0.4 / 0.6 with means 1.5 x + 1 and -0.8 x - 1, sd 1 (A0 = D:
#           no swap or jittered start runs for it).
# A pair counts as DIFFERENT when the per-unit logLik moves by more than
# 1e-4 or a parameter by more than 1e-2 (p9's rule).
#   Rscript dev/ordmix-r86-wsweep.R <arm> <family> <seeds> <out.tsv>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
famname <- args[2]
seeds <- eval(parse(text = args[3]))
out <- args[4]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
mk <- function(seed) {
  if (famname == "cum_sratio") {
    n <- 1000
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n))
    cls <- rbinom(n, 1, 0.4)
    lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rlogis(n)
    d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
  } else {
    n <- 500
    set.seed(seed)
    d <- data.frame(x = rnorm(n))
    cls <- rbinom(n, 1, 0.4)
    d$y <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rnorm(n)
  }
  d
}
form <- if (famname == "cum_sratio") bf(y | weights(w) ~ x + z) else
  bf(y | weights(w) ~ x)
fam <- function() {
  if (famname == "cum_sratio") mixture(cumulative(), sratio()) else
    mixture(gaussian(), gaussian())
}
arms <- if (famname == "cum_sratio") c("A0", "D") else "D"
q <- function(e) suppressWarnings(suppressMessages(e))
first <- !file.exists(out)
for (seed in seeds) {
  d <- mk(seed)
  res <- list()
  for (w in c(1, 1 / 1000, 10)) {
    d$w <- w
    for (a in arms) {
      ctl <- if (a == "A0") frmtmb_control(starts = 0) else frmtmb_control()
      t0 <- proc.time()[["elapsed"]]
      f <- q(frm(form, family = fam(), data = d, control = ctl))
      ms <- f$opt$mixture_starts
      res[[paste(a, w)]] <- list(ll = as.numeric(logLik(f)) / w,
                                 par = f$opt$par, code = f$opt$convergence,
                                 msg = f$opt$message, evals = f$opt$evals,
                                 el = proc.time()[["elapsed"]] - t0,
                                 sw = if (is.null(ms)) NA else
                                   ms[["swapped"]])
    }
  }
  for (a in arms) {
    r1 <- res[[paste(a, 1)]]
    for (w in c(1, 1 / 1000, 10)) {
      r <- res[[paste(a, w)]]
      dll <- r$ll - r1$ll
      dp <- max(abs(r$par - r1$par))
      row <- data.frame(arm = arm, family = famname, seed = seed, run = a,
                        w = w, ll_unit = r$ll, dll = dll, dpar = dp,
                        different = abs(dll) > 1e-4 || dp > 1e-2,
                        code = r$code, evals = r$evals, el = r$el,
                        swapped = r$sw, msg = r$msg)
      utils::write.table(row, out, sep = "\t", quote = FALSE,
                         row.names = FALSE, col.names = first,
                         append = !first)
      first <- FALSE
      cat(sprintf("seed %2d %-2s w %-6g ll/w %.6f dll %+.3g dpar %.3g code %d%s\n",
                  seed, a, w, r$ll, dll, dp, r$code,
                  if (row$different) "  DIFFERENT" else ""))
    }
  }
}
cat("DONE\n")
