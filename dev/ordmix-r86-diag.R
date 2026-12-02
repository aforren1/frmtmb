# Lane ordmix (round of 2026-11-30), backlogs 5611 and 6138: what the
# fit-end checks say on the two cs() endings. Data: gen() of
# dev/reviews/ordstart-review-sweep.R (n = 300, K = 4, logit noise),
# bf(y ~ cs(x) + z), mixture(sratio(), acat()), the default fit.
#   seed 1: test-ordinal-mixture.R's "a threshold with no standard error"
#           data (5611: component 1 a step function, component 2's
#           thresholds without a standard error);
#   seed 4: a flat direction on a cs() coefficient (6138).
# Per seed: logLik, code, every warning at the fit and at the first
# summary(), the degeneracy rows, and the fixef() rows whose standard
# error is NaN or above 100.
#   Rscript dev/ordmix-r86-diag.R <arm> <seeds> <out.txt> [starts]
#     starts: an integer for frmtmb_control(starts = ), else the default
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
sink(args[3], split = TRUE)
ctl <- if (length(args) > 3) frmtmb_control(starts = as.integer(args[4])) else
  frmtmb_control()
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
gen <- function(seed, n = 300, K = 4) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rlogis(n)
  cuts <- stats::quantile(lat, seq_len(K - 1) / K)
  d$y <- 1L + rowSums(outer(lat, cuts, ">"))
  d
}
grab <- function(expr) {
  w <- character()
  cl <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    cl <<- c(cl, paste(class(x), collapse = ","))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w, cl = cl)
}
for (s in seeds) {
  r <- grab(frm(bf(y ~ cs(x) + z), family = mixture(sratio(), acat()),
                data = gen(s), control = ctl))
  f <- r$v
  cat(sprintf("\n=== seed %d: ll %.4f code %d (%s)\n", s,
              as.numeric(logLik(f)), f$opt$convergence, f$opt$message))
  cat("fit warnings:", length(r$w), "\n")
  for (i in seq_along(r$w)) cat(" [", r$cl[i], "]", r$w[i], "\n")
  sm <- grab(summary(f))
  cat("summary() warnings:", length(sm$w), "\n")
  for (i in seq_along(sm$w)) cat(" [", sm$cl[i], "]", sm$w[i], "\n")
  dg <- frmtmb:::mixture_ord_degeneracy(f, "y")
  print(dg)
  fx <- suppressWarnings(fixef(f))
  bad <- is.nan(fx[, "Est.Error"]) | fx[, "Est.Error"] > 100
  cat("fixef rows with SE NaN or above 100:\n")
  print(fx[bad, , drop = FALSE])
  cat("max |estimate|:", max(abs(fx[, "Estimate"])), "\n")
}
cat("DONE\n")
sink()
