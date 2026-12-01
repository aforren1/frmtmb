# Lane aldglobal, fix round 2, item S5: does a quantile_elf() model with a
# nonlinear body and a group term get the sawtooth scan on the fit frm()
# returns? nl_fit_probed() can return a refit (a sign probe's, a pole
# escape's), which runs unannounced. The data are the tooth test's
# (seed 20261123, groups of 4, quantile 0.9, smoothing 0.25), where the
# linear model warns frmtmb_laplace_sawtooth.
#   Rscript dev/aldglobal-nlscan.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal-common.R")
set.seed(20261123)
n <- 80
d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / 4), each = 4)))
u <- rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
d$y <- 1 + 0.5 * d$x + u + rnorm(n)
calls <- new.env()
calls$n <- 0L
if (exists("elf_sawtooth_mark", ns)) {
  orig <- ns$elf_sawtooth_mark
  utils::assignInNamespace("elf_sawtooth_mark", function(fit, ...) {
    calls$n <- calls$n + 1L
    orig(fit, ...)
  }, "frmtmb")
}
fos <- list(
  linear = bf(y ~ x + (1 | g), quantile = 0.9),
  nl = bf(y ~ a + b * x, a ~ 1 + (1 | g), b ~ 1, nl = TRUE, quantile = 0.9),
  nlexp = bf(y ~ a + exp(lb) * x, a ~ 1 + (1 | g), lb ~ 1, nl = TRUE,
             quantile = 0.9))
for (nm in names(fos)) {
  calls$n <- 0L
  r <- cap(frm(fos[[nm]], family = quantile_elf(smoothing = 0.25), data = d))
  f <- r$v
  if (inherits(f, "error")) {
    cat(nm, "ERROR", conditionMessage(f), "\n")
    next
  }
  cat(sprintf(paste0("%-7s code %d ll %.6f | scan calls %d | elf_scan on ",
                     "the returned fit %s | %s\n"),
              nm, f$opt$convergence, as.numeric(logLik(f)), calls$n,
              !is.null(f$opt$elf_scan),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  for (m in r$m) cat("   MSG:", substr(m, 1, 200), "\n")
}
cat("DONE\n")
