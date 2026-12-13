# rel089 flat fix, main's three defect decisions: the fits behind them,
# read before and after the change (whichever build rellib-r30 holds, on
# whichever BLAS runs this): the certificate's records, the flat
# evidence (with se_first and seconds where the build has them), and what
# vcov() shows.
#   Rscript dev/rel089-flatfix/defect-vcov.R > log
source("dev/rel089-flatfix/probe-lib.R")
cat("frmtmb", format(packageVersion("frmtmb")), "installed",
    format(file.mtime(system.file("R", "frmtmb.rdb", package = "frmtmb"))), "\n")
show <- function(label, fit, warn, secs) {
  cat("\n=====", label, sprintf("(fit %.2f s)", secs), "\n")
  for (x in warn) cat("  WARN:", substr(gsub("\n", " ", x), 1, 200), "\n")
  ce <- fit$cert
  cat("  level:", ce$level, "\n")
  for (r in names(ce$reasons)) {
    cat("    record", r, ce$reasons[[r]]$level, "pars:",
        paste(ce$reasons[[r]]$pars, collapse = ", "), "\n")
  }
  fl <- ce$evidence$flat
  cat(sprintf("  flat: run %s flat %s ratio %.3g coords %s se_first %s seconds %.3f\n",
              fl$run, fl$flat, fl$ratio, fl$coords, format(fl$se_first %||% NA),
              fl$seconds %||% NA))
  v <- withCallingHandlers(vcov(fit), warning = function(w) {
    cat("  vcov WARN:", substr(gsub("\n", " ", conditionMessage(w)), 1, 200), "\n")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  se <- sqrt(diag(v))
  cat("  vcov SE:\n")
  for (i in seq_along(se)) cat(sprintf("    %-44s %12.5g\n", names(se)[i], se[i]))
  gp <- tryCatch(summary(fit)$gp, error = function(e) NULL)
  if (!is.null(gp)) { cat("  summary gp Est.Error:\n"); print(gp[, "Est.Error", drop = FALSE]) }
  invisible(se)
}
timed <- function(expr) {
  t0 <- Sys.time()
  r <- catch(expr)
  r$secs <- as.numeric(Sys.time() - t0, units = "secs")
  r
}
# defect 2: the three-component mixture of test-nonfinite-gradient.R
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
r <- timed(frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                           sratio("cloglog"), acat()), data = d))
show("defect 2: three-component mixture (test-nonfinite-gradient.R)", r$fit, r$warn, r$secs)
# defect 1: the mvbf fit of test-gp-by.R
gpby_data <- function(n = 60, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = round(stats::runif(n, 0, 6), 1),
                  f = factor(rep(c("a", "b", "c"), length.out = n)),
                  w = stats::runif(n, 0.5, 2))
  d$y <- 0.5 + ifelse(d$f == "a", sin(d$x),
                      ifelse(d$f == "b", cos(d$x), 0.2 * d$x)) +
    stats::rnorm(n, 0, 0.3)
  d
}
d <- gpby_data()
set.seed(31)
d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(nrow(d), 0, 0.4)
r <- timed(frm(mvbf(bf(y ~ gp(x, by = f, k = 8)), bf(y2 ~ gp(x, k = 6))) +
                 set_rescor(FALSE), data = d, family = gaussian()))
show("defect 1: mvbf y2 ~ gp(x, k = 6) (test-gp-by.R)", r$fit, r$warn, r$secs)
# defect 3: the degree-8 design with (1 | g) of test-se-reparam.R
defs(file.path(tt, "test-se-reparam.R"))
t0 <- Sys.time()
rr <- reparam_edge_fit(8, 1)
secs <- as.numeric(Sys.time() - t0, units = "secs")
cat("  evals", rr$value$opt$evals, "\n")
se <- show("defect 3: reparam_edge_fit(8, 1) (test-se-reparam.R)", rr$value, rr$warnings, secs)
cat("  coefficient SE / lm SE - 1:", signif(se[seq_along(coef(rr$lm))] / reparam_lm_se(rr) - 1, 3), "\n")
cat("\nDEFECT VCOV DONE\n")
