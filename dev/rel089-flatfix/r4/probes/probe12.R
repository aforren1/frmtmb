# Review of the defect fixes, B: what vcov() showed for the mixture under
# the rule before B (the flat verdict on mu1_x, mu1_Intercept[1] and the
# first gap), rebuilt on the installed build: the outer covariance and
# vcov()'s, side by side.
#   Rscript dev/rel089-flatfix/review/probe12.R
.libPaths(c(Sys.getenv("PROBE_LIB", "C:/Users/adf44/source/r/rellib-r30"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
`%||%` <- function(x, y) if (is.null(x)) y else x
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
invisible(list(rnorm(n), sample(c("a", "b"), n, TRUE), rbinom(n, 1, 0.4),
               rlogis(n), runif(n), runif(n, 0.5, 2)))
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
fo <- function() suppressWarnings(suppressMessages(
  frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"), acat()), data = d)))
for (mode in c("now", "pre-B")) {
  fit <- fo()
  if (mode == "pre-B") {
    held <- fit$cert$reasons$ord_unplaced$pars
    on <- ns$outer_par_names(fit); lab <- ns$cert_flat_names(fit)
    cn <- fit$cache$cert_named
    fit$cache$cert_named <- setdiff(cn, c(held, lab[on %in% held]))
    fl <- ns$cert_flat_check(fit)
    fit$cache$cert_named <- cn
    cat("pre-B flat:", fl$flat, signif(fl$ratio, 3), paste(fl$pars, collapse = ", "), "\n")
    if (isTRUE(fl$flat)) ns$cert_flat_lose(fit, attr(fl$pars, "outer"), attr(fl$pars, "null"), attr(fl$pars, "hess"))
  }
  sdr <- suppressWarnings(ns$sdr_of(fit))
  V <- sdr$cov.fixed
  cat("\n==", mode, "outer cov.fixed diag:\n")
  print(signif(setNames(diag(V), ns$cert_flat_names(fit)), 4))
  cat("  NaN entries per row:", paste(ns$cert_flat_names(fit), rowSums(is.nan(V)), collapse = "; "), "\n")
  vv <- suppressWarnings(suppressMessages(vcov(fit)))
  cat("  vcov() SE:\n"); print(signif(sqrt(diag(vv)), 5))
}
cat("PROBE12 DONE\n")
