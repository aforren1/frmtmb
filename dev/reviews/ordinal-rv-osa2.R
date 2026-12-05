# Reviewer, short check of fix round 1: one-step (OSA) densities against
# the data path, lane build.
# - cumulative with cs(): crossed category not observed, and observed
# - sratio, cratio, acat with the same cs() offsets
# - cumulative without cs() far out (eta 40 .. 1e8), every link
# - the fitted n 300 cs() case of ordinal-rv-osa.R
# - grouped thresholds: OSA refused by name on a fit
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "\n")
osa <- methods::getClass("osa", where = asNamespace("RTMB"))
osa_lpdf <- function(fam, y, dp, ex) {
  as.numeric(fam$lpdf(methods::new(osa, x = as.numeric(y),
                                   keep = matrix(1, length(y), 1)),
                      dp, list(), ex))
}
fmt <- function(v) paste(format(v, digits = 10), collapse = " ")
# thresholds -1, -0.5, 0.5; rows 2..4 have category 3 crossed (tau_2 - cs
# above tau_3); y = 2, 1, 4, 3 (row 4 observes the crossed category)
raw <- c(-1, log(0.5), log(1))
cs <- matrix(c(0, 0, 0, 0, -2, 0, 0, -2, 0, 0, -2, 0), 4, 3, byrow = TRUE)
y <- c(2, 1, 4, 3)
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  for (lk in c("logit", "probit", "cloglog", "cauchit")) {
    fam <- get(fn)(lk)
    dp <- list(mu = rep(0.3, 4), disc = rep(1, 4), .cs = cs)
    ex <- list(tau_raw = if (fn == "cumulative") raw else c(-1, -0.5, 0.5))
    a <- fam$lpdf(y, dp, list(), ex)
    b <- osa_lpdf(fam, y, dp, ex)
    same <- identical(is.nan(a), is.nan(b)) &&
      all(abs(a[is.finite(a)] - b[is.finite(a)]) <=
            64 * .Machine$double.eps * pmax(1, abs(a[is.finite(a)])))
    cat(sprintf("CS %-10s %-8s data: %s | osa: %s | agree %s\n", fn, lk,
                fmt(a), fmt(b), same))
  }
}
# no cs(), far out: each category at each eta, every link
tau3 <- c(-1, 0.5, 2)
for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  for (lk in c("logit", "probit", "probit_approx", "cloglog", "cauchit",
               if (fn %in% c("cumulative", "acat")) "softit")) {
    fam <- get(fn)(lk)
    rw <- if (fn == "cumulative") c(-1, log(1.5), log(1.5)) else tau3
    worst <- 0
    nbad <- 0
    for (eta in c(-1e8, -1e4, -1000, -60, -40, 0, 40, 60, 1000, 1e4, 1e8)) {
      yy <- 1:4
      dp <- list(mu = rep(eta, 4), disc = rep(1, 4))
      a <- fam$lpdf(yy, dp, list(), list(tau_raw = rw))
      b <- osa_lpdf(fam, yy, dp, list(tau_raw = rw))
      ok <- is.finite(a)
      nbad <- nbad + sum(ok & !is.finite(b))
      if (any(ok & is.finite(b))) {
        worst <- max(worst, abs(a - b)[ok & is.finite(b)] /
                       pmax(1, abs(a[ok & is.finite(b)])))
      }
    }
    cat(sprintf("FAR %-10s %-13s osa non-finite where data finite: %d | max rel diff %.2e\n",
                fn, lk, nbad, worst))
  }
}
# the fitted cs() case
set.seed(20261203)
n <- 300
d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
u <- rlogis(n) + 0.5 * d$x
d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
fit <- suppressWarnings(frm(y ~ cs(x), family = cumulative(), data = d))
r <- withCallingHandlers(residuals(fit, type = "osa")[, "Estimate"],
                         warning = function(w) {
                           cat("OSA WARNING", conditionMessage(w), "\n")
                           invokeRestart("muffleWarning")
                         })
cat("FIT cs OSA non-finite", sum(!is.finite(r)), "of", length(r), "\n")
# the same data under sratio and acat with cs()
for (fm in list(quote(sratio()), quote(acat("probit")))) {
  f2 <- suppressWarnings(frm(y ~ cs(x), family = eval(fm), data = d))
  r2 <- tryCatch(suppressWarnings(residuals(f2, type = "osa")[, "Estimate"]),
                 error = function(e) NA)
  cat("FIT cs", deparse(fm), "OSA non-finite", sum(!is.finite(r2)), "of",
      length(r2), "\n")
}
# grouped thresholds with cs(): the fit and the OSA answer
d$g <- factor(rep(c("a", "b"), length.out = n))
fg <- tryCatch(suppressWarnings(frm(y | thres(gr = g) ~ cs(x),
                                    family = cumulative(), data = d)),
               error = function(e) conditionMessage(e))
if (is.character(fg)) {
  cat("GR cs fit:", substr(fg, 1, 160), "\n")
} else {
  cat("GR cs fit logLik", format(as.numeric(logLik(fg)), digits = 12), "\n")
  rg <- tryCatch(residuals(fg, type = "osa"),
                 error = function(e) paste("ERROR", conditionMessage(e)))
  cat("GR cs OSA:", if (is.character(rg)) substr(rg, 1, 160) else
    paste("non-finite", sum(!is.finite(rg[, "Estimate"]))), "\n")
}
cat("DONE osa2\n")
