# Reviewer: the one-step (OSA) density of cumulative() with cs() where a
# row's thresholds cross for a category the row does NOT take. The data
# path is finite there (that row's own category is fine); the base OSA
# density masked on the probability scale. Also a fitted cs() model's
# residuals(type = "osa") with a row whose other thresholds cross.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-osa.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
osa <- methods::getClass("osa", where = asNamespace("RTMB"))
raw <- c(-1, log(0.5), log(1))   # tau = -1, -0.5, 0.5
# row 1: no offsets; row 2: threshold 2 lifted above threshold 3 (cat 3
# crossed), y = 1; row 3: same offsets, y = 4
cs <- matrix(c(0, 0, 0, 0, -2, 0, 0, -2, 0), 3, 3, byrow = TRUE)
for (lk in c("logit", "probit", "cauchit")) {
  fam <- cumulative(lk)
  dp <- list(mu = c(0, 0, 0), disc = c(1, 1, 1), .cs = cs)
  y <- c(2, 1, 4)
  a <- fam$lpdf(y, dp, list(), list(tau_raw = raw))
  b <- fam$lpdf(methods::new(osa, x = as.numeric(y),
                             keep = matrix(1, 3, 1)), dp, list(),
                list(tau_raw = raw))
  cat(sprintf("OSA cs %-8s data: %s | osa: %s\n", lk,
              paste(format(a, digits = 10), collapse = " "),
              paste(format(as.numeric(b), digits = 10), collapse = " ")))
  # hurdle_cumulative: the same rows through the hurdle
  fh <- hurdle_cumulative(lk)
  dph <- c(dp, list(hu = c(0.2, 0.2, 0.2)))
  ah <- tryCatch(fh$lpdf(y, dph, list(), list(tau_raw = raw)),
                 error = function(e) conditionMessage(e))
  cat(sprintf("HURDLE cs %-8s data: %s\n", lk,
              paste(format(ah, digits = 10), collapse = " ")))
}

# a fitted cs() model, then OSA residuals on rows whose other categories
# cross at the fit
set.seed(20261203)
n <- 300
d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
u <- rlogis(n) + 0.5 * d$x
d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
fit <- suppressWarnings(frm(y ~ cs(x), family = cumulative(), data = d))
est <- fit$estimates
lp <- Filter(function(l) identical(l$dpar, "mu"), fit$frame$linpreds)[[1L]]
b <- est[[lp$cs[[1L]]$par]]
tau <- frmtmb:::ord_threshold_values(family(fit), est$tau_raw)
thr <- matrix(tau, n, 3, byrow = TRUE) - outer(d$x, b)
crossed <- which(apply(thr, 1, function(t) any(diff(t) <= 0)))
cat("fit logLik", format(as.numeric(logLik(fit)), digits = 12),
    "cs", format(b, digits = 5), "rows with crossed thresholds:",
    length(crossed), "\n")
r <- tryCatch(residuals(fit, type = "osa")[, "Estimate"],
              error = function(e) {
                cat("OSA ERROR", conditionMessage(e), "\n")
                NULL
              }, warning = function(w) {
                cat("OSA WARNING", conditionMessage(w), "\n")
                NULL
              })
if (!is.null(r)) {
  cat("OSA residuals: non-finite", sum(!is.finite(r)), "of", length(r),
      "| on crossed rows", sum(!is.finite(r[crossed])), "\n")
}
cat("DONE osa", arm, "\n")
