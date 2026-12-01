# Review of lane quadanchor: SYMSMALL and WEAK under the Laplace
# approximation (quadrature = FALSE) on the lane library: where does
# alpha stop, and is a run-off said? Also the lane's quadrature fit's
# standard-error verdicts for alpha at a silent ending.
#   Rscript quadanchor-review-laplace.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
mk <- function(case) {
  if (case == "symsmall") {
    set.seed(1001)
    d <- data.frame(x = rnorm(60), g = factor(rep(1:15, each = 4)))
    d$y <- 0.5 * d$x + rnorm(15, 0, 0.8)[d$g] + rnorm(60)
  } else {
    set.seed(1004)
    stats::rnorm(60 + 15 + 60)
    d <- data.frame(x = rnorm(50), g = factor(rep(1:10, each = 5)))
    d$y <- 0.5 * d$x + rnorm(10, 0, 1.5)[d$g] + sn(50, 1.5)
  }
  d
}
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
for (case in c("symsmall", "weak")) {
  for (k in c(1, 6)) {
    d <- mk(case)
    d$y <- d$y * (1 + 2e-15 * k)
    for (q in c(FALSE, TRUE)) {
      w <- character()
      f <- withCallingHandlers(
        frm(fo, family = skew_normal(), data = d, quadrature = q,
            start = list(betad = c(0, 0))),
        warning = function(x) {
          w <<- c(w, paste0(class(x)[1], ": ", substr(conditionMessage(x),
                                                       1, 120)))
          invokeRestart("muffleWarning")
        }, message = function(x) invokeRestart("muffleMessage"))
      se <- tryCatch(sqrt(diag(vcov(f))), error = function(e) NA)
      cat(sprintf("%s k %d quadrature %s ll %.6f alpha %.6g code %d se_alpha %s\n",
                  case, k, q, as.numeric(logLik(f)),
                  f$opt$par[[length(f$opt$par) - 1L]], f$opt$convergence,
                  format(se[length(se) - 1L], digits = 4)))
      lost <- tryCatch(frmtmb:::sdr_of(f)$se_lost, error = function(e) NULL)
      if (length(lost)) cat("  se_lost:", paste(names(lost), lost), "\n")
      for (x in w) cat("  WARN", x, "\n")
    }
  }
}
cat("END\n")
