# Lane quadanchor: the assertion of test-quad-anchor.R's "a quadrature fit
# reads its value at its estimate, or says not" on every rounding
# k = 0..20 (response times 1 + 2e-15 k), one BLAS per process.
#   Rscript dev/quadanchor-testulp.R <lib|base> [k...]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
allowed <- c("could not tape the Gauss-Kronrod rule at the estimate",
             "ran on to where no Gauss-Kronrod rule can be taped",
             "did not settle the Gauss-Kronrod rule",
             "Optimizer did not report convergence",
             "Large maximum absolute gradient at the optimum",
             "Standard errors are not available for")
set.seed(1001)
d0 <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
d0$y <- 0.5 * d0$x + stats::rnorm(15, 0, 0.8)[d0$g] + stats::rnorm(60)
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
npass <- 0L
ks <- if (length(a) > 1) eval(parse(text = a[2])) else 0:20
for (k in ks) {
  d <- d0
  d$y <- d$y * (1 + 2e-15 * k)
  seen <- FALSE
  runoff <- FALSE
  other <- character()
  fit <- withCallingHandlers(
    frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0))),
    warning = function(w) {
      m <- conditionMessage(w)
      if (inherits(w, "frmtmb_quad_unanchored")) seen <<- TRUE
      if (inherits(w, "frmtmb_quad_runoff")) runoff <<- TRUE
      if (!any(vapply(allowed, grepl, NA, x = m, fixed = TRUE))) {
        other <<- c(other, substr(m, 1, 80))
      }
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  esc <- fit$opt$stationary_escape
  v <- ns$quad_reanchored_fn(fit)(fit$opt$par)
  ok <- if (is.finite(v)) {
    abs(fit$opt$objective - v) <= 1e-4 * esc[["gain"]]
  } else {
    seen && !is.null(fit$opt$quad_unanchored)
  }
  ok <- ok && !length(other) &&
    identical(runoff, isTRUE(esc[["kept_pulled"]] > 0))
  npass <- npass + ok
  cat(sprintf("k %2d %s rule %s reported %.8f gap %s runoff %s other %s\n",
              k,
              if (ok) "PASS" else "FAIL", format(v, digits = 10),
              fit$opt$objective,
              if (is.finite(v)) format(abs(fit$opt$objective - v),
                                       digits = 3) else "-", runoff,
              paste(other, collapse = " | ")))
}
cat("PASS", npass, "of", length(ks), "\n")
