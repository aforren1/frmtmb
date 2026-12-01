# Lane quadanchor, fix round 2: look for a fit that is pulled back and
# then reaches a finite maximum. SYMSMALL's design (15 groups of 4,
# x slope 0.5, group sd 0.8) with skew-normal residuals of true alpha
# <a>, seeds <s>, fitted from alpha's stall with quadrature = TRUE. Per
# fit: whether the kept restart was pulled back, the final alpha, code,
# warning classes, and the exact log-likelihood at the estimate against
# the exact one at alpha 1e6 with the other parameters held (a rough
# look at the limit; dev/quadanchor-probe.R's exact_ll()).
#   Rscript dev/quadanchor-pullfinite.R <a> <seeds>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
exact_tol <- 1e-9
al <- as.numeric(a[1])
for (s in eval(parse(text = a[2]))) {
  set.seed(s)
  d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
  d$y <- 0.5 * d$x + stats::rnorm(15, 0, 0.8)[d$g] + sn(60, al)
  w <- character()
  f <- withCallingHandlers(
    frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1), family = skew_normal(),
        data = d, quadrature = TRUE, start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  esc <- f$opt$stationary_escape
  p <- f$opt$par
  ia <- which(names(p) == "betad")[2]
  q <- p
  q[ia] <- sign(p[ia]) * 1e6
  cat(sprintf(paste0("seed %d alpha %.4g code %d pulled %s kept_pulled %s",
                     " exact %.6f exact_at_1e6 %.6f warns %s\n"),
              s, p[ia], f$opt$convergence,
              format(esc[["pulled"]] %||% NA), format(esc[["kept_pulled"]] %||% NA),
              exact_ll(p, d, FALSE), exact_ll(q, d, FALSE),
              paste(unique(w), collapse = ",")))
}
