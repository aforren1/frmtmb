# Lane certlow item 2 (b2): the ordinal ridge of dev/certlow-p2.R moved
# along the ridge (a, k, log sd) -> (s a, k / s, log sd + log s) to
# k = kt and refitted from there with restarts = 0, as test-cert-flat.R's
# gaussian ridge, so that the flat test (not the standard-error check)
# names it. Per fit as in certlow-p2.R.
# Usage: Rscript dev/certlow-p2b.R <before|after> [ndraw]
source("dev/certlow-head.R")
a <- commandArgs(trailingOnly = TRUE)
ndraw <- if (length(a) >= 2) as.integer(a[[2]]) else 5L
ridge_ord <- function(seed, k) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(8), each = 25)))
  d$x <- stats::rnorm(nrow(d))
  u <- stats::rnorm(8, 0, 0.6)[d$g]
  lat <- 0.3 * d$x + exp(0.3 + u)^0.8 + stats::rlogis(nrow(d), 0, 0.3)
  d$y <- as.integer(cut(lat, stats::quantile(lat, c(0, 0.25, 0.5, 0.75, 1)),
                        include.lowest = TRUE))
  d$x <- d$x * (1 + 2e-15 * k)
  d
}
form <- bf(y ~ c0 + exp(a)^k, c0 ~ 0 + x, a ~ 1 + (1 | g), k ~ 1, nl = TRUE)
pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
moved_fit <- function(d, kt) {
  opt <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                   eval.max = 2000))
    p <- o$par
    it <- which(names(par) == "theta")
    s <- p[3L] / kt
    p[2L] <- p[2L] * s
    p[3L] <- kt
    p[it] <- p[it] + log(abs(s))
    list(par = p, objective = fn(p), convergence = 0L,
         message = "relative convergence (4)")
  }
  f0 <- suppressWarnings(suppressMessages(frm(
    form, data = d, family = cumulative(), prior = pr,
    control = frmtmb_control(optimizer = opt, restarts = 0))))
  suppressWarnings(suppressMessages(frm(
    form, data = d, family = cumulative(), prior = pr,
    start = f0$estimates[intersect(c("beta", "tau_raw", "theta"),
                                   names(f0$estimates))],
    control = frmtmb_control(restarts = 0))))
}
tot <- 0L
nbad <- 0L
for (seed in c(77, 81)) {
  for (kt in c(20, 80)) {
    for (k in seq_len(ndraw) - 1L) {
      fit <- tryCatch(moved_fit(ridge_ord(seed, k), kt), error = function(e) {
        cat("ridge", seed, kt, k, "error:", conditionMessage(e), "\n")
        NULL
      })
      if (is.null(fit)) next
      fl <- fit$cert$evidence$flat
      se <- sqrt(diag(suppressWarnings(vcov(fit))))
      nanr <- names(se)[!is.finite(se)]
      lost <- ns$sdr_of(fit)$se_lost
      N <- attr(fl$pars, "null")
      Hs <- attr(fl$pars, "hess")
      on <- ns$outer_par_names(fit)
      ld <- NULL
      if (is.matrix(N) && is.matrix(Hs)) {
        D <- sqrt(abs(diag(Hs)))
        Q <- qr.Q(qr(N * D))
        ld <- stats::setNames(sqrt(rowSums(Q^2)), on)
      }
      # a NaN vcov() row whose parameter no verdict names
      named <- c(names(lost), attr(fl$pars, "outer"))
      fx <- fixef(fit, flatten = FALSE)
      tot <- tot + 1L
      cat(sprintf("ridge %d kt %d k %d level %-12s [%s] flat %s ratio %.3g [%s] lost [%s] | vcov NaN: %s\n",
                  seed, kt, k, fit$cert$level,
                  paste(names(fit$cert$reasons), collapse = ";"),
                  isTRUE(fl$flat), fl$ratio %||% NA,
                  paste(fl$pars, collapse = ","),
                  paste(names(lost), collapse = ","),
                  if (length(nanr)) paste(nanr, collapse = ",") else "none"))
      if (!is.null(ld)) {
        cat("   loadings:", paste(sprintf("%s=%.2g", names(ld), ld),
                                  collapse = " "), "\n")
      }
    }
  }
}
cat("fits", tot, "\n")
cat("P2B DONE\n")
