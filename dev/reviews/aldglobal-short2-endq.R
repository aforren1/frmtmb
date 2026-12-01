# Short check of aldglobal fix round 2, S1: the end-of-range check says
# "no maximum" when the profile still rises halfway to the end. Is it
# ever said on a model that HAS a maximum (a false refusal)? Data with a
# small or large true quantile (asymmetric Laplace with p 0.01 to 0.99),
# a constant sigma and sigma ~ z. A maximum exists when the profile at an
# inner quantile (the reference's best over [1e-4, 1 - 1e-4]) is above
# both limits (the profile at 1e-10 and 1 - 1e-10) by more than 1e-6.
#   Rscript dev/reviews/aldglobal-short2-endq.R <seeds>
lib_arg <- "lane"
seeds <- eval(parse(text = commandArgs(TRUE)[1]))
source("dev/reviews/aldglobal-review-common.R")
ralap <- function(n, p) {
  # asymmetric Laplace, quantile p at 0, scale 1
  u <- stats::rexp(n); v <- stats::rexp(n)
  u / p - v / (1 - p)
}
prof_const <- function(X, y, w, p) {
  W <- sum(w)
  W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w), p) - log(W)) - W
}
prof_scale <- function(X, y, z, w, p) {
  W <- sum(w)
  stats::optimize(function(g) {
    W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w) - g * z, p) -
                                      log(W)) - g * sum(w * z) - W
  }, c(-8, 8) / stats::sd(z), maximum = TRUE, tol = 1e-10)$objective
}
tab <- NULL
for (p0 in c(0.01, 0.03, 0.97, 0.99)) for (n in c(30, 200)) for (s in seeds) {
  set.seed(31000 + 100 * s + n + round(100 * p0))
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + exp(0.3 * d$z) * ralap(n, p0)
  X <- cbind(1, d$x); w <- rep(1, n)
  for (kind in c("const", "scale")) {
    fo <- if (kind == "const") bf(y ~ x) else bf(y ~ x, sigma ~ z)
    r <- cap(frm(fo, family = asym_laplace(), data = d))
    f <- r$v
    if (inherits(f, "error")) next
    ce <- f$opt$ald_cert
    nomax <- grepl("has no maximum", ce$local %||% "")
    q <- frmtmb:::eval_dpars(f)[[1L]]$quantile[1L]
    if (kind == "const") {
      inner <- ref_inner_p(X, d$y, log(w), 1e-4, 1 - 1e-4)
      inner_ll <- n * inner$h + n * log(n) - n
      lim <- max(prof_const(X, d$y, w, 1e-10), prof_const(X, d$y, w, 1 - 1e-10))
    } else {
      ri <- ref_est(X, d$y, d$z, w, p_lo = 1e-4, p_hi = 1 - 1e-4, ngrid = 401)
      inner_ll <- ri$ll
      lim <- max(prof_scale(X, d$y, d$z, w, 1e-10),
                 prof_scale(X, d$y, d$z, w, 1 - 1e-10))
    }
    hasmax <- inner_ll > lim + 1e-6
    ll <- as.numeric(logLik(f))
    flag <- if (nomax && hasmax) "FALSE-REFUSAL" else
      if (isTRUE(ce$global) && !hasmax) "GLOBAL-NO-MAX" else
      if (isTRUE(ce$global) && inner_ll - ll > 1e-6) "GLOBAL-BELOW" else ""
    cat(sprintf(paste0("p0 %.2f n %3d s%d %-5s code %d global %-5s nomax %-5s ",
                       "q %.3g ll %.6f | inner max %.6f limit %.6f hasmax %-5s %s\n"),
                p0, n, s, kind, f$opt$convergence, isTRUE(ce$global), nomax, q,
                ll, inner_ll, lim, hasmax, flag))
    tab <- rbind(tab, data.frame(kind = kind, glob = isTRUE(ce$global),
                                 nomax = nomax, hasmax = hasmax, flag = flag))
  }
}
for (k in split(tab, tab$kind)) {
  cat(sprintf(paste0("SUMMARY %s: n %d | global %d | no-maximum said %d | ",
                     "has a maximum %d | false refusal %d | global without a ",
                     "maximum %d | global below the inner max %d\n"),
              k$kind[1], nrow(k), sum(k$glob), sum(k$nomax), sum(k$hasmax),
              sum(k$flag == "FALSE-REFUSAL"), sum(k$flag == "GLOBAL-NO-MAX"),
              sum(k$flag == "GLOBAL-BELOW")))
}
cat("DONE\n")
