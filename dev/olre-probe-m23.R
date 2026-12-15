# Review items M2 and M3: the weighted and mo() cases, their levels on an
# arm (OLRE_ARM), and the exact profile log-likelihood over tau that shows
# whether the split is identified. Args: "fits" and/or "profiles".
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-lib.R")
what <- commandArgs(TRUE)
olre <- "gives every observation its own random effect"
line <- function(label, r) {
  if (inherits(r$fit, "error")) {
    cat(sprintf("%-40s ERROR %s\n", label, substr(conditionMessage(r$fit), 1, 80)))
  } else {
    f <- r$fit
    th <- olre_tab(f)
    th <- th[startsWith(th$key, "theta:"), , drop = FALSE]
    cat(sprintf("%-40s level=%s reasons=%s olre_warned=%s theta=%s\n", label,
                f$cert$level, paste(names(f$cert$reasons), collapse = "+"),
                olre_warned(r, olre),
                paste(sprintf("%.3f(SE %.3g)", th$est, th$se), collapse = " ")))
  }
}
# the test-cert.R fixtures
set.seed(1)
n <- 400
d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
w_cases <- list(`w 0.5/1.5, o = log(w)/2` = c(0.5, 1.5),
                `w 0.5/1.2, o = log(w)/2` = c(0.5, 1.2),
                `w 0.8, o = 0` = c(0.8, 0.8),
                `w 0.5, o = 0` = c(0.5, 0.5))
set.seed(7)
mo_n <- as.integer(Sys.getenv("OLRE_MO_N", "1000"))
e <- data.frame(x = rnorm(mo_n), z = sample(1:4, mo_n, TRUE), obs = factor(seq_len(mo_n)))
e$o <- c(0, 0.7, 0, 0.7)[e$z]
e$y <- 1 + e$x + rnorm(mo_n, 0, 0.5) + rnorm(mo_n, 0, 0.5 * exp(e$o))

if ("fits" %in% what) {
  for (k in names(w_cases)) {
    wv <- w_cases[[k]]
    d$w <- rep(wv, length.out = n)
    d$o <- if (wv[1] == wv[2]) 0 else 0.5 * log(d$w)
    line(k, olre_run(frm(bf(y | weights(w) ~ x + (1 | obs), sigma ~ 1 + offset(o)),
                         data = d)))
  }
  line(sprintf("mo + offset 0/.7/0/.7, n %d", mo_n),
       olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z) + offset(o)), data = e)))
}

if ("profiles" %in% what) {
  ll_w <- function(p, tau, w, o) {
    s <- exp(p[3] + o)
    r <- d$y - p[1] - p[2] * d$x
    sum(-w * log(s) - w / 2 * log(2 * pi) + 0.5 * log(2 * pi * s^2 / w) +
          stats::dnorm(r, 0, sqrt(tau^2 + s^2 / w), log = TRUE))
  }
  taus <- c(0.01, 0.1, 0.2, 0.35, 0.5, 0.65)
  for (k in names(w_cases)) {
    wv <- w_cases[[k]]
    w <- rep(wv, length.out = n)
    o <- if (wv[1] == wv[2]) 0 else 0.5 * log(w)
    pl <- vapply(taus, function(t) {
      fn <- function(p) { v <- -ll_w(p, t, w, o); if (is.finite(v)) v else 1e10 }
      o1 <- stats::optim(c(1, 1, log(0.6)), fn, control = list(reltol = 1e-12, maxit = 5000))
      -stats::optim(o1$par, fn, method = "BFGS", control = list(reltol = 1e-14))$value
    }, 0)
    cat(sprintf("PROFILE %-26s sum(1-w)=%5.1f ", k, sum(1 - w)),
        paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
  }
  ll_mo <- function(p, tau) {
    r <- e$y - p[1] - p[2] * e$x
    zeta <- exp(c(0, p[5:7])); zeta <- zeta / sum(zeta)
    m <- c(0, cumsum(zeta))[e$z]
    s <- exp(p[3] + p[4] * m + e$o)
    sum(stats::dnorm(r, 0, sqrt(tau^2 + s^2), log = TRUE))
  }
  taus <- c(0.1, 0.25, 0.4, 0.5, 0.6, 0.75)
  pl <- vapply(taus, function(t) {
    best <- -Inf
    for (st in list(c(1, 1, log(0.5), 0, 0, 0, 0), c(1, 1, log(0.3), 1, 0, 0, 0),
                    c(1, 1, log(0.8), -1, 0, 0, 0), c(1, 1, log(0.5), 0.5, 1, -1, 1))) {
      v <- -stats::optim(st, function(p) -ll_mo(p, t), method = "BFGS",
                         control = list(reltol = 1e-14, maxit = 5000))$value
      best <- max(best, v)
    }
    best
  }, 0)
  cat(sprintf("PROFILE mo + offset 0/.7/0/.7, n %d ", mo_n),
      paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
}
cat("M23 PROBE DONE\n")
