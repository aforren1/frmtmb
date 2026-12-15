# Reviewer's probes of the olre verdict's proof.
# Usage: Rscript olre-rev-probe.R <lib-or-"none">
a <- commandArgs(trailingOnly = TRUE)
front <- if (identical(a[1], "none")) NULL else a[1]
.libPaths(c(front, "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("HDR frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| RTMB", as.character(packageVersion("RTMB")),
    "| brms", as.character(packageVersion("brms")), "| R", R.version$minor, "\n")

run <- function(expr) {
  w <- character(0)
  f <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(fit = f, w = w)
}
show <- function(label, r) {
  cat("\n####", label, "\n")
  if (inherits(r$fit, "error")) { cat("ERROR", conditionMessage(r$fit), "\n"); return() }
  f <- r$fit
  cat("level:", f$cert$level, "| reasons:", paste(names(f$cert$reasons), collapse = ","),
      "| olre warned:", any(grepl("own random effect", r$w, fixed = TRUE)),
      "| logLik", format(as.numeric(logLik(f)), digits = 10), "\n")
  pe <- ns$par_est_se(f)
  for (cp in c("betad", "theta")) {
    if (!is.null(pe$est[[cp]])) {
      cat(" ", cp, "est", format(unlist(pe$est[[cp]]), digits = 5),
          "se", format(unlist(pe$se[[cp]]), digits = 5), "\n")
    }
  }
}

## 1. Weights multiply the log-likelihood: the trade is flat only where
## the weights average 1 in each cell. The test's w_off fixture.
set.seed(1)
n <- 400
d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE),
                obs = factor(seq_len(n)),
                h = factor(sample(seq_len(30), n, TRUE)))
d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
d$w <- rep(c(0.5, 1.2), length.out = n)
d$o <- 0.5 * log(d$w)
d$w2 <- 2
# the exact marginal: v_i integrated out of w_i * log N(y_i; m_i + v_i, s_i)
ll_exact <- function(p, tau, y, X, w, o) {
  b <- p[seq_len(ncol(X))]; s <- exp(p[ncol(X) + 1L] + o)
  r <- y - drop(X %*% b)
  V <- tau^2 + s^2 / w
  sum(-w * log(s) - w / 2 * log(2 * pi) + 0.5 * log(2 * pi * s^2 / w) +
        stats::dnorm(r, 0, sqrt(V), log = TRUE))
}
prof <- function(label, y, w, o) {
  X <- cbind(1, d$x)
  taus <- c(0.01, 0.05, 0.2, 0.35, 0.5, 0.65, 0.8)
  pl <- vapply(taus, function(t) {
    fn <- function(p) { v <- -ll_exact(p, t, y, X, w, o); if (is.finite(v)) v else 1e10 }
    o1 <- stats::optim(c(1, 1, log(0.6)), fn, control = list(reltol = 1e-12, maxit = 5000))
    -stats::optim(o1$par, fn, method = "BFGS",
                  control = list(reltol = 1e-14, maxit = 1000))$value
  }, 0)
  cat(label, "profile logLik over tau", paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
}
cat("\n== 1. weights\n")
prof("w 0.5/1.2, o = log(w)/2:", d$y, d$w, d$o)
prof("w 2, o = 0:              ", d$y, d$w2, 0)
prof("w 1, o = 0 (flat check): ", d$y, 1, 0)
for (ck in c("warning", "ignore")) {
  ctl <- frmtmb_control(check_olre = ck)
  show(paste("w_off, check_olre", ck),
       run(frm(bf(y | weights(w) ~ x + (1 | obs), sigma ~ 1 + offset(o)),
               data = d, control = ctl)))
  r2 <- run(frm(bf(y | weights(w2) ~ x + (1 | obs), sigma ~ 1),
                data = d, control = ctl))
  show(paste("weights 2, check_olre", ck), r2)
}
# the exact marginal against frmtmb's own logLik at its estimate (weights 2)
if (!inherits(r2$fit, "error")) {
  fe <- ns$par_est_se(r2$fit)$est
  cat("frmtmb logLik", format(as.numeric(logLik(r2$fit)), digits = 10),
      "| exact marginal at its estimate",
      format(ll_exact(c(unlist(fe$beta), unlist(fe$betad)),
                      exp(unlist(fe$theta)[1]), d$y, cbind(1, d$x), d$w2, 0),
             digits = 10), "| theta", format(unlist(fe$theta), digits = 6), "\n")
}

## 2. mo() with a sigma offset that differs between cells (constant inside
## each): the trade changes the cells' order, so the monotone constraint
## can identify tau
cat("\n== 2. mo() with cell offsets\n")
set.seed(7)
n2 <- 3000
e <- data.frame(x = rnorm(n2), z = sample(1:4, n2, TRUE), obs = factor(seq_len(n2)))
e$o <- c(0, 0.7, 0, 0.7)[e$z]
e$y <- 1 + e$x + rnorm(n2, 0, 0.5) + rnorm(n2, 0, 0.5 * exp(e$o))
ll_mo <- function(p, tau, o) {
  X <- cbind(1, e$x)
  r <- e$y - drop(X %*% p[1:2])
  zeta <- exp(c(0, p[5:7])); zeta <- zeta / sum(zeta)
  m <- c(0, cumsum(zeta))[e$z]            # codes 0..3, scaled 0..1
  s <- exp(p[3] + p[4] * m + o)
  sum(stats::dnorm(r, 0, sqrt(tau^2 + s^2), log = TRUE))
}
prof_mo <- function(label, o) {
  taus <- c(0.1, 0.25, 0.4, 0.5, 0.6, 0.75)
  pl <- vapply(taus, function(t) {
    best <- -Inf
    for (st in list(c(1, 1, log(0.5), 0, 0, 0, 0), c(1, 1, log(0.3), 1, 0, 0, 0),
                    c(1, 1, log(0.8), -1, 0, 0, 0), c(1, 1, log(0.5), 0.5, 1, -1, 1))) {
      v <- -stats::optim(st, function(p) -ll_mo(p, t, o), method = "BFGS",
                         control = list(reltol = 1e-14, maxit = 5000))$value
      best <- max(best, v)
    }
    best
  }, 0)
  cat(label, "profile logLik over tau", paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
}
prof_mo("offset 0/.7/0/.7:", e$o)
e$y0 <- 1 + e$x + rnorm(n2, 0, 0.5) + rnorm(n2, 0, c(0.3, 0.5, 0.6, 1.0)[e$z])
ytmp <- e$y; e$y <- e$y0
prof_mo("no offset (flat check):", 0)
e$y <- ytmp
for (ck in c("warning", "ignore")) {
  show(paste("mo + cell offsets, check_olre", ck),
       run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z) + offset(o)), data = e,
               control = frmtmb_control(check_olre = ck))))
}

## 3. NCOL(NULL) is 1 before R 4.4.0: emulate it on the sigma ~ x2 fixture
cat("\n== 3. NCOL(NULL)\n")
d$x2 <- rep(c(0, 1), length.out = n)
r <- run(frm(bf(y ~ x + (1 | obs), sigma ~ x2), data = d,
             control = frmtmb_control(check_olre = "ignore")))
fr <- r$fit$frame
bk <- fr$re_blocks[[1]]
lp <- fr$linpreds[[bk$components[[1]]$lp_key]]
sig <- fr$linpreds[[ns$linpred_key(lp$resp, "sigma")]]
cat("sigma Z is NULL:", is.null(sig$Z), "| NCOL(NULL) here:", NCOL(NULL), "\n")
oc <- ns$olre_confounded
cat("olre_confounded, this R:", oc(fr, lp), "\n")
en <- new.env(parent = ns)
en$NCOL <- function(x) if (is.null(x)) 1L else base::NCOL(x)
environment(oc) <- en
cat("olre_confounded, NCOL(NULL) = 1 as before R 4.4.0:", oc(fr, lp), "\n")
cat("PROBE DONE\n")
