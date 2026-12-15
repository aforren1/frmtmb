# Reviewer, re-review: the fixed olre rule on present and absent cases,
# and exact profiles for the two conditions. Usage: Rscript <this> <lib|none>
a <- commandArgs(trailingOnly = TRUE)
front <- if (identical(a[1], "none")) NULL else a[1]
.libPaths(c(front, "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("HDR frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| RTMB", as.character(packageVersion("RTMB")),
    "| BLAS", La_library(), "\n")
run <- function(expr) {
  w <- character(0)
  f <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(fit = f, w = w)
}
show <- function(label, r) {
  if (inherits(r$fit, "error")) { cat(label, "| ERROR", conditionMessage(r$fit), "\n"); return() }
  f <- r$fit
  cat(sprintf("%-40s | level %-9s | reasons %-28s | olre warned %s | logLik %.4f\n", label,
              f$cert$level, paste(names(f$cert$reasons), collapse = ","),
              any(grepl("own random effect", r$w, fixed = TRUE)), as.numeric(logLik(f))))
}
set.seed(1)
n <- 400
d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
d$yc <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6)
mk <- function(wv) { w <- rep(wv, length.out = n); list(w = w, o = 0.5 * log(w)) }
cat("\n== fits\n")
for (wv in list(c(0.5, 1.2), 0.8, c(0.5, 1.5))) {
  ww <- mk(wv); d$w <- ww$w; d$o <- ww$o
  show(sprintf("w %s, o = log(w)/2", paste(wv, collapse = "/")),
       run(frm(bf(yc | weights(w) ~ x + (1 | obs), sigma ~ 1 + offset(o)), data = d)))
}
d$w <- rep(c(0.5, 1.5), length.out = n)
show("w 0.5/1.5, no offset", run(frm(bf(yc | weights(w) ~ x + (1 | obs)), data = d)))
d$w <- 0.8
show("w 0.8, no offset", run(frm(bf(yc | weights(w) ~ x + (1 | obs)), data = d)))
show("mo present, no weights", run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z)), data = d)))
# mo with weights summing to rows in each code and s = 1 on every row
d$wm <- ave(seq_len(n), d$z, FUN = function(i) {
  v <- rep(c(0.5, 1.5), length.out = length(i))
  if (length(i) %% 2L) v[length(i)] <- 1
  v
})
cat("rows with weight 1:", sum(d$wm == 1), "of", n, "\n")
d$om <- 0.5 * log(d$wm)
cat("per-code sum(w) - rows:", paste(round(tapply(d$wm, d$z, sum) - table(d$z), 12), collapse = " "), "\n")
show("mo, w 0.5/1.5 per code, o = log(w)/2",
     run(frm(bf(y | weights(wm) ~ x + (1 | obs), sigma ~ mo(z) + offset(om)), data = d)))
d$w8 <- 0.8
d$o8 <- 0.5 * log(d$w8)
show("mo, w 0.8, o = log(w)/2 (sum fails)",
     run(frm(bf(y | weights(w8) ~ x + (1 | obs), sigma ~ mo(z) + offset(o8)), data = d)))
set.seed(7)
m <- 3000
e <- data.frame(x = rnorm(m), z = sample(1:4, m, TRUE), obs = factor(seq_len(m)))
e$o <- c(0, 0.7, 0, 0.7)[e$z]
e$y <- 1 + e$x + rnorm(m, 0, 0.5) + rnorm(m, 0, 0.5 * exp(e$o))
show("mo + offset 0/.7/0/.7, n 3000",
     run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z) + offset(o)), data = e)))

cat("\n== exact profiles, sigma ~ 1, one cell (n 400)\n")
ll_exact <- function(p, tau, y, w, o) {
  s <- exp(p[3] + o); r <- y - p[1] - p[2] * d$x
  sum(-w * log(s) - w / 2 * log(2 * pi) + 0.5 * log(2 * pi * s^2 / w) +
        stats::dnorm(r, 0, sqrt(tau^2 + s^2 / w), log = TRUE))
}
prof <- function(label, w, o) {
  taus <- c(0.01, 0.2, 0.35, 0.5, 0.6)
  pl <- vapply(taus, function(t) {
    fn <- function(p) { v <- -ll_exact(p, t, d$yc, w, o); if (is.finite(v)) v else 1e10 }
    o1 <- stats::optim(c(1, 1, log(0.6)), fn, control = list(reltol = 1e-12, maxit = 5000))
    -stats::optim(o1$par, fn, method = "BFGS", control = list(reltol = 1e-14))$value
  }, 0)
  cat(sprintf("%-38s", label), paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
}
w <- rep(c(0.5, 1.5), length.out = n)
prof("w 0.5/1.5, o = log(w)/2 (both hold)", w, 0.5 * log(w))
prof("w 0.5/1.5, o = 0 (sum holds, s not)", w, 0)
prof("w 0.8, o = 0 (s holds, sum not)", rep(0.8, n), 0)
w <- rep(c(0.5, 1.2), length.out = n)
prof("w 0.5/1.2, o = log(w)/2 (s holds)", w, 0.5 * log(w))
cat("PROBE3 DONE\n")
