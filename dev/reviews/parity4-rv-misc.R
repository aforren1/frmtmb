# Reviewer of lane parity4: gp(by =, scale = FALSE) one-position level on
# both arms, summary()'s simplex SE, character newdata, bf() nl repeats.
#   Rscript dev/reviews/parity4-rv-misc.R <lane|base>
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "lane"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("arm:", arm, "lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
show_err <- function(expr) tryCatch(expr, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n"); NULL
})
fit_w <- function(expr) {
  ws <- character(0)
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) {cat("ERROR:", conditionMessage(e), "\n"); NULL})
  if (length(ws)) cat("WARNINGS:", paste(substr(ws, 1, 160), collapse = " || "), "\n")
  r
}

cat("\n== gp(by = g, scale = FALSE), level c at one x\n")
mk <- function(xc) {
  set.seed(1)
  d <- data.frame(x = c(runif(30, 0, 10), xc),
                  g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
  d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
  d
}
for (sc in c(FALSE, TRUE)) for (xc in list(c(5, 5, 5), c(4, 5, 6))) {
  d <- mk(xc)
  cat(sprintf("-- scale = %s, level c x = %s\n", sc, paste(xc, collapse = ",")))
  f <- fit_w(frm(bf(y ~ g + gp(x, by = g, scale = sc)), data = d))
  if (!is.null(f)) {
    cat("  logLik", format(as.numeric(logLik(f)), digits = 12),
        " convergence", f$opt$convergence %||% NA, f$opt$message %||% "", "\n")
    th <- f$opt$par
    cat("  par:", paste(names(th), signif(th, 5), collapse = "; "), "\n")
    g <- tryCatch(f$obj$gr(f$opt$par), error = function(e) NA)
    cat("  max |grad|", signif(max(abs(g)), 4), "at", which.max(abs(g)), "\n")
  }
}
cat("-- level c dropped, scale = FALSE\n")
d <- mk(c(5, 5, 5)); d2 <- droplevels(d[d$g != "c", ])
f <- fit_w(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d2))
if (!is.null(f)) cat("  logLik", format(as.numeric(logLik(f)), digits = 12),
                     " convergence", f$opt$convergence, "\n")

cat("\n== summary() mixture weights against fitted(dpar =)\n")
set.seed(3)
n <- 160
k <- runif(n) < 0.4
dm <- data.frame(y = ifelse(k, rnorm(n, -1, 0.6), rnorm(n, 1.5, 0.8)), x = rnorm(n))
fm <- fit_w(frm(bf(y ~ 1), family = mixture(gaussian(), gaussian()), data = dm))
if (!is.null(fm)) {
  print(summary(fm)$spec_pars)
  print(fitted(fm, dpar = "theta1")[1, ])
}
cat("-- theta given as a constant: theta1 = 0.3\n")
fc <- fit_w(frm(bf(y ~ 1, theta1 = 0.3), family = mixture(gaussian(), gaussian()),
                data = dm))
if (!is.null(fc)) print(summary(fc)$spec_pars)
cat("-- theta1 ~ x (predicted weights)\n")
fp <- fit_w(frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()),
                data = dm))
if (!is.null(fp)) {
  sp <- summary(fp)$spec_pars
  print(sp[grepl("theta", rownames(sp)), , drop = FALSE])
}
cat("-- prob = 0.5\n")
if (!is.null(fm)) print(summary(fm, prob = 0.5)$spec_pars[c("theta1", "theta2"), ])
cat("-- weight at a boundary: one component nearly empty\n")
set.seed(5)
de <- data.frame(y = c(rnorm(200, 0, 1), 8))
fe <- fit_w(frm(bf(y ~ 1), family = mixture(gaussian(), gaussian()), data = de))
if (!is.null(fe)) {
  print(summary(fe)$spec_pars)
  print(show_err(fitted(fe, dpar = "theta1")[1, ]))
}
cat("-- summary print of the mixture\n")
if (!is.null(fm)) print(summary(fm))

cat("\n== bf(): a repeat of a parameter a nonlinear body defines\n")
r1 <- show_err(bf(bf(y ~ a, a ~ 1, nl = TRUE) + nlf(b ~ exp(a)), b ~ 1))
r2 <- show_err(suppressMessages(bf(y ~ a, a ~ 1, nl = TRUE) + nlf(b ~ exp(a)) + lf(b ~ 1)))
if (!is.null(r2)) cat("+ lf(b ~ 1): nlforms", names(r2$nlforms), "pforms", names(r2$pforms), "\n")
r3 <- show_err(bf(bf(y ~ x, sigma ~ z) + nlf(sigma ~ exp(c0)), sigma ~ w))

cat("\n== character newdata for fs / re grouping\n")
set.seed(9)
nn <- 180
dd <- data.frame(t = runif(nn), s = factor(sample(c("p", "q", "r"), nn, TRUE),
                                         levels = c("r", "p", "q")))
dd$y <- sin(3 * dd$t) + c(r = 0.5, p = -0.4, q = 0.1)[as.character(dd$s)] + rnorm(nn, 0, 0.2)
ff <- fit_w(frm(bf(y ~ s(t, s, bs = "fs", k = 4)), family = gaussian(), data = dd))
if (!is.null(ff)) {
  nd_c <- data.frame(t = c(0.2, 0.2, 0.2), s = c("r", "p", "q"))
  nd_f <- data.frame(t = c(0.2, 0.2, 0.2), s = factor(c("r", "p", "q"), levels(dd$s)))
  a <- show_err(frm_linpred(ff, newdata = nd_c))
  b <- show_err(frm_linpred(ff, newdata = nd_f))
  cat("char:", a, "\nfactor:", b, "\nidentical:", identical(a, b), "\n")
  nd_a <- data.frame(t = c(0.2, 0.2), s = c("q", NA))
  cat("with NA:\n"); print(show_err(frm_linpred(ff, newdata = nd_a)))
  cat("predict() se:\n"); print(show_err(predict(ff, newdata = nd_c)))
  nd_ff <- data.frame(t = c(0.2, 0.2, 0.2), s = factor(c("r", "p", "q")))
  cat("factor with other level order (alphabetical):\n")
  print(show_err(frm_linpred(ff, newdata = nd_ff)))
}
cat("DONE\n")
