# Reviewer of lane sedrop: counter-cases for the prior rule and the
# per-parameter drop, on one library arm.
#   Rscript dev/sedrop-rev-probe.R lane|base
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

grab <- function(expr) {
  w <- character(0); m <- character(0)
  t0 <- proc.time()[[3]]
  v <- tryCatch(withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, paste0(class(x)[1L], ": ", substr(conditionMessage(x), 1, 110)))
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, paste0(class(x)[1L], ": ", substr(conditionMessage(x), 1, 80)))
    invokeRestart("muffleMessage")
  }), error = function(e) structure(list(err = conditionMessage(e)), class = "err"))
  list(value = v, w = w, m = m, sec = proc.time()[[3]] - t0)
}
show <- function(lab, r, ref = NULL) {
  cat("\n##", lab, sprintf("(%.1fs)", r$sec), "\n")
  if (inherits(r$value, "err")) { cat("  ERROR:", r$value$err, "\n"); return(invisible()) }
  f <- r$value
  fe <- tryCatch(fixef(f), error = function(e) NULL)
  cat("  conv", f$opt$convergence, " se_explained=", format(f$cache$se_explained),
      " named=", paste(f$cache$se_explained_named, collapse = ","), "\n")
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  if (length(an$lost)) cat("  lost:", paste(names(an$lost), an$lost, sep = ":", collapse = " "), "\n")
  if (!is.null(fe)) {
    cat("  est:", format(fe[, "Estimate"], digits = 7), "\n")
    cat("  se: ", format(fe[, "Est.Error"], digits = 7), "\n")
  }
  if (!is.null(ref) && !is.null(fe)) {
    cat("  ref est:", format(ref$est, digits = 7), "\n")
    cat("  ref se: ", format(ref$se, digits = 7), "\n")
    cat("  se rel err:", format(fe[, "Est.Error"] / ref$se - 1, digits = 3),
        " est rel err:", format(fe[, "Estimate"] / ref$est - 1, digits = 3), "\n")
  }
  for (x in r$w) cat("  W", x, "\n")
  for (x in r$m) cat("  M", x, "\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- the corpus case's data, draw 0
set.seed(801)
x <- runif(100, 0, 4)
d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
dm <- d; dm$y <- 1L - d$y   # mirrored: the slope runs to -Inf

# reference: maximize loglik + logprior(slope) [+ logprior(centered int)]
# exactly, profile root in the slope (bisection on the profile gradient)
ref_fit <- function(X, y, lpd1, lpd2, xbar = NULL, lpc1 = NULL, lpc2 = NULL,
                    lo = -50, hi = 200) {
  # returns est and se of (b0, b1) in the uncentered parameterization
  inner <- function(b1) {
    g <- function(b0) {
      eta <- b0 + b1 * X
      s <- sum(y - plogis(eta))
      if (!is.null(lpc1)) s <- s + lpc1(b0 + xbar * b1)
      s
    }
    uniroot(g, c(-500, 500), tol = 1e-13)$root
  }
  pg <- function(b1) {
    b0 <- inner(b1)
    eta <- b0 + b1 * X
    s <- sum((y - plogis(eta)) * X) + lpd1(b1)
    if (!is.null(lpc1)) s <- s + xbar * lpc1(b0 + xbar * b1)
    s
  }
  b1 <- uniroot(pg, c(lo, hi), tol = 1e-12)$root
  b0 <- inner(b1)
  eta <- b0 + b1 * X
  w <- plogis(eta) * plogis(-eta)
  Xm <- cbind(1, X)
  H <- crossprod(Xm, Xm * w) + diag(c(0, -lpd2(b1)))
  if (!is.null(lpc1)) H <- H + (-lpc2(b0 + xbar * b1)) * tcrossprod(c(1, xbar))
  list(est = c(b0, b1), se = sqrt(diag(solve(H))))
}
nrm1 <- function(s) function(b) -b / s^2
nrm2 <- function(s) function(b) -1 / s^2
t1 <- function(df, s) function(b) -(df + 1) * b / (df * s^2 + b^2)
t2 <- function(df, s) function(b) -(df + 1) * (df * s^2 - b^2) / (df * s^2 + b^2)^2

cat("\n==== A. priors on the separating slope (y ~ z, y = z > 0, seed 801)\n")
for (sp in list(list("normal(0, 2)", 2), list("normal(0, 1000)", 1000),
                list("normal(0, 1e8)", 1e8))) {
  r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
                prior = set_prior(sp[[1]], class = "b")))
  ref <- tryCatch(ref_fit(d$z, d$y, nrm1(sp[[2]]), nrm2(sp[[2]]), hi = 1e4),
                  error = function(e) NULL)
  show(paste("A", sp[[1]]), r, ref)
}
for (sp in list(list("cauchy(0, 1e6)", 1, 1e6), list("student_t(0.05, 0, 1)", 0.05, 1))) {
  r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
                prior = set_prior(sp[[1]], class = "b")))
  ref <- tryCatch(ref_fit(d$z, d$y, t1(sp[[2]], sp[[3]]), t2(sp[[2]], sp[[3]]), lo = 0.5, hi = 1e4),
                  error = function(e) NULL)
  show(paste("A", sp[[1]]), r, ref)
}
for (pr in c("uniform(-5, 5)", "lognormal(0, 1)", "gamma(0.5, 1)", "beta(2, 2)")) {
  r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
                prior = set_prior(pr, class = "b")))
  show(paste("A", pr), r)
}
r <- grab(frm(bf(y ~ z), data = dm, family = bernoulli(),
              prior = set_prior("exponential(1)", class = "b")))
show("A exponential(1), mirrored y (slope runs to -Inf, support [0, Inf))", r)
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("", class = "b", lb = -5, ub = 5)))
show("A flat with lb = -5, ub = 5 on b (same objective as uniform(-5, 5))", r)

cat("\n==== B. centered Intercept: y ~ x (mean x != 0), priors on b and Intercept\n")
xbar <- mean(d$x)
cat("mean x", xbar, "\n")
r <- grab(frm(bf(y ~ x), data = d, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b") +
                set_prior("normal(0, 2)", class = "Intercept")))
ref <- ref_fit(d$x, d$y, nrm1(2), nrm2(2), xbar = xbar, lpc1 = nrm1(2), lpc2 = nrm2(2))
show("B normal(0,2) on b and on the centered Intercept", r, ref)
# all-ones response: only the intercept direction separates; a prior on
# the centered intercept stops it, and no direction holding it fixed
# moves every row the same way
d1 <- d; d1$y <- 1L
r <- grab(frm(bf(y ~ x), data = d1, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "Intercept")))
show("B all y = 1, normal(0,2) on the centered Intercept only", r)
r <- grab(frm(bf(y ~ x), data = d1, family = bernoulli()))
show("B all y = 1, no prior", r)

cat("\n==== C. a factor under sum contrasts, one level all 1, prior on one coefficient\n")
set.seed(5)
df <- data.frame(f = factor(rep(c("a", "b", "c"), each = 40)))
df$y <- c(rbinom(40, 1, 0.4), rbinom(40, 1, 0.6), rep(1L, 40))
contrasts(df$f) <- contr.sum(3)
r <- grab(frm(bf(y ~ f), data = df, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b", coef = "f1")))
show("C contr.sum, normal(0,2) on f1 only", r)
r <- grab(frm(bf(y ~ f), data = df, family = bernoulli()))
show("C contr.sum, no prior", r)

cat("\n==== D. a family check beside a group sd at 0\n")
rg <- function(n, m, s, k) m + s * (stats::rexp(n)^(-k) - 1) / k
set.seed(621)
dg <- data.frame(y = rg(60, 0, 1, -0.8))
r <- grab(frm(y ~ 1, family = gen_extreme_value(link_xi = "identity"), data = dg))
show("D gev identity xi, seed 621 (the test fixture)", r)
set.seed(621)
dg2 <- data.frame(y = rg(120, 0, 1, -0.8), g = factor(rep(1:12, 10)))
r <- grab(frm(y ~ 1 + (1 | g), family = gen_extreme_value(link_xi = "identity"), data = dg2))
show("D gev identity xi + (1 | g), no group effect, n 120", r)
fe_frechet_data <- function(seed, n = 300, nu0 = 1.1) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(n))
  d$y <- exp(0.5 + 0.3 * d$x) / gamma(1 - 1 / nu0) * stats::rexp(n)^(-1 / nu0)
  d
}
d31 <- fe_frechet_data(9031)
d31$g <- factor(rep(1:15, 20))
r <- grab(frm(y ~ x + (1 | g), family = frechet(), data = d31))
show("D frechet seed 9031 + (1 | g), no group effect", r)
ob_data <- function(seed, n = 600, ngrp = 0, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  g <- factor(if (ngrp > 0) rep(seq_len(ngrp), length.out = n) else 1)
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[g] else 0
  mu <- stats::plogis(0.2 + 0.7 * x + u)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x, g = g)
}
dob <- ob_data(11, n = 400)
dob$y[dob$y == 1] <- 0.999
dob$g <- factor(rep(1:16, 25))
r <- grab(frm(bf(y ~ x + (1 | g)), family = ordbeta(), data = dob))
show("D ordbeta no 1 + (1 | g), no group effect", r)

cat("\n==== E. convergence warning beside a family warning (side effect)\n")
set.seed(1)
n <- 300
dz <- data.frame(x = rnorm(n), g = factor(sample(1:12, n, TRUE)))
yz <- plogis(0.3 + 0.5 * dz$x + rnorm(n, 0, 0.8))
yz <- pmin(pmax(rbeta(n, 4 * plogis(0.3 + 0.5 * dz$x), 4 * (1 - plogis(0.3 + 0.5 * dz$x))), 1e-6), 1 - 1e-6)
yz[sample(n, 30)] <- 0
dz$y <- yz
for (it in c(8, 15, 25)) {
  r <- grab(frm(bf(y ~ x + (1 | g)), data = dz, family = zero_one_inflated_beta(),
                control = frmtmb_control(optCtrl = list(iter.max = it), restarts = 0)))
  show(paste("E zoib no 1, iter.max", it), r)
}
cat("\nPROBE DONE\n")
