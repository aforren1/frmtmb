# Reviewer of lane cert, punch verification: can D2 (a non-zero code at a
# measured maximum is certified) certify a stop that is short, or whose
# standard errors are wrong? Caps the optimizer on several models and
# compares every certified non-zero-code stop with the uncapped fit.
# Also: cert_prior_concave() and the mo() tier on real fits.
#   Rscript dev/cert-rev-d2.R
.libPaths(c("C:/Users/adf44/source/r/wt-cert-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
se_of <- function(f) {
  s <- tryCatch(q(sqrt(diag(vcov(f, full = TRUE)))), error = function(e) NULL)
  if (is.null(s)) NA else s
}
set.seed(7)
n <- 300
g <- factor(rep(1:30, each = 10))
x <- rnorm(n); x2 <- x + rnorm(n, 0, 1e-3)
u0 <- rnorm(30, 0, 0.8)[g]; u1 <- rnorm(30, 0, 0.4)[g]
d <- data.frame(x = x, x2 = x2, g = g, t = rep(0:9, 30))
d$yg <- 1 + 0.5 * x + u0 + u1 * x + rnorm(n)
d$yp <- rpois(n, exp(0.3 + 0.4 * x + 0.5 * u0))
d$yn <- MASS::rnegbin(n, exp(1 + 0.3 * x), theta = 2)
d$ys <- 1 + 0.5 * x + 0.8 * rt(n, df = 4)
d$yc <- 1 + 0.5 * x + 0.5 * x2 + rnorm(n)
d$ye <- 3 * exp(-0.4 * d$t) + rnorm(n, 0, 0.2)
d$yb <- rbinom(n, 1, plogis(-0.5 + 1.2 * x + u0))
models <- list(
  gauss_slope = function(ctl) frm(yg ~ x + (1 + x | g), data = d, control = ctl),
  pois_ri = function(ctl) frm(yp ~ x + (1 | g), family = poisson(), data = d, control = ctl),
  negbin = function(ctl) frm(yn ~ x, family = negbinomial(), data = d, control = ctl),
  student = function(ctl) frm(ys ~ x, family = student(), data = d, control = ctl),
  collinear = function(ctl) frm(yc ~ x + x2, data = d, control = ctl),
  nl_exp = function(ctl) frm(bf(ye ~ a * exp(-k * t), a + k ~ 1, nl = TRUE),
                             data = d, start = list(beta = c(2, 0.2)), control = ctl),
  bern_ri = function(ctl) frm(yb ~ x + (1 | g), family = bernoulli(), data = d, control = ctl))
tot <- 0; bad <- 0
for (m in names(models)) {
  ref <- q(models[[m]](frmtmb_control(optCtrl = list(iter.max = 1000, eval.max = 2000,
                                                     rel.tol = 1e-14))))
  ll0 <- as.numeric(logLik(ref)); s0 <- se_of(ref)
  for (it in 1:40) for (ev in c(it + 1L, 2L * it, 3L * it)) {
    f <- tryCatch(q(models[[m]](frmtmb_control(optCtrl = list(iter.max = it,
                                                              eval.max = ev)))),
                  error = function(e) NULL)
    if (is.null(f) || is.null(f$cert)) next
    if (f$opt$convergence == 0L || f$cert$level != "certified") next
    tot <- tot + 1L
    gap <- ll0 - as.numeric(logLik(f))
    s1 <- se_of(f)
    serr <- if (length(s1) == length(s0)) max(abs(s1 / s0 - 1)) else NA
    db <- max(abs(f$opt$par - ref$opt$par) / s0[seq_along(f$opt$par)])
    flag <- gap > 1e-3 || !isTRUE(serr < 1e-2) || db > 0.1
    if (flag) bad <- bad + 1L
    cat(sprintf("%-12s it %2d ev %3d code %d gain %.2e gap %.2e seRel %.2e dpar/se %.2e %s\n",
                m, it, ev, f$opt$convergence, f$cert$evidence$newton_gain, gap,
                serr, db, if (flag) "FLAG" else ""))
  }
}
cat("certified non-zero-code stops:", tot, " flagged:", bad, "\n")
# tiers under priors and mo()
dd <- data.frame(x = rnorm(200), m = sample(1:4, 200, TRUE))
dd$y <- 1 + 0.5 * dd$m + rnorm(200)
tt <- function(lbl, expr) {
  f <- tryCatch(q(expr), error = function(e) e)
  cat(sprintf("%-34s %s\n", lbl, if (inherits(f, "error"))
    paste("error:", conditionMessage(f)) else
      paste(f$cert$scope$tier, f$cert$scope$means, f$cert$level)))
}
tt("none", frm(y ~ x, data = dd))
tt("mo(m)", frm(y ~ mo(m), data = dd))
for (p in c("normal(0, 1)", "student_t(3, 0, 2.5)", "cauchy(0, 1)",
            "logistic(0, 1)", "uniform(-5, 5)", "flat")) {
  tt(paste("b ~", p), frm(y ~ x, data = dd, prior = set_prior(p, class = "b")))
}
for (p in c("gamma(2, 1)", "gamma(0.5, 1)", "inv_gamma(2, 1)", "lognormal(0, 1)",
            "exponential(1)", "student_t(3, 0, 2.5)")) {
  tt(paste("sigma ~", p), frm(y ~ x, data = dd,
                              prior = set_prior(p, class = "sigma")))
}
tt("Intercept ~ cauchy", frm(y ~ x, data = dd,
                             prior = set_prior("cauchy(0, 1)", class = "Intercept")))
tt("b ~ normal + lb", frm(y ~ x, data = dd,
                          prior = set_prior("normal(0, 1)", class = "b", lb = 0)))
cat("DONE\n")
