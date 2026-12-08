# Review of lane silent3: NA where the exact mean is infinite. False
# positives (finite means) and every reader of the same mean.
#   Rscript dev/reviews/silent3-rv-mean.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "marginaleffects",
    format(packageVersion("marginaleffects")), "arm", arm, "\n")
run <- function(expr) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")),
  error = function(e) structure(conditionMessage(e), class = "err"))
  list(v = v, w = unique(w))
}
f6 <- function(x) paste(format(as.numeric(x), digits = 6), collapse = " ")
show <- function(tag, r) {
  if (inherits(r$v, "err")) {
    cat(sprintf("%-46s ERROR %s\n", tag, substr(r$v, 1, 120)))
    return(invisible())
  }
  v <- r$v
  if (is.data.frame(v) || is.matrix(v)) {
    cols <- intersect(c("Estimate", "Est.Error", "Q2.5", "Q97.5", "estimate",
                        "estimate__", "se__", "lower__", "upper__"),
                      colnames(v))
    s <- paste(vapply(cols, function(cc) paste(cc, f6(v[, cc])), ""),
               collapse = " | ")
  } else if (is.list(v)) {
    s <- paste(names(v), vapply(v, f6, ""), collapse = " | ")
  } else s <- f6(v)
  cat(sprintf("%-46s %s W[%s]\n", tag, s, paste(r$w, collapse = ",")))
}
set.seed(7102)
n <- 800
J <- 30
d <- data.frame(x = stats::rnorm(n), g = factor(sample(J, n, TRUE)))
d$y <- exp(0.5 + 0.4 * d$x + stats::rnorm(n, 0, exp(
  -0.5 + stats::rnorm(J, 0, 0.3)[d$g])))
nd <- data.frame(x = 0, g = c("new", "3"))
# 1. a draw on mu only: finite mean exp(mu + v/2 + sigma^2/2)
f_mu <- run(frm(bf(y ~ x + (1 | g)), family = lognormal(), data = d))$v
show("1 lognormal mu~(1|g) new+old", run(fitted(f_mu, newdata = nd,
                                                 allow_new_levels = TRUE)))
# 2. sigma ~ (1 | g): dpar = "sigma" and "mu", scale = "linear"
f_s <- run(frm(bf(y ~ x, sigma ~ 1 + (1 | g)), family = lognormal(),
               data = d))$v
show("2a sigma~(1|g) fitted()", run(fitted(f_s, newdata = nd,
                                            allow_new_levels = TRUE)))
show("2b dpar = sigma", run(fitted(f_s, newdata = nd, dpar = "sigma",
                                   allow_new_levels = TRUE)))
show("2c dpar = mu", run(fitted(f_s, newdata = nd, dpar = "mu",
                                allow_new_levels = TRUE)))
show("2d scale = linear", run(fitted(f_s, newdata = nd, scale = "linear",
                                     allow_new_levels = TRUE)))
show("2e sample_new_levels = old_levels",
     run(fitted(f_s, newdata = nd, allow_new_levels = TRUE,
                sample_new_levels = "old_levels")))
show("2f probs = c(.1, .9)", run(fitted(f_s, newdata = nd, probs = c(.1, .9),
                                        allow_new_levels = TRUE)))
show("2g re_formula = NA", run(fitted(f_s, newdata = nd, re_formula = NA)))
show("2h in-sample rows 1:3", run(fitted(f_s)[1:3, ]))
show("2i frm_linpred response", run(frm_linpred(f_s, newdata = nd,
                                                type = "response",
                                                allow_new_levels = TRUE)))
show("2j predict Estimate", run({
  set.seed(1)
  predict(f_s, newdata = nd, allow_new_levels = TRUE)
}))
show("2k residuals newdata", run(residuals(f_s, newdata = transform(nd, y = 2),
                                           allow_new_levels = TRUE)))
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  show("2l marginaleffects::predictions",
       run(as.data.frame(marginaleffects::predictions(
         f_s, newdata = nd, allow_new_levels = TRUE))))
  show("2m marginaleffects::avg_predictions",
       run(as.data.frame(marginaleffects::avg_predictions(
         f_s, newdata = nd, allow_new_levels = TRUE))))
}
# 3. a draw on sigma whose sd is at its boundary: estimated ~ 0
set.seed(7103)
d3 <- data.frame(x = stats::rnorm(n), g = factor(sample(J, n, TRUE)))
d3$y <- exp(0.5 + 0.4 * d3$x + stats::rnorm(n, 0, exp(-0.5)))
f_b <- run(frm(bf(y ~ x, sigma ~ 1 + (1 | g)), family = lognormal(),
               data = d3))
cat("3 fit warnings [", paste(f_b$w, collapse = ","), "] sd_g",
    f6(VarCorr(f_b$v)$g$sd[1, 1]), "\n")
show("3 sigma sd at boundary, new level", run(fitted(f_b$v, newdata = nd,
                                                      allow_new_levels = TRUE)))
show("3 plug-in exp(mu + s^2/2)", run({
  mu <- frm_linpred(f_b$v, newdata = nd[1, ], re_formula = NA)
  s <- frm_linpred(f_b$v, newdata = nd[1, ], re_formula = NA, dpar = "sigma",
                   type = "response")
  exp(mu + s^2 / 2)
}))
# 4. mixtures: a gaussian component's sigma reads the draw (finite), and
# mixture(gaussian, lognormal) with sigma1 the gaussian's
set.seed(7201)
dm <- data.frame(l = stats::rnorm(n), sz = 0.3, g = factor(sample(J, n, TRUE)))
dm$zo <- dm$l + stats::rnorm(n, 0, 0.3)
k <- stats::rbinom(n, 1, 0.5)
dm$y <- ifelse(k == 1, exp(0.8 + stats::rnorm(n, 0, exp(-0.6 + 0.2 * dm$l))),
               exp(stats::rnorm(n, 2, 0.3)))
dm$y2 <- ifelse(k == 1, stats::rnorm(n, 3, exp(-0.3 + 0.2 * dm$l)),
                exp(stats::rnorm(n, 0.5, 0.3)))
f_gl <- run(frm(bf(y2 ~ 1, sigma1 ~ me(zo, sz)),
                family = mixture(gaussian(), lognormal()), data = dm))
cat("4a fit W[", paste(f_gl$w, collapse = ","), "]\n")
show("4a mix(gaussian, lognormal) sigma1~me()",
     run(fitted(f_gl$v, newdata = data.frame(zo = c(0, 1), sz = 3))))
f_gl2 <- run(frm(bf(y2 ~ 1, sigma2 ~ 1 + (1 | g)),
                 family = mixture(gaussian(), lognormal()), data = dm))
show("4b mix(gaussian, lognormal) sigma2~(1|g)",
     run(fitted(f_gl2$v, newdata = data.frame(g = c("new", "3")),
                allow_new_levels = TRUE)))
# 5. shifted_lognormal, hurdle_lognormal: infinite, NA expected
dh <- d
dh$y[sample(n, 100)] <- 0
f_hl <- run(frm(bf(y ~ x, sigma ~ 1 + (1 | g)), family = hurdle_lognormal(),
                data = dh))$v
show("5a hurdle_lognormal sigma~(1|g)", run(fitted(f_hl, newdata = nd,
                                                    allow_new_levels = TRUE)))
# 6. multivariate: lognormal with sigma ~ (1 | g) beside a gaussian
d$y2 <- stats::rnorm(n, d$x)
f_mv <- run(frm(bf(y ~ x, sigma ~ 1 + (1 | g)) + lognormal() +
                  bf(y2 ~ x) + gaussian(), data = d))$v
r6 <- run(fitted(f_mv, newdata = nd, allow_new_levels = TRUE))
if (!inherits(r6$v, "err")) {
  for (k in dimnames(r6$v)[[3]]) {
    show(paste("6 mv layer", k), list(v = r6$v[, , k], w = r6$w))
  }
} else show("6 mv", r6)
# 7. conditional_effects on 2's fit with a new level conditioned
show("7 conditional_effects re_formula NULL", run({
  ce <- conditional_effects(f_s, effects = "x", re_formula = NULL,
                            conditions = data.frame(g = "new"),
                            allow_new_levels = TRUE)
  ce[[1]][c(1, 50, 100), ]
}))
cat("DONE\n")
