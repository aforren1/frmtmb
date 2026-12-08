# The readers of a new row's expected response where a lognormal's sigma
# reads the row's draw, whose exact mean is infinite: fitted(), predict(),
# conditional_effects(), marginaleffects' predictions(), and means of
# draws as a sampler gives them.
#   Rscript dev/silent3-mean.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "brms", format(packageVersion("brms")),
    "arm", arm, "\n")
wcls <- function(expr) {
  ws <- character()
  v <- withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, class(w)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = paste(unique(ws), collapse = ","))
}
fmt <- function(x) paste(format(x, digits = 6), collapse = " ")
dm <- function(f, nd, dp) as.numeric(frm_linpred(f, newdata = nd, dpar = dp))

cat("== A. mixture(lognormal, lognormal), sigma1 ~ me(zo, sz), seed 7201\n")
n <- 800
set.seed(7201)
d <- data.frame(x = rnorm(n), l = rnorm(n), sz = 0.3)
d$zo <- d$l + rnorm(n, 0, 0.3)
comp <- runif(n) < 0.4
d$y <- ifelse(comp, exp(1.5 + rnorm(n, 0, exp(-0.7 + 0.5 * d$l))),
              exp(-0.5 + rnorm(n, 0, 0.4)))
fm <- suppressWarnings(frm(bf(y ~ 1, sigma1 ~ me(zo, sz)),
                           family = mixture(lognormal(), lognormal()),
                           data = d))
for (sz in c(3, 6, 10)) {
  nd <- data.frame(zo = 1, sz = sz)
  r <- wcls(fitted(fm, newdata = nd))
  es <- dm(fm, nd, "sigma1")
  nd1 <- nd
  nd1$zo <- nd1$zo + 1
  bs <- dm(fm, nd1, "sigma1") - es
  em <- dm(fm, nd, "mu1")
  th1 <- as.numeric(frm_linpred(fm, newdata = nd, dpar = "theta1",
                                type = "response"))
  m2 <- dm(fm, nd, "mu2")
  s2 <- as.numeric(frm_linpred(fm, newdata = nd, dpar = "sigma2",
                               type = "response"))
  rest <- (1 - th1) * exp(m2 + s2^2 / 2)
  bm <- range(vapply(1:20, function(s) {
    set.seed(s)
    th1 * mean(exp(em + exp(2 * (es + bs * sz * rnorm(4000))) / 2)) + rest
  }, 0))
  # a one-row newdata stops in the mixture's simulator ("incorrect number
  # of dimensions"), so the row is given twice
  if (sz == 3) {
    e1 <- tryCatch(predict(fm, newdata = nd, ndraws = 10),
                   error = function(e) conditionMessage(e))
    cat("one-row predict():", if (is.character(e1)) e1 else "ran", "\n")
  }
  p <- wcls(predict(fm, newdata = rbind(nd, nd), ndraws = 4000))
  cat(sprintf(paste("RESULT %s A sz %4.1f (link sd %.3f): fitted %s",
                    "[%s] | predict Estimate %s [%s] | means of 4000",
                    "draws, 20 seeds: %.4g to %.4g\n"),
              arm, sz, bs * sz, fmt(r$v[1, ]), r$w,
              fmt(p$v[1, "Estimate"]), p$w, bm[1], bm[2]))
}

cat("== B. lognormal, sigma ~ 1 + (1 | g), a new level beside an old one\n")
set.seed(7102)
J <- 30
d <- data.frame(x = stats::rnorm(n), g = factor(sample(J, n, TRUE)))
d$y <- exp(0.5 + 0.4 * d$x + stats::rnorm(n, 0, exp(
  -0.5 + stats::rnorm(J, 0, 0.3)[d$g])))
fit <- frm(bf(y ~ x, sigma ~ 1 + (1 | g)), family = lognormal(), data = d)
nd <- data.frame(x = c(0, 0), g = c("new", "3"))
r <- wcls(fitted(fit, newdata = nd, allow_new_levels = TRUE))
s <- VarCorr(fit)$g$sd[1, 1]
em <- as.numeric(frm_linpred(fit, newdata = nd[1, ], re_formula = NA))
es <- as.numeric(frm_linpred(fit, newdata = nd[1, ], re_formula = NA,
                             dpar = "sigma"))
bm <- range(vapply(1:20, function(k) {
  set.seed(k)
  mean(exp(em + exp(2 * (es + s * rnorm(4000))) / 2))
}, 0))
cat(sprintf("RESULT %s B sd %.4f new row: fitted %s [%s]\n", arm, s,
            fmt(r$v[1, ]), r$w))
cat(sprintf("RESULT %s B old level 3: fitted %s; plug-in exp(mu + sigma^2/2) %s\n",
            arm, fmt(r$v[2, ]),
            fmt(exp(dm(fit, nd[2, ], "mu") +
                      as.numeric(frm_linpred(fit, newdata = nd[2, ],
                                             dpar = "sigma",
                                             type = "response"))^2 / 2))))
cat(sprintf("RESULT %s B means of 4000 draws, 20 seeds: %.6g to %.6g\n",
            arm, bm[1], bm[2]))
p <- wcls(predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 4000))
cat(sprintf("RESULT %s B predict Estimate %s [%s]\n", arm,
            fmt(p$v[, "Estimate"]), p$w))
lp <- wcls(frm_linpred(fit, newdata = nd, allow_new_levels = TRUE,
                       type = "response"))
cat(sprintf("RESULT %s B frm_linpred(response) %s [%s]\n", arm, fmt(lp$v),
            lp$w))

cat("== C. lognormal, sigma ~ me(zo, sz): conditional_effects()\n")
set.seed(7101)
d <- data.frame(x = stats::rnorm(n), l = stats::rnorm(n), sz = 0.3)
d$zo <- d$l + stats::rnorm(n, 0, 0.3)
d$y <- exp(0.5 + 0.4 * d$x + stats::rnorm(n, 0, exp(-0.5 + 0.5 * d$l)))
f1 <- frm(bf(y ~ x, sigma ~ me(zo, sz)), family = lognormal(), data = d)
ce <- wcls(conditional_effects(f1, effects = "x",
                               int_conditions = list(x = c(-1, 0, 1)),
                               conditions = data.frame(zo = 1, sz = 0.3)))
cd <- ce$v[[1]]
cat(sprintf("RESULT %s C conditional_effects estimate__ %s se__ %s lower__ %s upper__ %s [%s]\n",
            arm, fmt(cd$estimate__), fmt(cd$se__), fmt(cd$lower__),
            fmt(cd$upper__), ce$w))
nd <- data.frame(x = c(-1, 0, 1), zo = 1, sz = 0.3)
fc <- wcls(fitted(f1, newdata = nd))
cat(sprintf("RESULT %s C fitted Estimate %s Est.Error %s Q2.5 %s Q97.5 %s [%s]\n",
            arm, fmt(fc$v[, 1]), fmt(fc$v[, 2]), fmt(fc$v[, 3]),
            fmt(fc$v[, 4]), fc$w))
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  me <- wcls(marginaleffects::predictions(f1, newdata = nd))
  cat(sprintf("RESULT %s C marginaleffects::predictions estimate %s [%s]\n",
              arm, fmt(me$v$estimate), me$w))
} else {
  cat("marginaleffects not installed\n")
}
