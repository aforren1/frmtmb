# Review of lane drawlaw: (a) 5514's route check against the base build
# on designs beyond the tests (re_formula = NA, a term left out by
# re_formula, a two-response model, a level seen, a level NA, a fired fit
# with a seen level); (b) unfired fits: draws and the stream after the
# call, saved for a bitwise comparison between builds; (c) the time and
# memory of predict() with its summary on a large unfired fit.
# Usage: Rscript drawlaw-rv-route.R <lib|base> <tag>
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel086")
tag <- args[2]
cat("lib:", dirname(find.package("frmtmb")), "tag", tag, "\n")
source("dev/rel086-kt/drawlaw-drawlaw-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
said <- function(expr) {
  s <- character(0)
  r <- tryCatch(withCallingHandlers(expr,
    warning = function(w) {
      s <<- c(s, paste0("W:", class(w)[1])); invokeRestart("muffleWarning")
    }, message = function(m) {
      s <<- c(s, paste0("M:", class(m)[1])); invokeRestart("muffleMessage")
    }), error = function(e) {
      s <<- c(s, paste0("E:", class(e)[1], ":",
                        substr(conditionMessage(e), 1, 60)))
      NULL
    })
  paste(s, collapse = " > ")
}
# (a) routes
set.seed(3)
d <- data.frame(g = factor(rep(1:8, each = 10)), h = factor(rep(1:4, 20)),
                x = stats::rnorm(80))
d$y <- 1 + d$x + stats::rnorm(8)[d$g] + stats::rnorm(4, 0, 0.5)[d$h] +
  stats::rnorm(80)
d$z <- d$y + stats::rnorm(80)
f1 <- q(frm(bf(y ~ x + (1 | g) + (1 | h)), data = d))
nd_new <- data.frame(x = 0, g = factor("new"), h = factor("1"))
cases <- list(
  new_default = function() predict(f1, newdata = nd_new, ndraws = 50),
  new_reNA = function() predict(f1, newdata = nd_new, re_formula = NA,
                                ndraws = 50),
  new_re_h = function() predict(f1, newdata = nd_new, re_formula = ~ (1 | h),
                                ndraws = 50),
  new_noprop = function() predict(f1, newdata = nd_new, ndraws = 50,
                                  propagate_error = FALSE),
  seen = function() predict(f1, newdata = data.frame(x = 0, g = factor("2"),
                                                     h = factor("1")),
                            ndraws = 50),
  na_level = function() predict(f1, newdata = data.frame(
    x = 0, g = factor(NA, levels = "1"), h = factor("1")), ndraws = 50),
  fitted_new = function() fitted(f1, newdata = nd_new),
  mv_new = function() {
    f2 <- q(frm(bf(y ~ x + (1 | g)) + bf(z ~ x + (1 | g)), data = d))
    predict(f2, newdata = nd_new, ndraws = 50)
  },
  mv_resp_z = function() {
    f2 <- q(frm(bf(y ~ x + (1 | g)) + bf(z ~ x), data = d))
    predict(f2, newdata = nd_new, resp = "z", ndraws = 50)
  },
  sigma_re = function() {
    f3 <- q(frm(bf(y ~ x, sigma ~ (1 | g)), data = d))
    predict(f3, newdata = nd_new, ndraws = 50)
  })
for (nm in names(cases)) {
  set.seed(1)
  cat(sprintf("route %-12s %s\n", nm, said(cases[[nm]]())))
}
# a fired warn-only fit: a seen level and a new level allowed; the
# direction law's message must still come, on a fresh fit each time
for (arm in c("seen", "allowed")) {
  fit <- q(dl_case("S0.1:14"))$fit
  nd <- if (arm == "seen") data.frame(x = 2, g = factor("3")) else
    data.frame(x = 2, g = factor("new"))
  set.seed(1)
  cat(sprintf("fired %-8s %s\n", arm,
              said(predict(fit, newdata = nd, ndraws = 50,
                           allow_new_levels = arm == "allowed"))))
}
# (b) unfired fits: draws and the stream after, saved
mk <- list(
  gauss_glmm = function() q(frm(bf(y ~ x + (1 | g)), data = d)),
  pois = function() {
    set.seed(4); dd <- data.frame(x = stats::rnorm(100))
    dd$y <- stats::rpois(100, exp(0.5 + 0.4 * dd$x))
    q(frm(bf(y ~ x), family = poisson(), data = dd))
  },
  lognormal = function() {
    set.seed(5); dd <- data.frame(x = stats::rnorm(60))
    dd$y <- stats::rlnorm(60, 1 + 0.3 * dd$x, 0.8)
    q(frm(bf(y ~ x), family = lognormal(), data = dd))
  },
  held_S0.1_13 = function() q(dl_case("S0.1:13"))$fit)
res <- list()
for (nm in names(mk)) {
  fit <- mk[[nm]]()
  set.seed(7)
  a <- q(predict(fit, ndraws = 300, summary = FALSE))
  ra <- .Random.seed
  set.seed(7)
  s <- q(predict(fit, ndraws = 300))
  rs <- .Random.seed
  res[[nm]] <- list(a = a, ra = ra, s = s, rs = rs,
                    fire = isTRUE(fit$cache[["draw_check"]]$fire))
  cat(sprintf("unfired %-12s fire %s\n", nm, res[[nm]]$fire))
}
saveRDS(res, sprintf("dev/rel086-log/kt/drawlaw-out/route-%s.rds", tag))
# (c) a large unfired fit: predict() with its summary, 1000 draws
set.seed(8)
n <- 20000
db <- data.frame(x = stats::rnorm(n))
db$y <- stats::rpois(n, exp(1 + 0.3 * db$x))
fb <- q(frm(bf(y ~ x), family = poisson(), data = db))
for (r in 1:2) {
  gc(reset = TRUE)
  set.seed(1)
  t0 <- proc.time()[[3]]
  sb <- q(predict(fb, ndraws = 1000))
  t1 <- proc.time()[[3]] - t0
  mx <- sum(gc()[, 6])
  cat(sprintf("big poisson n %d summary predict %.2f s, gc max used %.0f MB, fire %s\n",
              n, t1, mx, isTRUE(fb$cache[["draw_check"]]$fire)))
}
cat("DONE\n")
