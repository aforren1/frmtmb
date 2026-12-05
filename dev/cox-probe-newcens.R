# Lane cox: does log_lik(draws, newdata =) read cens() from newdata, or
# match rows on the predictors and return the fitted rows' columns?
#   Rscript dev/cox-probe-newcens.R <arm>
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, REL, USR),
                 before = c(UP, REL, USR)))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
  library(frmtmb.sample)
})
cat("lib: arm=", arm, " frmtmb ", dirname(find.package("frmtmb")),
    "; frmtmb.sample ", dirname(find.package("frmtmb.sample")), "\n",
    sep = "")
set.seed(1234)
dd <- data.frame(time = c(stats::rexp(80), rep(1000, 20)),
                 cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
mk <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  est <- unlist(lapply(names(tpl), function(cp) fit$estimates[[cp]]))
  lab <- frmtmb::brms_par_labels(fit)
  set.seed(1)
  M <- matrix(rep(est, each = 6L) + stats::rnorm(6L * length(est), 0, 0.05),
              6L, dimnames = list(NULL, lab))
  M <- cbind(frmtmb.sample:::draws_to_natural(M, fit), lp__ = 0)
  structure(list(stanfit = NULL, draws = M, fit = fit, data = fit$data),
            class = "frmtmb_draws")
}
show <- function(lab, ds, nd, cols) {
  r <- tryCatch(unclass(log_lik(ds, newdata = nd)),
                error = function(e) e)
  if (inherits(r, "error")) {
    cat(lab, ": ERROR ", substr(conditionMessage(r), 1, 120), "\n")
  } else {
    cat(lab, ": returned; max |diff| from fitted columns ",
        max(abs(r - unclass(log_lik(ds))[, cols])), "\n")
  }
}
fit <- frm(bf(time | cens(cens) ~ x), family = cox(), data = dd)
ds <- mk(fit)
nd <- dd[81:90, ]
nd$cens <- 0
show("cox: censored rows given as events", ds, nd, 81:90)
nd <- dd[81:90, ]
nd$time <- 500
show("cox: censored rows given another time", ds, nd, 81:90)
# the same question on a gaussian model with cens()
set.seed(3)
g <- data.frame(x = stats::rnorm(60))
g$y <- 1 + g$x + stats::rnorm(60)
g$c <- as.numeric(g$y > 2)
g$y[g$c == 1] <- 2
gf <- frm(bf(y | cens(c) ~ x), family = gaussian(), data = g)
gs <- mk(gf)
nd <- g[g$c == 1, ][1:5, ]
nd$c <- 0
show("gaussian: censored rows given as exact", gs, nd,
     which(g$c == 1)[1:5])
# and weights()
g$w <- stats::runif(60, 0.5, 2)
wf <- frm(bf(y | weights(w) ~ x), family = gaussian(), data = g)
ws <- mk(wf)
nd <- g[1:5, ]
nd$w <- 1
show("gaussian: weights changed", ws, nd, 1:5)
cat("DONE\n")
})
