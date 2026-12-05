# Lane cox, item 2: does any frmtmb path re-derive the cox() knots on new
# data? brms 2.24.0 stores the basis with the response so that log_lik(),
# loo() and kfold() on newdata reuse the fitted knots, also for nl
# formulas (#1898). Probed here: frmtmb.sample's log_lik()/loo() with
# newdata (draws built by hand around the ML estimates, as
# test-loo-newdata-subset.R builds them), kfold(), predict(newdata),
# and an nl = TRUE cox() model.
#   Rscript dev/cox-probe-newdata.R <arm>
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
cat("lib: arm=", arm, " frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    dirname(find.package("frmtmb.survival")), "; frmtmb.sample ",
    format(packageVersion("frmtmb.sample")), " ",
    dirname(find.package("frmtmb.sample")), "\n", sep = "")
set.seed(1234)
dd <- data.frame(time = c(stats::rexp(80), rep(1000, 20)),
                 cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
sub_draws <- function(fit, n = 8L, seed = 1L) {
  tpl <- fit$frame[["par_template"]]
  est <- unlist(lapply(names(tpl), function(cp) fit$estimates[[cp]]))
  lab <- frmtmb::brms_par_labels(fit)
  set.seed(seed)
  M <- matrix(rep(est, each = n) + stats::rnorm(n * length(est), 0, 0.05),
              n, dimnames = list(NULL, lab))
  M <- cbind(frmtmb.sample:::draws_to_natural(M, fit), lp__ = 0)
  structure(list(stanfit = NULL, draws = M, fit = fit, data = fit$data),
            class = "frmtmb_draws")
}
try_msg <- function(expr) {
  tryCatch({
    force(expr)
    "ok"
  }, error = function(e) paste("ERROR:", substr(conditionMessage(e), 1, 160)))
}
forms <- list(
  linear = bf(time | cens(cens) + bhaz(df = 8) ~ x),
  nl = bf(time | cens(cens) + bhaz(df = 8) ~ a0 + a1 * x, a0 ~ 1, a1 ~ 1,
          nl = TRUE))
for (nm in names(forms)) {
  cat("==", nm, "\n")
  fit <- tryCatch(frm(forms[[nm]], family = cox(), data = dd),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    cat("  fit ERROR:", conditionMessage(fit), "\n")
    next
  }
  sp <- fit$frame$aterm_values$time$bhaz_spec
  cat("  fitted knots:", signif(sp$internal, 7), "| boundary:",
      signif(sp$boundary, 7), " logLik", format(logLik(fit)), "\n")
  ds <- sub_draws(fit)
  ll <- log_lik(ds)
  for (rows in list(1:10, c(85, 3, 90), 81:100)) {
    nd <- dd[rows, ]
    l1 <- log_lik(ds, newdata = nd)
    cat(sprintf("  log_lik(newdata = rows %s): max |diff| from fitted columns %.3g\n",
                paste(range(rows), collapse = ".."),
                max(abs(unclass(l1) - unclass(ll)[, rows]))))
    # what the subset's own knots would be: the knots a re-derivation
    # would place
    bs <- frmtmb.survival:::bhaz_spec
    sp2 <- if ("events" %in% names(formals(bs))) {
      bs(nd$time, 8, 3, TRUE, events = nd$time[nd$cens == 0])
    } else {
      bs(nd$time, 8, 3, TRUE)
    }
    cat("    a re-derived basis would put knots at", signif(sp2$internal, 5),
        "boundary", signif(sp2$boundary, 5), "\n")
  }
  # new rows (not fitted): refused, not re-derived
  nd <- dd[1:10, ]
  nd$cens <- 0
  nd$time[1] <- 0.123
  cat("  log_lik(newdata = changed rows):",
      try_msg(log_lik(ds, newdata = nd)), "\n")
  cat("  loo(newdata = rows 1:10):",
      try_msg(suppressWarnings(loo(ds, newdata = dd[1:10, ]))), "\n")
  cat("  kfold(draws):", try_msg(kfold(ds)), "\n")
  cat("  kfold(fit):", try_msg(kfold(fit)), "\n")
  cat("  predict(newdata, link):",
      try_msg(predict(fit, newdata = nd, type = "link")), "\n")
  cat("  predict(newdata, response):",
      try_msg(predict(fit, newdata = nd)), "\n")
  cat("  posterior_epred(draws, newdata):",
      try_msg(posterior_epred(ds, newdata = nd)), "\n")
  cat("  posterior_linpred(draws, newdata):",
      try_msg(posterior_linpred(ds, newdata = nd)), "\n")
}
cat("DONE\n")
})
