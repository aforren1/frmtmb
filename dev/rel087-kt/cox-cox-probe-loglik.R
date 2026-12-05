# Lane cox, item 1: frmtmb's cox() log likelihood against brms 2.24.0's
# log_lik() at brms's own draws, on two designs with heavy censoring
# (where event-time and all-time knots differ most).
#   Rscript dev/cox-probe-loglik.R <arm>
# The brms fits are made once (rstan, seed 1, 1 chain, 400 iterations)
# and kept in dev/cox-out/brmsfit-<design>.rds, so both arms read the
# same draws. Also checks brms's own newdata path: log_lik(newdata = a
# subset of the rows) equals those columns of log_lik(), so brms reuses
# the fitted knots (#1898).
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/rellib-r26"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, USR),
                 before = c(REL, UP, USR)))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
  library(brms)
})
cat("lib: arm=", arm, " frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; brms ",
    format(packageVersion("brms")), " ", dirname(find.package("brms")),
    "\n", sep = "")
heavy <- function(seed = 31, n = 200) {
  set.seed(seed)
  x <- stats::rnorm(n)
  tt <- stats::rexp(n, exp(-2 + 0.7 * x))
  ct <- stats::rexp(n, 1)
  data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
}
beyond <- function(seed = 1234) {
  set.seed(seed)
  data.frame(time = c(stats::rexp(80), rep(1000, 20)),
             cens = c(rep(0, 80), rep(1, 20)), x = stats::rnorm(100))
}
fo <- time | cens(cens) + bhaz(df = 8) ~ x
designs <- list(heavy = heavy(), beyond = beyond())
for (nm in names(designs)) {
  dd <- designs[[nm]]
  rds <- file.path("C:/Users/adf44/source/r/frmtmb-wt-cox/dev/cox-out", paste0("brmsfit-", nm, ".rds"))
  if (file.exists(rds)) {
    bf_fit <- readRDS(rds)
  } else {
    bf_fit <- brm(brms::bf(fo), data = dd, family = brms::cox(), chains = 1,
                  iter = 400, warmup = 200, seed = 1, refresh = 0,
                  backend = "rstan")
    saveRDS(bf_fit, rds)
  }
  cat(sprintf("== %s: n=%d events=%d, brmsfit made by brms %s\n", nm,
              nrow(dd), sum(dd$cens == 0), format(bf_fit$version$brms)))
  ll_b <- log_lik(bf_fit)
  dr <- as.data.frame(as_draws_df(bf_fit))
  sb <- as.matrix(dr[, grep("^sbhaz\\[", names(dr))])
  fit <- withCallingHandlers(
    frm(frmtmb::bf(fo), family = frmtmb.survival::cox(), data = dd),
    warning = function(w) {
      cat("  frm warning: ", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    })
  p0 <- fit$obj$env$last.par.best
  # control: the objective at the optimum is the fit's logLik()
  cat(sprintf("  control: -fn(opt) - logLik = %.3g\n",
              -fit$obj$fn(p0) - as.numeric(logLik(fit))))
  ib <- which(names(p0) == "beta")
  is <- which(names(p0) == "sbhaz_raw")
  # the fixed effects in the order the fit holds them
  cat("  beta:", names(fixef_by_dpar(fit)$mu), "\n")
  stopifnot(length(ib) == 2L, length(is) == ncol(sb) - 1L,
            identical(unname(p0[ib]), unname(fit$estimates[["beta"]])))
  take <- seq(1, nrow(dr), length.out = 50)
  tot_f <- tot_b <- numeric(length(take))
  for (k in seq_along(take)) {
    i <- take[k]
    p <- p0
    p[ib] <- c(dr$b_Intercept[i], dr$b_x[i])
    p[is] <- frmtmb:::mo_coords(sb[i, ])
    tot_f[k] <- -fit$obj$fn(p)
    tot_b[k] <- sum(ll_b[i, ])
  }
  d <- tot_f - tot_b
  cat(sprintf("  total log lik over %d draws: max |frm - brms| %.3g, ",
              length(take), max(abs(d))),
      sprintf("ratio to max |brms| %.3g; brms range %.2f to %.2f\n",
              max(abs(d)) / max(abs(tot_b)), min(tot_b), max(tot_b)))
  # brms's newdata path reuses the fitted knots
  sub <- dd[1:10, ]
  ll_n <- log_lik(bf_fit, newdata = sub)
  cat(sprintf("  brms log_lik(newdata = rows 1:10) vs columns 1:10: %.3g\n",
              max(abs(ll_n - ll_b[, 1:10]))))
  sd_n <- standata(bf_fit, newdata = sub)
  sd_0 <- standata(bf_fit)
  cat("  brms standata(newdata) knots: ",
      paste(signif(attr(sd_n$Zbhaz, "knots"), 7), collapse = " "),
      "; fitted: ", paste(signif(attr(sd_0$Zbhaz, "knots"), 7),
                          collapse = " "), "\n")
}
cat("DONE\n")
})
