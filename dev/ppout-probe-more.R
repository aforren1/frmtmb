# Lane ppout: outputs on the families the parity harness does not cover
# (ordinal, categorical, mixture, refusals, autocor) and on predict() of
# a fit. Seed 20261203 for the data, 7 for the chains.
# Usage: Rscript dev/ppout-probe-more.R [arm]
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("lib: frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| brms",
    as.character(packageVersion("brms")), "\n")
show <- function(label, expr) {
  cat("\n==", label, "\n")
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    cat("WARNING:", conditionMessage(w), "\n")
    invokeRestart("muffleWarning")
  }), error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(r)) print(r)
  invisible(r)
}
samp <- function(fit) {
  suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 46, warmup = 40, refresh = 0,
               seed = 7)))
}
n <- 60
set.seed(20261203)
d <- data.frame(x = rnorm(n))
d$yo <- ordered(cut(d$x + rlogis(n), c(-Inf, -1, 0.5, 2, Inf),
                    labels = c("a", "b", "c", "d")))
d$yc <- factor(sample(c("p", "q", "r"), n, TRUE))
d$yh <- ifelse(runif(n) < 0.3, 0L, as.integer(d$yo))
d$ym <- ifelse(runif(n) < 0.4, rnorm(n, -2), rnorm(n, 2))
d$yb <- rbeta(n, 2, 3)
d$g <- factor(rep(1:6, each = 10))
d$t <- rep(1:10, 6)
d$yg <- rnorm(n, d$x)

for (fn in c("cumulative", "sratio", "cratio", "acat")) {
  fit <- suppressWarnings(frm(bf(yo ~ x), family = get(fn)(), data = d))
  ds <- samp(fit)
  ep <- posterior_epred(ds)
  pr <- posterior_predict(ds, output = "probability")
  yi <- as.integer(d$yo)
  cum <- t(vapply(seq_len(nrow(pr)), function(s) {
    vapply(seq_len(n), function(i) sum(ep[s, i, seq_len(yi[i])]), 0)
  }, numeric(n)))
  de <- posterior_predict(ds, output = "density")
  dens <- t(vapply(seq_len(nrow(pr)), function(s) ep[s, , ][cbind(seq_len(n),
                                                          yi)], numeric(n)))
  qq <- posterior_predict(ds, output = "quantile", p = 0.5)
  qref <- t(vapply(seq_len(nrow(pr)), function(s) {
    vapply(seq_len(n), function(i) which(cumsum(ep[s, i, ]) >= 0.5)[1], 0)
  }, numeric(n)))
  up <- posterior_predict(ds, output = "probability", lower.tail = FALSE,
                          log.p = TRUE)
  cat(sprintf("ORD %-10s prob-vs-cumsum(epred) maxabs=%.3e dens maxabs=%.3e quant mismatches=%d upper-log maxabs=%.3e\n",
              fn, max(abs(pr - cum)), max(abs(de - dens)), sum(qq != qref),
              max(abs(exp(up) - (1 - cum)))))
}
fit <- suppressWarnings(frm(bf(yh ~ x), family = hurdle_cumulative(),
                            data = d))
ds <- samp(fit)
show("hurdle_cumulative probability, first 2 draws x 6 rows",
     posterior_predict(ds, output = "probability")[1:2, 1:6])
show("hurdle_cumulative y, first 6", d$yh[1:6])
show("hurdle_cumulative quantile p = 0.01, 0.99",
     rbind(posterior_predict(ds, output = "quantile", p = 0.01)[1, 1:6],
           posterior_predict(ds, output = "quantile", p = 0.99)[1, 1:6]))
fit <- suppressWarnings(frm(bf(yc ~ x), family = categorical(), data = d))
ds <- samp(fit)
ep <- posterior_epred(ds)
pr <- posterior_predict(ds, output = "probability")
yi <- as.integer(d$yc)
cum <- t(vapply(seq_len(nrow(pr)), function(s) {
  vapply(seq_len(n), function(i) sum(ep[s, i, seq_len(yi[i])]), 0)
}, numeric(n)))
cat(sprintf("CAT categorical prob-vs-cumsum(epred) maxabs=%.3e\n",
            max(abs(pr - cum))))

fit <- suppressWarnings(frm(bf(ym ~ 1), family = mixture(gaussian(),
                                                         gaussian()),
                            data = d))
ds <- samp(fit)
show("mixture of gaussians: probability at q = 0, draw 1, rows 1:3",
     posterior_predict(ds, output = "probability", q = 0)[1, 1:3])
show("mixture: quantile p = 0.5 then probability at it (want 0.5)", {
  qm <- posterior_predict(ds, output = "quantile", p = 0.5)
  posterior_predict(ds, output = "probability", q = qm[1, 1])[1, 1]
})
for (fn in c("xbeta", "zero_one_inflated_beta")) {
  fit <- suppressWarnings(frm(bf(yb ~ x), family = get(fn)(), data = d))
  ds <- samp(fit)
  show(paste(fn, "probability"), posterior_predict(ds,
                                                   output = "probability"))
  show(paste(fn, "density, draw 1, rows 1:3"),
       posterior_predict(ds, output = "density")[1, 1:3])
}
fit <- suppressWarnings(frm(bf(yg ~ x + ar(time = t, gr = g, cov = TRUE)),
                            family = gaussian(), data = d))
ds <- samp(fit)
show("ar(cov = TRUE) probability", posterior_predict(ds,
                                                     output = "probability"))
fit <- suppressWarnings(frm(bf(yg ~ x + ar(time = t, gr = g)),
                            family = gaussian(), data = d))
ds <- samp(fit)
show("ar(cov = FALSE) probability, draw 1, rows 1:4",
     posterior_predict(ds, output = "probability")[1, 1:4])
show("refusals: q without output", posterior_predict(ds, q = 1))
show("refusals: p without quantile", posterior_predict(ds, output = "pit",
                                                       p = 0.5))
show("refusals: quantile without p", posterior_predict(ds,
                                                      output = "quantile"))
show("refusals: p = 1.2", posterior_predict(ds, output = "quantile",
                                            p = 1.2))
show("refusals: q length 3", posterior_predict(ds, output = "density",
                                               q = 1:3))
show("partial output 'prob', draw 1 rows 1:3",
     posterior_predict(ds, output = "prob")[1, 1:3])
show("positional: output is position 12",
     names(formals(frmtmb.sample:::posterior_predict.frmtmb_draws))[1:19])

# predict() on a fit
fit <- frm(bf(yg ~ x), family = gaussian(), data = d)
set.seed(1)
show("predict(fit, output = 'probability'), rows 1:3",
     predict(fit, output = "probability", ndraws = 400)[1:3, ])
set.seed(1)
show("predict(fit, output = 'quantile', p = 0.5), rows 1:3 vs fitted",
     cbind(predict(fit, output = "quantile", p = 0.5, ndraws = 400)[1:3, 1],
           fitted(fit)[1:3, 1]))
set.seed(1)
show("predict(fit, propagate_error = FALSE, output = 'density', log = TRUE)",
     cbind(predict(fit, output = "density", log = TRUE, ndraws = 3,
                   propagate_error = FALSE)[1:3, 1],
           dnorm(d$yg[1:3], fitted(fit)[1:3, 1], sigma(fit), log = TRUE)))
fitp <- frm(bf(y ~ x), family = poisson(),
            data = transform(d, y = rpois(n, exp(0.5 + 0.3 * x))))
set.seed(2)
show("predict(poisson fit, output = 'pit', summary = FALSE) dims",
     dim(predict(fitp, output = "pit", summary = FALSE, ndraws = 50)))
show("predict(newdata without response, output = 'probability')",
     predict(fitp, newdata = data.frame(x = 0), output = "probability"))
show("predict(newdata, q = 2, output = 'probability')",
     predict(fitp, newdata = data.frame(x = 0), output = "probability",
             q = 2, ndraws = 200))
