# Lane smallsilent, item 6254: the bands at an OBSERVED level of (1 | g)
# on the data of dev/reviews/parity2-short-obslevel.R (30 groups of 2
# rows, seed 100): frmtmb's Wald band, its boot band (boot 400, seed 2),
# and a hand-rolled parametric bootstrap that redraws every group's
# effect, the level's included, and reads the level's PREDICTION error
# in each replicate (frm() refits and fitted() only, no frmtmb bootstrap
# code): band = estimate + percentiles of (refit - replicate truth).
#   Rscript dev/smallsilent-ce-handboot.R <base|lane> [nboot]
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
nb <- if (length(a) > 1) as.integer(a[2]) else 400L
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
set.seed(100)
d <- data.frame(x = rnorm(60), g = factor(rep(1:30, each = 2)))
d$y <- 1 + 0.5 * d$x + rnorm(30)[d$g] + rnorm(60, sd = 2)
fb <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
ic <- list(x = c(-1, 0, 1))
wid <- function(ce) ce$x$upper__ - ce$x$lower__
f4 <- function(v) paste(format(v, digits = 4), collapse = " ")
for (l in c("10", "3")) {
  cw <- conditional_effects(fb, "x", re_formula = NULL, int_conditions = ic,
                            conditions = data.frame(g = l))
  t0 <- proc.time()[["elapsed"]]
  cb <- suppressMessages(conditional_effects(
    fb, "x", re_formula = NULL, int_conditions = ic, band = "boot",
    boot = nb, seed = 2, conditions = data.frame(g = l)))
  tb <- proc.time()[["elapsed"]] - t0
  cat(sprintf("FRMTMB level %s wald est %s width %s\n", l,
              f4(cw$x$estimate__), f4(wid(cw))))
  cat(sprintf("FRMTMB level %s boot%d est %s width %s lower %s upper %s (%.1fs)\n",
              l, nb, f4(cb$x$estimate__), f4(wid(cb)), f4(cb$x$lower__),
              f4(cb$x$upper__), tb))
}
# the hand-rolled reference
beta <- fixef(fb)[, "Estimate"]
vc <- VarCorr(fb)
sdb <- vc$g$sd[1, 1]
sig <- sigma(fb)
stopifnot(is.finite(sdb), is.finite(sig), length(beta) == 2)
cat(sprintf("fit: beta %s sd_g %.4f sigma %.4f\n", f4(beta), sdb, sig))
set.seed(2)
X <- cbind(1, d$x)
nd <- lapply(c("10", "3"), function(l) {
  data.frame(x = c(-1, 0, 1), g = factor(l, levels = levels(d$g)))
})
est <- lapply(nd, function(n) fitted(fb, newdata = n, re_formula = NULL)[,
  "Estimate"])
err <- lapply(nd, function(n) matrix(NA_real_, nb, 3))
for (r in seq_len(nb)) {
  bs <- rnorm(30, 0, sdb)
  ys <- drop(X %*% beta) + bs[d$g] + rnorm(60, 0, sig)
  dr <- d
  dr$y <- ys
  fr <- tryCatch(suppressWarnings(suppressMessages(
    frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dr))),
    error = function(e) NULL)
  if (is.null(fr)) next
  for (k in seq_along(nd)) {
    l <- as.integer(as.character(nd[[k]]$g[1]))
    truth <- beta[1] + beta[2] * nd[[k]]$x + bs[l]
    err[[k]][r, ] <- fitted(fr, newdata = nd[[k]], re_formula = NULL)[,
      "Estimate"] - truth
  }
}
for (k in seq_along(nd)) {
  q <- apply(err[[k]], 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  lo <- est[[k]] + q[1, ]
  hi <- est[[k]] + q[2, ]
  cat(sprintf(paste("HAND level %s nboot %d ok %d est %s width %s",
                    "sd(err) %s mean(err) %s\n"),
              as.character(nd[[k]]$g[1]), nb, sum(!is.na(err[[k]][, 1])),
              f4(est[[k]]), f4(hi - lo), f4(apply(err[[k]], 2, sd, na.rm = TRUE)),
              f4(colMeans(err[[k]], na.rm = TRUE))))
}
cat("done\n")
