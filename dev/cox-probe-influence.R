# Lane cox: influence()'s deletion refits rebuild the frame from the kept
# rows (R/influence.R). s() and gp() keep the fit's basis there; does a
# cox() baseline keep its knots, or are they placed again?
#   Rscript dev/cox-probe-influence.R
local({
.libPaths(c("C:/Users/adf44/source/r/wt-cox-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
})
cat("lib: frmtmb.survival ", dirname(find.package("frmtmb.survival")), "\n")
set.seed(5)
n <- 60
dd <- data.frame(x = stats::rnorm(n), g = factor(rep(1:6, each = 10)))
tt <- stats::rexp(n, exp(-0.5 + 0.7 * dd$x))
ct <- stats::rexp(n, 0.3)
dd$time <- pmin(tt, ct)
dd$cens <- as.numeric(tt > ct)
fit <- frm(bf(time | cens(cens) ~ x), family = cox(), data = dd)
full <- fit$frame$aterm_values$time$bhaz_spec$internal
# a refit without group 1, through the same path influence() takes
keep <- dd$g != "1"
sp1 <- frm(bf(time | cens(cens) ~ x), family = cox(), data = dd[keep, ],
           dry_run = "frame")$aterm_values$time$bhaz_spec$internal
cat("full-data knot:", full, "; knot from the rows without group 1:", sp1,
    "\n")
inf <- tryCatch(influence(fit, groups = "g", data = dd), error = function(e) e)
if (inherits(inf, "error")) {
  cat("influence(): ERROR", conditionMessage(inf), "\n")
} else {
  cat("influence() ran; class", class(inf), "\n")
}
cat("DONE\n")
})
