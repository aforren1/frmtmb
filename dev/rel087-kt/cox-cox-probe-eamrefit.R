# Lane cox, review H2: does refit() keep data that a family built from
# the OLD response (frmtmb_family(aterm_data =))? Checked on frmtmb.eam's
# gddm() (time-grid indices of each row) and wiener() (an interval's
# lower edge), against a fresh fit on the new response.
#   Rscript dev/cox-probe-eamrefit.R <arm>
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
  library(frmtmb.eam)
})
cat("lib: arm=", arm, " frmtmb ", dirname(find.package("frmtmb")),
    "; frmtmb.eam ", dirname(find.package("frmtmb.eam")), "\n", sep = "")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
cmp <- function(lab, rf, ref) {
  cat(sprintf("%s: refit logLik %.10g, fresh fit logLik %.10g, diff %.3g\n",
              lab, as.numeric(logLik(rf)), as.numeric(logLik(ref)),
              as.numeric(logLik(rf)) - as.numeric(logLik(ref))))
}
## gddm(): the rows' grid indices are built from the response times
set.seed(5)
d <- gddm_simulate(120L, mu = 2, bs = 2.5, ndt = 0.25,
                   control = gddm_control(t_max = 2))
d$cond <- rep(1:2, length.out = 120L)
ctl <- gddm_control(t_max = 2, dt = 0.05, ny = 51L)
fo <- bf(rt | vint(upper, cond) ~ 1, bs ~ 1, ndt ~ 1, bias = 0.5)
fit <- q(frm(fo, family = gddm(control = ctl), data = d))
set.seed(6)
# later times: the fit's ndt bound stays below every one
y_new <- pmin(d$rt * 1.05, 1.95)
rf <- q(refit(fit, y_new))
d2 <- d
d2$rt <- y_new
ref <- q(frm(fo, family = gddm(control = ctl), data = d2))
cmp("gddm", rf, ref)
cat("  refit's .gddm$i1 equals the fit's:",
    identical(rf$frame$aterm_values$rt$.gddm$i1,
              fit$frame$aterm_values$rt$.gddm$i1),
    "; equals the fresh fit's:",
    identical(rf$frame$aterm_values$rt$.gddm$i1,
              ref$frame$aterm_values$rt$.gddm$i1), "\n")
## wiener(): an interval-censored row's lower edge is the response
set.seed(29)
w <- ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.5)
w$code <- 0L
w$y2 <- w$rt
pick <- which(w$rt > stats::quantile(w$rt, 0.3))[seq(1, 150, by = 3)]
w$code[pick] <- 2L
w$y2[pick] <- w$rt[pick] + 0.5
wf <- bf(rt | dec(upper) + cens(code, y2) ~ 1, bias = 0.5)
fit <- q(frm(wf, family = wiener(), data = w))
y_new <- w$rt * 1.05
rf <- q(refit(fit, y_new))
w2 <- w
w2$rt <- y_new
ref <- q(frm(wf, family = wiener(), data = w2))
cmp("wiener interval", rf, ref)
cat("  refit's cens_ylo equals the new response:",
    identical(as.numeric(rf$frame$aterm_values$rt$cens_ylo),
              as.numeric(y_new)), "\n")
cat("DONE\n")
})
