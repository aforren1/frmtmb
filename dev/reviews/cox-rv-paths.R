# Reviewer of lane cox: post-fit paths and the cox() baseline basis.
#   Rscript dev/reviews/cox-rv-paths.R <arm>
# arm "after" = wt-cox-lib first; "before" = rellib-r25 (frmtmb.survival
# 0.4.1 of 0.86.0). Both with brms 2.24.0.
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, REL, USR), before = c(UP, REL, USR)))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
})
cat("lib: arm=", arm, " frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    format(packageVersion("frmtmb.survival")), " ",
    dirname(find.package("frmtmb.survival")), "; brms ",
    format(packageVersion("brms")), "\n", sep = "")
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
  list(v = v, w = w)
}
showw <- function(lab, r) {
  cat(sprintf("  %s: %d warning(s)%s%s\n", lab, length(r$w),
              if (length(r$w)) paste0(" first: ", substr(r$w[1], 1, 70)) else "",
              if (inherits(r$v, "error")) paste0(" ERROR: ", substr(conditionMessage(r$v), 1, 120)) else ""))
}
set.seed(77)
n <- 150
x <- stats::rnorm(n)
tt <- stats::rexp(n, exp(-0.5 + 0.6 * x))
ct <- stats::rexp(n, 0.25)
d <- data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)

cat("== 1. refit() with a new response keeps the fit's basis rows?\n")
f0 <- cap(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x), family = cox(), data = d))
showw("fit", f0)
fit <- f0$v
sp <- fit$frame$aterm_values$time$bhaz_spec
cat(sprintf("  fit knots %s | boundary %s | logLik %.10g\n",
            paste(signif(sp$internal, 8), collapse = " "),
            paste(signif(sp$boundary, 8), collapse = " "), as.numeric(logLik(fit))))
# a new response: the same rows, times shrunk so every one stays inside the
# fit's boundary knots, and permuted so the rows' times change order
set.seed(78)
y_new <- sample(d$time) * 0.8
r1 <- cap(refit(fit, y_new))
showw("refit(fit, y_new)", r1)
# the model refit() should fit: the new times on the FIT's knots
d2 <- d; d2$time <- y_new
f2 <- cap(frm(bf(time | cens(cens) ~ x),
              family = cox(df = 6, knots = sp$internal, Boundary.knots = sp$boundary),
              data = d2))
showw("frm on new times, fit's knots", f2)
f3 <- cap(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x), family = cox(), data = d2))
showw("frm on new times, own knots", f3)
if (!inherits(r1$v, "error")) {
  cat(sprintf("  refit logLik %.10g, b_x %.8g\n", as.numeric(logLik(r1$v)),
              fixef(r1$v, flatten = TRUE)[["x"]] %||% NA))
}
cat(sprintf("  fresh (fit's knots) logLik %.10g, b_x %.8g\n", as.numeric(logLik(f2$v)),
            fixef(f2$v, flatten = TRUE)[["x"]]))
cat(sprintf("  fresh (own knots) logLik %.10g, b_x %.8g\n", as.numeric(logLik(f3$v)),
            fixef(f3$v, flatten = TRUE)[["x"]]))
if (!inherits(r1$v, "error")) {
  Zr <- r1$v$frame$aterm_values$time$Zbhaz
  Zf <- f2$v$frame$aterm_values$time$Zbhaz
  cat(sprintf("  refit's Zbhaz vs fresh-with-fit-knots Zbhaz: max abs diff %.3g\n",
              max(abs(Zr - Zf))))
  cat(sprintf("  refit's Zbhaz vs ORIGINAL fit's Zbhaz: max abs diff %.3g\n",
              max(abs(Zr - fit$frame$aterm_values$time$Zbhaz))))
}

cat("== 2. update() on the same data places the same knots\n")
u <- cap(update(fit, . ~ . + I(x^2)))
showw("update(+ x^2)", u)
if (!inherits(u$v, "error")) {
  cat(sprintf("  knots identical: %s\n",
              identical(u$v$frame$aterm_values$time$bhaz_spec, sp)))
}

cat("== 3. tied events (fallback): warnings on post-fit methods\n")
dt <- d
dt$time <- pmax(round(dt$time * 2) / 2, 0.5)
ft <- cap(frm(bf(time | cens(cens) + bhaz(df = 7) ~ x), family = cox(), data = dt))
showw("fit (tied, df 7)", ft)
if (!inherits(ft$v, "error")) {
  fit2 <- ft$v
  showw("summary", cap(capture.output(summary(fit2))))
  showw("logLik", cap(logLik(fit2)))
  showw("frm_linpred link", cap(frm_linpred(fit2, type = "link")))
  showw("frm_linpred newdata", cap(frm_linpred(fit2, newdata = dt[1:5, ], type = "link")))
  showw("cox_baseline", cap(cox_baseline(fit2)))
  showw("update(same)", cap(update(fit2, . ~ .)))
  showw("conditional_effects", cap(conditional_effects(fit2)))
  showw("vcov", cap(vcov(fit2)))
  showw("anova vs + x^2", cap(anova(fit2, update(fit2, . ~ . + I(x^2)))))
}
cat("DONE\n")
})
