# Reviewer of lane cox, short check of fix round 1: refit() after the core
# aterm_data hook (R/sugar.R). Families without aterm_data must refit as
# on 0.86.0; a cox() refit must equal a fresh fit on the fit's knots.
#   Rscript dev/reviews/cox-rv-fix-refit.R <arm>
# arm "after" = wt-cox-lib first; "before" = rellib-r25 (0.86.0). Both
# with brms 2.24.0; frmtmb.eam from rellib-r25 in both (unchanged code).
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/rellib-r26"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, USR), before = c(REL, UP, USR)))
suppressMessages({
  library(frmtmb)
  library(frmtmb.survival)
  library(frmtmb.eam)
})
cat("lib: arm=", arm, " frmtmb ", format(packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; frmtmb.survival ",
    dirname(find.package("frmtmb.survival")), "; frmtmb.eam ",
    format(packageVersion("frmtmb.eam")), " ", dirname(find.package("frmtmb.eam")),
    "; brms ", format(packageVersion("brms")), "\n", sep = "")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
cap <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
  list(v = v, w = w)
}
show <- function(lab, r) {
  if (inherits(r$v, "error")) {
    cat(sprintf("%s: ERROR %s\n", lab, substr(conditionMessage(r$v), 1, 150)))
    return(invisible())
  }
  fe <- fixef(r$v, flatten = TRUE)
  cat(sprintf("%s: warnings %d | logLik %.12g | fixef %s\n", lab, length(r$w),
              as.numeric(logLik(r$v)), paste(sprintf("%.9g", fe), collapse = " ")))
}
set.seed(101)
n <- 200
d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:20, 10)),
                t = stats::runif(n, 0.5, 3), w = stats::runif(n, 0.3, 2))
d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.5)[d$g] + stats::rnorm(n)
d$cnt <- stats::rpois(n, d$t * exp(0.2 + 0.4 * d$x))
d$cc <- ifelse(d$y > 2, "right", "none")
d$yc <- pmin(d$y, 2)
set.seed(102)
ynew <- d$y + stats::rnorm(n, 0, 0.3)
cntnew <- stats::rpois(n, d$t * exp(0.1 + 0.5 * d$x))

f <- cap(frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d))
show("gaussian fit", f); show("gaussian refit", cap(refit(f$v, ynew)))
f <- cap(frm(bf(cnt ~ x + offset(log(t))), family = poisson(), data = d))
show("poisson+offset fit", f); show("poisson+offset refit", cap(refit(f$v, cntnew)))
f <- cap(frm(bf(yc | cens(cc) ~ x), family = gaussian(), data = d))
show("gaussian cens fit", f); show("gaussian cens refit", cap(refit(f$v, pmin(ynew, 2))))
f <- cap(frm(bf(y | weights(w) ~ x), family = gaussian(), data = d))
show("gaussian weights fit", f); show("gaussian weights refit", cap(refit(f$v, ynew)))

set.seed(29)
wd <- ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.5)
f <- cap(frm(bf(rt | dec(upper) ~ 1, bias = 0.5), family = wiener(), data = wd))
show("wiener fit", f)
show("wiener refit rt*1.05", cap(refit(f$v, wd$rt * 1.05)))
wd$code <- 0L; wd$y2 <- wd$rt
pick <- which(wd$rt > stats::quantile(wd$rt, 0.3))[seq(1, 150, by = 3)]
wd$code[pick] <- 2L; wd$y2[pick] <- wd$rt[pick] + 0.5
f <- cap(frm(bf(rt | dec(upper) + cens(code, y2) ~ 1, bias = 0.5),
             family = wiener(), data = wd))
show("wiener interval fit", f)
r <- cap(refit(f$v, wd$rt * 1.05))
show("wiener interval refit rt*1.05", r)
w2 <- wd; w2$rt <- wd$rt * 1.05
show("wiener interval fresh rt*1.05",
     cap(frm(bf(rt | dec(upper) + cens(code, y2) ~ 1, bias = 0.5),
             family = wiener(), data = w2)))

# the review's cox case (cox-rv-paths.R, seed 77/78)
set.seed(77)
n <- 150
x <- stats::rnorm(n)
tt <- stats::rexp(n, exp(-0.5 + 0.6 * x))
ct <- stats::rexp(n, 0.25)
dc <- data.frame(time = pmin(tt, ct), cens = as.numeric(tt > ct), x = x)
f <- cap(frm(bf(time | cens(cens) + bhaz(df = 6) ~ x), family = cox(), data = dc))
show("cox fit", f)
sp <- f$v$frame$aterm_values$time$bhaz_spec
set.seed(78)
y_new <- sample(dc$time) * 0.8
r <- cap(refit(f$v, y_new))
show("cox refit", r)
d2 <- dc; d2$time <- y_new
fr <- cap(frm(bf(time | cens(cens) ~ x),
              family = cox(df = 6, knots = sp$internal, Boundary.knots = sp$boundary),
              data = d2))
show("cox fresh, fit's knots", fr)
if (!inherits(r$v, "error")) {
  a <- r$v$frame$aterm_values$time; b <- fr$v$frame$aterm_values$time
  cat(sprintf("cox refit vs fresh: Zbhaz identical %s, Zcbhaz identical %s, |dlogLik|/|logLik| %.3g\n",
              identical(a$Zbhaz, b$Zbhaz), identical(a$Zcbhaz, b$Zcbhaz),
              abs(as.numeric(logLik(r$v)) - as.numeric(logLik(fr$v))) / abs(as.numeric(logLik(fr$v)))))
}
show("cox refit past upper knot", cap(refit(f$v, replace(dc$time, 1, sp$boundary[2] * 1.1))))
show("cox refit own times", cap(refit(f$v, dc$time)))

if (arm == "after") {
  # the on-boundary corner (cox-rv-fix-ties2.txt): smallest time is a
  # tied event run, lower Boundary.knots given at it
  set.seed(3)
  dd <- data.frame(time = c(rep(1.8, 6), round(stats::runif(54, 1.9, 12), 1)),
                   x = stats::rnorm(60))
  dd$cens <- c(rep(0, 30), rep(1, 30))
  fo <- time | cens(cens) + bhaz(df = 8, Boundary.knots = c(1.8, 13)) ~ x
  s <- cap(brms::standata(brms::bf(fo), data = dd, family = brms::cox()))
  fm <- cap(frm(bf(fo), family = cox(), data = dd, dry_run = "frame"))
  cat("on-boundary corner: brms warnings:", length(s$w),
      if (length(s$w)) substr(s$w[1], 1, 60), "\n")
  if (!inherits(s$v, "error")) cat("  brms knots", sprintf("%.17g", attr(s$v$Zbhaz, "knots")),
                                   "| min Zbhaz", min(s$v$Zbhaz), "\n")
  else cat("  brms error", conditionMessage(s$v), "\n")
  cat("  frmtmb warnings:", length(fm$w), "\n")
  if (!inherits(fm$v, "error")) cat("  frmtmb knots",
    sprintf("%.17g", fm$v$aterm_values$time$bhaz_spec$internal), "\n")
  else cat("  frmtmb error", substr(conditionMessage(fm$v), 1, 120), "\n")
}
cat("DONE\n")
})
