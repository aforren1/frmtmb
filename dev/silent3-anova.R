# anova()'s same-data check on a registered observed term (frmtmb.eam's
# dec()) and on pooled frm_multiple() fits.
#   Rscript dev/silent3-anova.R <before|after>
arm <- commandArgs(trailingOnly = TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages({
  library(frmtmb)
  library(frmtmb.eam)
})
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "frmtmb.eam lib:",
    dirname(find.package("frmtmb.eam")), "brms",
    format(packageVersion("brms")), "arm", arm, "\n")
try_anova <- function(tag, ...) {
  r <- tryCatch(suppressWarnings(anova(...)), error = function(e) e)
  if (inherits(r, "error")) {
    cat(sprintf("%-44s REFUSED: %s\n", tag,
                substr(conditionMessage(r), 1, 150)))
  } else if (inherits(r, "frmtmb_pooled_anova")) {
    cat(sprintf("%-44s COMPARED: statistic %s, p %s\n", tag,
                format(r$statistic, digits = 6), format(r$p, digits = 4)))
  } else {
    cat(sprintf("%-44s COMPARED: Chisq %s, logLik %s\n", tag,
                paste(format(r$Chisq, digits = 6), collapse = " "),
                paste(format(r$logLik, digits = 8), collapse = " ")))
  }
}
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
qm <- function(...) suppressWarnings(suppressMessages(frm_multiple(...)))

set.seed(7)
d <- ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.3)
d$x <- stats::rnorm(300)
# dec() codes a factor's first level 0, the lower boundary: `side` codes
# every row the other way, `side2` as `upper` does
d$side <- factor(ifelse(d$upper == 1, "up", "down"), levels = c("up", "down"))
d$side2 <- factor(ifelse(d$upper == 1, "up", "down"),
                  levels = c("down", "up"))
# 30 rows whose boundary is flipped: the same times, other boundaries
d$flip <- d$upper
d$flip[1:30] <- 1 - d$flip[1:30]
w1 <- q(bf(rt | dec(upper) ~ 1, bias = 0.3), family = wiener(), data = d)
w2 <- q(bf(rt | dec(upper) ~ x, bias = 0.3), family = wiener(), data = d)
wf <- q(bf(rt | dec(flip) ~ x, bias = 0.3), family = wiener(), data = d)
ws <- q(bf(rt | dec(side) ~ x, bias = 0.3), family = wiener(), data = d)
ws2 <- q(bf(rt | dec(side2) ~ x, bias = 0.3), family = wiener(), data = d)
wr <- q(bf(rt | dec(upper) ~ x, bias = 0.3), family = wiener(),
        data = d[rev(seq_len(nrow(d))), ])
gx <- q(rt ~ x, family = lognormal(), data = d)
try_anova("wiener: dec(upper) vs dec(flip) [other dec]", w1, wf)
try_anova("wiener: dec(upper) vs lognormal(rt) [no dec]", w1, gx)
try_anova("wiener: dec(upper) vs dec(upper) [same]", w1, w2)
try_anova("wiener: dec(upper) vs dec(side) [reversed]", w1, ws)
try_anova("wiener: dec(upper) vs dec(side2) [same, factor]", w1, ws2)
try_anova("wiener: dec(upper) vs reversed rows [same]", w1, wr)

# pooled frm_multiple(): three imputations of the same 80 rows
set.seed(21)
n <- 80
dm <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
dm$y <- stats::rnorm(n, 0.3 + 0.5 * dm$x)
dm$w <- stats::runif(n, 0.5, 2)
dm$c <- ifelse(dm$y > 1, "right", "none")
imps <- list(dm, dm, dm)
other <- imps
other[[2]]$y <- rev(other[[2]]$y)
shifted <- lapply(imps, function(di) di)
shifted[[3]] <- rbind(dm[9:80, ], dm[1:8, ])
shifted[[3]]$y[73:80] <- shifted[[3]]$y[73:80] + 1
m1 <- qm(bf(y ~ x + z) + gaussian(), data = imps)
m0 <- qm(bf(y ~ x) + gaussian(), data = imps)
m0o <- qm(bf(y ~ x) + gaussian(), data = other)
m0w <- qm(bf(y | weights(w) ~ x) + gaussian(), data = imps)
m0c <- qm(bf(y | cens(c) ~ x) + gaussian(), data = imps)
m0s <- qm(bf(y ~ x) + gaussian(), data = shifted)
try_anova("pooled: other y in imputation 2", m1, m0o)
try_anova("pooled: weights(w) on one fit", m1, m0w)
try_anova("pooled: cens(c) on one fit", m1, m0c)
try_anova("pooled: other values on 8 rows, imp 3", m1, m0s)
try_anova("pooled: the same imputations", m1, m0)
