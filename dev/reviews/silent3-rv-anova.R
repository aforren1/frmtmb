# Review of lane silent3: anova() same-data guard, false positives.
#   Rscript dev/reviews/silent3-rv-anova.R <before|after>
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
    format(packageVersion("frmtmb")), "eam",
    dirname(find.package("frmtmb.eam")),
    format(packageVersion("frmtmb.eam")), "mice",
    format(packageVersion("mice")), "arm", arm, "\n")
try_anova <- function(tag, ...) {
  r <- tryCatch(suppressWarnings(anova(...)), error = function(e) e)
  if (inherits(r, "error")) {
    cat(sprintf("%-52s REFUSED: %s\n", tag,
                substr(gsub("\n", " ", conditionMessage(r)), 1, 140)))
  } else if (inherits(r, "frmtmb_pooled_anova")) {
    cat(sprintf("%-52s COMPARED: statistic %s\n", tag,
                format(r$statistic, digits = 6)))
  } else {
    cat(sprintf("%-52s COMPARED: Chisq %s\n", tag,
                paste(format(r$Chisq, digits = 6), collapse = " ")))
  }
}
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
qm <- function(...) suppressWarnings(suppressMessages(frm_multiple(...)))

set.seed(7)
d <- ddm_simulate(300, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.3)
d$x <- stats::rnorm(300)
d$w1 <- 1
d$w2 <- stats::runif(300, 0.5, 2)
# A: rows 1:10 have no rt in either fit; their dec differs between columns
d$rtna <- d$rt
d$rtna[1:10] <- NA
d$updrop <- d$upper
d$updrop[1:10] <- 1 - d$updrop[1:10]
# B: x2 missing on rows 11:20, only fit 2 reads it, so its rows differ
d$x2 <- d$x
d$x2[11:20] <- NA
w_na1 <- q(bf(rtna | dec(upper) ~ 1, bias = 0.3), family = wiener(), data = d)
w_na2 <- q(bf(rtna | dec(updrop) ~ x, bias = 0.3), family = wiener(),
           data = d)
try_anova("A dec differs only on rows neither fit reads", w_na1, w_na2)
w1 <- q(bf(rt | dec(upper) ~ 1, bias = 0.3), family = wiener(), data = d)
w1w <- q(bf(rt | dec(upper) + weights(w1) ~ x, bias = 0.3), family = wiener(),
         data = d)
try_anova("B same dec, weights all 1 on one fit", w1, w1w)
w1ww <- q(bf(rt | dec(upper) + weights(w2) ~ 1, bias = 0.3),
          family = wiener(), data = d)
w2ww <- q(bf(rt | dec(upper) + weights(w2) ~ x, bias = 0.3),
          family = wiener(), data = d)
try_anova("C same dec, same weights on both", w1ww, w2ww)
w1bs <- q(bf(rt | dec(upper) ~ 1, bs ~ x, bias = 0.3), family = wiener(),
          data = d)
try_anova("D same dec, bs ~ x on one fit", w1, w1bs)
d$updbl <- as.numeric(d$upper)
d$uplog <- d$upper == 1
w1d <- q(bf(rt | dec(updbl) ~ x, bias = 0.3), family = wiener(), data = d)
w1l <- q(bf(rt | dec(uplog) ~ x, bias = 0.3), family = wiener(), data = d)
try_anova("E same dec, numeric copy", w1, w1d)
try_anova("F same dec, logical copy", w1, w1l)
# three fits, the third other data
w3f <- d
w3f$upper[1:5] <- 1 - w3f$upper[1:5]
w3 <- q(bf(rt | dec(upper) ~ x, bias = 0.3), family = wiener(), data = w3f)
try_anova("G three fits, model 3 other dec", w1, w1bs, w3)
# dec on a subset of rows via data rows dropped by NA in dec itself
d$upna <- d$upper
d$upna[21:25] <- NA
wn1 <- q(bf(rt | dec(upna) ~ 1, bias = 0.3), family = wiener(), data = d)
wn2 <- q(bf(rt | dec(upna) ~ x, bias = 0.3), family = wiener(), data = d)
try_anova("H NA in dec drops the same rows in both", wn1, wn2)

# pooled: the same mids, two formulas, NA in a predictor only
set.seed(31)
n <- 80
dm <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
dm$y <- stats::rnorm(n, 0.3 + 0.5 * dm$x)
dm$x[sample(n, 12)] <- NA
dm$w <- stats::runif(n, 0.5, 2)
ia <- mice::mice(dm, m = 3, seed = 1, printFlag = FALSE)
ma <- qm(bf(y ~ x + z) + gaussian(), data = ia)
mb <- qm(bf(y ~ x) + gaussian(), data = ia)
try_anova("P1 pooled: same mids, x imputed, two formulas", ma, mb)
mwa <- qm(bf(y | weights(w) ~ x + z) + gaussian(), data = ia)
mwb <- qm(bf(y | weights(w) ~ x) + gaussian(), data = ia)
try_anova("P2 pooled: same mids, same weights", mwa, mwb)
# y imputed too: two formulas, same mids
dm2 <- dm
dm2$y[sample(n, 10)] <- NA
ib <- mice::mice(dm2, m = 3, seed = 4, printFlag = FALSE)
mc <- qm(bf(y ~ x + z) + gaussian(), data = ib)
md <- qm(bf(y ~ z) + gaussian(), data = ib)
try_anova("P3 pooled: same mids, x and y imputed", mc, md)
# the same imputations given as a list, in another row order per imputation
lst <- lapply(seq_len(3), function(i) mice::complete(ib, i))
lstr <- lapply(lst, function(di) di[rev(seq_len(nrow(di))), ])
me1 <- qm(bf(y ~ x + z) + gaussian(), data = lst)
me2 <- qm(bf(y ~ z) + gaussian(), data = lstr)
try_anova("P4 pooled: list vs reversed rows of the same", me1, me2)
try_anova("P5 pooled: mids vs list of its completes", mc, me2)
# pooled wiener with dec
set.seed(8)
dw <- ddm_simulate(200, mu = 0.8, bs = 1.4, ndt = 0.3, bias = 0.3)
dw$x <- stats::rnorm(200)
dwl <- list(dw, dw)
dwl2 <- dwl
dwl2[[2]]$upper[1:10] <- 1 - dwl2[[2]]$upper[1:10]
pw1 <- qm(bf(rt | dec(upper) ~ 1, bias = 0.3) + wiener(), data = dwl)
pw2 <- qm(bf(rt | dec(upper) ~ x, bias = 0.3) + wiener(), data = dwl)
pw3 <- qm(bf(rt | dec(upper) ~ x, bias = 0.3) + wiener(), data = dwl2)
try_anova("W1 pooled wiener, same dec", pw1, pw2)
try_anova("W2 pooled wiener, other dec in imputation 2", pw1, pw3)
cat("DONE\n")
