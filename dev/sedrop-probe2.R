# Lane sedrop: a family fit-end verdict beside a group sd at 0.
#   Rscript dev/sedrop-probe2.R before|after
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "after")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
grab <- function(expr) {
  w <- character(0); m <- character(0)
  t0 <- proc.time()[[3]]
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1L]); invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, class(x)[1L]); invokeRestart("muffleMessage")
  })
  list(value = v, w = w, m = m, sec = proc.time()[[3]] - t0)
}
show <- function(lab, r) {
  an <- r$value$cache$se_fit_an %||% r$value$cache$se_analysis
  cat(sprintf("%-14s %.2fs w=[%s] m=[%s] lost=%s named=%s\n", lab, r$sec,
              paste(r$w, collapse = ","), paste(r$m, collapse = ","),
              paste(names(an$lost), an$lost, sep = ":", collapse = " "),
              paste(r$value$cache$se_explained_named, collapse = " ")))
}
# zero_one_inflated_beta with 0s and no 1: the coi verdict; mu has a
# grouping term with no group variance
for (s in 1:6) {
  set.seed(s)
  n <- 300
  d <- data.frame(x = rnorm(n), g = factor(sample(1:12, n, TRUE)))
  y <- plogis(0.3 + 0.5 * d$x + rnorm(n, 0, 0.8))
  y <- pmin(pmax(rbeta(n, 4 * plogis(0.3 + 0.5 * d$x), 4 * (1 - plogis(0.3 + 0.5 * d$x))), 1e-6), 1 - 1e-6)
  y[sample(n, 30)] <- 0
  d$y <- y
  r <- grab(frm(bf(y ~ x + (1 | g)), data = d,
                family = zero_one_inflated_beta()))
  show(paste("zoib seed", s), r)
  # the control: Beta-type data with 0s and 1s
  d2 <- d
  d2$y[sample(which(d2$y > 0), 30)] <- 1
  r2 <- grab(frm(bf(y ~ x + (1 | g)), data = d2,
                 family = zero_one_inflated_beta()))
  show(paste("ctrl seed", s), r2)
}
