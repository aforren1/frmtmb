# Lane cumse, fix round 1, F1 and F2: the test "a REML direction lost
# through the coefficients takes them" (test-se-reparam-reml.R) draw by
# draw: seed `seed` of the review's degree-7 cumulative design, covariate
# moved by k * 2e-15 of itself, k = 0..19, against the RTMB reference of
# the same file (cum7_data(), cum7_reference(), sourced from the test
# file). Per draw: what was lost, the coefficients' NaN count and largest
# |pkg / ref - 1| over the finite ones, and the same for fitted().
# With "at", the reference is taken at the package's outer estimates, as
# the test takes it.
#   Rscript dev/cumse-f1draws.R <base|lane> <seed> [k range] [opt|at]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seed <- as.integer(a[2])
ks <- if (length(a) >= 3L) eval(parse(text = a[3])) else 0:19
at_pkg <- length(a) >= 4L && a[4] %in% c("at", "at-noaxis")
# "at-noaxis" also takes se_axis_remeasure() out, as the lift test does
noaxis <- length(a) >= 4L && a[4] == "at-noaxis"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "seed", seed, "\n")
if (noaxis) {
  utils::assignInNamespace("se_axis_remeasure", function(...) NULL, "frmtmb")
}
src <- readLines("tests/testthat/test-se-reparam-reml.R")
grab <- function(name) {
  i <- grep(paste0("^", name, " <- function"), src)
  j <- i - 1L + which(src[i:length(src)] == "}")[1]
  eval(parse(text = src[i:j]), envir = globalenv())
}
grab("cum7_data")
grab("cum7_reference")
q <- function(expr) suppressWarnings(suppressMessages(expr))
xs <- paste0("x", 1:7)
for (k in ks) {
  d <- cum7_data(seed, k)
  fit <- q(frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g), data = d,
               family = cumulative(), REML = TRUE))
  th <- fit$opt$par
  ref <- if (at_pkg) {
    cum7_reference(d, c(th[names(th) == "tau_raw"], th[["theta"]]))
  } else cum7_reference(d)
  lost <- frmtmb:::sdr_of(fit)$se_lost
  se <- q(summary(fit))$fixed[xs, "Est.Error"]
  w <- character()
  fi <- withCallingHandlers(fitted(fit), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })[, "Est.Error", ]
  rc <- abs(se / ref$coef - 1)
  rf <- abs(fi / ref$fitted - 1)
  mx <- function(x) if (any(is.finite(x))) format(max(x, na.rm = TRUE),
                                                   digits = 4) else "none"
  cat(sprintf(paste("k %2d lost [%s]: coef NaN %d of 7, finite rel max %s;",
                    "fitted NaN %d of %d, finite rel max %s; warnings %d%s\n"),
              k, paste(names(lost), lost, collapse = ","), sum(is.nan(se)),
              mx(rc[!is.nan(se)]), sum(is.nan(fi)), length(fi),
              mx(rf[!is.nan(fi)]), length(w),
              if (length(w)) paste0(" [", substr(w[1], 1, 150), "]") else ""))
}
