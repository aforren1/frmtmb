# Lane gp, 6390: the profile start's rows on 21 roundings of the response,
# y * (1 + 2e-15 k), k = 0 to 20. Per rounding: the lane default, the
# default with gp_profile_applies() mocked to FALSE, and test-gp-profile.R's
# reference (best of its four theta starts at code 0).
# Args: rows "curve:n:seed,..."
args <- commandArgs(TRUE)
rows <- strsplit(strsplit(args[1], ",")[[1]], ":")
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
real <- ns$gp_profile_applies
put <- function(f) {
  unlockBinding("gp_profile_applies", ns)
  assign("gp_profile_applies", f, envir = ns)
  lockBinding("gp_profile_applies", ns)
}
q <- function(e) suppressWarnings(suppressMessages(e))
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
fo <- bf(y ~ gp(x), sigma ~ z)
for (r in rows) {
  cn <- r[1]; n <- as.integer(r[2]); seed <- as.integer(r[3])
  fails <- 0L
  for (k in 0:20) {
    set.seed(74000 + seed * 31 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
    d$y <- d$y * (1 + 2e-15 * k)
    l <- as.numeric(logLik(q(frm(fo, data = d, family = gaussian()))))
    put(function(frame) FALSE)
    b <- as.numeric(logLik(q(frm(fo, data = d, family = gaussian()))))
    put(real)
    ref <- -Inf
    for (th in list(c(log(0.7552), log(0.7996)), c(0, log(0.3)),
                    c(0, log(1)), c(log(1.5), log(0.3)))) {
      f <- tryCatch(q(frm(fo, data = d, family = gaussian(), start = list(theta = th))),
                    error = function(e) NULL)
      if (!is.null(f) && identical(f$opt$convergence, 0L)) ref <- max(ref, as.numeric(logLik(f)))
    }
    pass <- l >= ref - 1e-6 * abs(ref)
    fails <- fails + !pass
    cat(sprintf("ULP %s %d %d k %d lane %.6f off %.6f ref %.6f pass %s\n", cn, n, seed,
                k, l, b, ref, pass))
  }
  cat(sprintf("ULPSUM %s %d %d draws 21 fail %d\n", cn, n, seed, fails))
}
cat("DONE\n")
