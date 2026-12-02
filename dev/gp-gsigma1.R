# Lane gp, 6390: gsigma step 40 seed 1 (dev/gpstop-ng.R data). The default,
# the theta start of the record, and starts from the constant-sigma model.
# Args: arm (base|lane) [seed] [n] [curve]
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
seed <- if (length(args) > 1) as.integer(args[2]) else 1L
n <- if (length(args) > 2) as.integer(args[3]) else 40L
cn <- if (length(args) > 3) args[4] else "step"
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
q <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
set.seed(74000 + seed * 31 + n)
x <- sort(round(runif(n, 0, 10), 4))
eta <- curves[[cn]](x)
d <- data.frame(x = x, z = rnorm(n), y = eta + 0.02 * rnorm(n))
fo <- bf(y ~ gp(x), sigma ~ z)
rep1 <- function(lbl, r) {
  f <- r$v
  if (inherits(f, "error")) { cat(lbl, "ERROR", conditionMessage(f), "\n"); return() }
  cat(sprintf("%s ll %.6f code %d warn [%s] theta %s betad %s beta %s\n", lbl,
              as.numeric(logLik(f)), f$opt$convergence, paste(r$w, collapse = ","),
              paste(signif(f$estimates$theta, 5), collapse = ","),
              paste(signif(f$estimates$betad, 5), collapse = ","),
              paste(signif(f$estimates$beta, 5), collapse = ",")))
}
t0 <- proc.time()[[3]]
r0 <- q(frm(fo, data = d, family = gaussian()))
cat("wall default", proc.time()[[3]] - t0, "\n")
rep1("default", r0)
th <- r0$v$estimates$theta
th[] <- c(log(0.7552), log(0.7996))
rep1("theta-start", q(frm(fo, data = d, family = gaussian(), start = list(theta = th))))
rc <- q(frm(y ~ gp(x), data = d, family = gaussian()))
rep1("const-sigma", rc)
fc <- rc$v
bd <- r0$v$estimates$betad; bd[] <- 0; bd[1] <- fc$estimates$betad[1]
rep1("const-start-theta", q(frm(fo, data = d, family = gaussian(),
  start = list(theta = fc$estimates$theta))))
rep1("const-start-all", q(frm(fo, data = d, family = gaussian(),
  start = list(theta = fc$estimates$theta, beta = fc$estimates$beta, betad = bd))))
rep1("const-start-betad", q(frm(fo, data = d, family = gaussian(),
  start = list(beta = fc$estimates$beta, betad = bd))))
cat("DONE\n")
