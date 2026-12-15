# Review probe of lane runoff. Usage: runoff-rev-probe.R <after|base>
arm <- commandArgs(TRUE)[[1]]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
cap <- function(expr) {
  w <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
wcls <- function(w) paste(vapply(w, function(x) {
  r <- tryCatch(paste(ns$cert_reason(x), collapse = "+"),
                error = function(e) NA)
  paste0(class(x)[1], "/", r)
}, ""), collapse = ";")
lostf <- function(fit) {
  l <- ns$sdr_of(fit)$se_lost
  if (!length(l)) return("-")
  paste(names(l), l, sep = "=", collapse = ",")
}
rs <- function(fit) paste(names(fit$cert$reasons), collapse = ",")
cat("\n== E. ordinal mixture with a threshold above the data ==\n")
omx_data <- function(seed, n = 400) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n),
                  g = factor(sample(c("a", "b"), n, TRUE)))
  cls <- stats::rbinom(n, 1, stats::plogis(-0.4 + 0.5 * d$z))
  lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) +
    stats::rlogis(n) / exp(0.3 * d$z * cls)
  d$y <- 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5)
  d$yh <- ifelse(stats::runif(n) < stats::plogis(-1.2 + 0.5 * d$z), 0L, d$y)
  d
}
dE <- omx_data(20261016)
for (ord in c("none", "mu")) {
  r <- cap(frm(bf(y | thres(4) ~ x),
               family = mixture(cumulative(), sratio(), order = ord),
               data = dE))
  f <- r$value
  if (inherits(f, "error")) { cat("ERROR", conditionMessage(f), "\n"); next }
  cat("order", ord, ":", f$cert$level, rs(f), "|", wcls(r$w), "\n")
  cat("lost:", lostf(f), "\n")
  se <- sqrt(diag(cap(vcov(f, full = TRUE))$value))
  print(format(se, digits = 10))
}

cat("\n== F. displays on thres probit draw 0 ==\n")
r <- cap(runoff_fixtures$thres_probit(0))
f <- r$value
o <- cap(capture.output(print(diagnose(f))))
cat(if (inherits(o$value, "error")) paste("diagnose ERROR",
                                          conditionMessage(o$value)) else
  o$value, sep = "\n")
o <- cap(capture.output(print(summary(f))))
cat(if (inherits(o$value, "error")) "summary ERROR" else o$value, sep = "\n")
o <- cap(capture.output(print(f$cert)))
cat(if (inherits(o$value, "error")) "cert print ERROR" else o$value,
    sep = "\n")
pd <- cap(predict(f, draws = 50))
cat("predict(draws=) :", if (inherits(pd$value, "error"))
  conditionMessage(pd$value) else "ok", "|", wcls(pd$w), "\n")

cat("\n== G. thres probit draw 0: P(Y = 3) rows and their upper tail ==\n")
r <- cap(runoff_fixtures$thres_probit(0))
f <- r$value
ftw <- cap(fitted(f))
ft <- ftw$value
cat("fitted() warnings:", wcls(ftw$w), "\n")
tail45 <- ft[, "Estimate", 4] + ft[, "Estimate", 5]
cat("max P(Y>=4) over all rows:", format(max(tail45), digits = 4), "\n")
# a fixed set of rows: the 15 largest P(Y >= 4)
o <- order(-tail45)[1:15]
print(data.frame(row = o, P3 = signif(ft[o, "Estimate", 3], 6),
                 P3se = signif(ft[o, "Est.Error", 3], 4),
                 tail = signif(tail45[o], 3)))
cat("\n== H. ordbeta no exact 0 draw 0: diagnose() ==\n")
r <- cap(runoff_fixtures$ordbeta_no0(0))
o <- cap(capture.output(print(diagnose(r$value))))
cat(if (inherits(o$value, "error")) paste("diagnose ERROR",
                                          conditionMessage(o$value)) else
  o$value, sep = "\n")
cat("PROBE DONE\n")
