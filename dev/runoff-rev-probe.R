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
  r <- tryCatch(ns$cert_reason(x), error = function(e) NA)
  paste0(class(x)[1], "/", r)
}, ""), collapse = ";")
lostf <- function(fit) {
  l <- ns$sdr_of(fit)$se_lost
  if (!length(l)) return("-")
  paste(names(l), l, sep = "=", collapse = ",")
}
rs <- function(fit) paste(names(fit$cert$reasons), collapse = ",")

cat("\n== A. poisson joint end: y ~ g (treatment), group a all 0 ==\n")
set.seed(5)
dA <- data.frame(g = factor(rep(c("a", "b"), each = 50)), x = rnorm(100))
dA$y <- ifelse(dA$g == "a", 0L, rpois(100, 3))
for (form in c("y ~ g", "y ~ g + x", "y ~ 0 + g + x")) {
  tab <- character(0)
  for (k in 0:19) {
    dk <- dA
    dk$x <- dA$x * (1 + 2e-15 * k)
    r <- cap(frm(as.formula(form), family = poisson(), data = dk))
    if (inherits(r$value, "error")) {
      tab <- c(tab, paste("ERROR", conditionMessage(r$value))); next
    }
    f <- r$value
    tab <- c(tab, paste(f$cert$level, rs(f), "|", wcls(r$w), "|", lostf(f),
                        "| code", f$opt$convergence))
  }
  cat(form, "\n"); print(table(tab))
}
# a zero-inflation probability run off (family parameter, quiet "limit")
set.seed(7)
dz <- data.frame(x = rnorm(200))
dz$y <- rpois(200, exp(0.5 + 0.3 * dz$x))
r <- cap(frm(bf(y ~ x, zi ~ 1), family = zero_inflated_poisson(), data = dz))
cat("zip, no excess zeros:", r$value$cert$level, rs(r$value), "|",
    wcls(r$w), "|", lostf(r$value), "\n")
# censored gaussian, every row right-censored
set.seed(3)
dc <- data.frame(x = rnorm(60))
dc$y <- 1 + dc$x + rnorm(60)
dc$cen <- "right"
r <- cap(frm(y | cens(cen) ~ x, data = dc))
if (!inherits(r$value, "error")) {
  cat("all right-censored:", r$value$cert$level, rs(r$value), "|",
      wcls(r$w), "|", lostf(r$value), "\n")
} else cat("all right-censored: ERROR", conditionMessage(r$value), "\n")

cat("\n== B. ordbeta no exact 0, y ~ x, 20 draws ==\n")
tab <- character(0)
for (k in 0:19) {
  r <- cap(runoff_fixtures$ordbeta_no0(k))
  f <- r$value
  sdr <- ns$sdr_of(f)
  ft <- cap(fitted(f))$value
  tab <- c(tab, paste(f$cert$level, "|", lostf(f), "| limattr",
                      !is.null(attr(sdr$se_null, "limit")),
                      "| fitted NaN", sum(!is.finite(ft[, "Est.Error"])),
                      "| pred NaN", sum(!is.finite(
                        cap(predict(f))$value[, "Est.Error"]))))
}
print(table(tab))

cat("\n== C. ordbeta no exact 0, log1p xi, xi ~ g ==\n")
y0 <- ob_y(201, -7, 9)
g3 <- factor(rep(c("a", "b", "c"), length.out = 300))
dC <- data.frame(y = y0, x = ob_x, g = g3)
for (lx in c("identity", "log1p")) {
  r <- cap(frm(bf(y ~ x, xi ~ g), family = ordbeta(link_xi = lx), data = dC))
  f <- r$value
  if (inherits(f, "error")) { cat(lx, "ERROR", conditionMessage(f), "\n"); next }
  cat(lx, ":", f$cert$level, rs(f), "| pars",
      paste(unlist(lapply(f$cert$reasons, `[[`, "pars")), collapse = ","),
      "|", wcls(r$w), "\n")
  se <- sqrt(diag(cap(vcov(f, full = TRUE))$value))
  print(signif(cbind(est = f$opt$par, se = se), 5))
  cat("lost:", lostf(f), "\n")
}
cat("kappa ~ g, no exact 0:\n")
r <- cap(frm(bf(y ~ x, kappa ~ g), family = ordbeta(), data = dC))
f <- r$value
if (!inherits(f, "error")) {
  cat(f$cert$level, rs(f), "| pars",
      paste(unlist(lapply(f$cert$reasons, `[[`, "pars")), collapse = ","),
      "|", wcls(r$w), "\n")
  se <- sqrt(diag(cap(vcov(f, full = TRUE))$value))
  print(signif(cbind(est = f$opt$par, se = se), 5))
} else cat("ERROR", conditionMessage(f), "\n")
cat("xi ~ x (continuous), no exact 0:\n")
r <- cap(frm(bf(y ~ x, xi ~ x), family = ordbeta(), data = dC))
f <- r$value
if (!inherits(f, "error")) {
  cat(f$cert$level, rs(f), "| pars",
      paste(unlist(lapply(f$cert$reasons, `[[`, "pars")), collapse = ","),
      "|", wcls(r$w), "\n")
  se <- sqrt(diag(cap(vcov(f, full = TRUE))$value))
  print(signif(cbind(est = f$opt$par, se = se), 5))
} else cat("ERROR", conditionMessage(f), "\n")

cat("\n== D. thres probit: fitted() NaN per category, draw 0 ==\n")
r <- cap(runoff_fixtures$thres_probit(0))
f <- r$value
ft <- cap(fitted(f))$value
cat("dim", dim(ft), "\n")
print(apply(ft[, "Est.Error", ], 2, function(s) sum(!is.finite(s))))
print(signif(apply(ft[, "Estimate", ], 2, range), 4))
cat("Est.Error range, finite rows, per category:\n")
print(signif(apply(ft[, "Est.Error", ], 2, function(s) {
  s <- s[is.finite(s)]; if (length(s)) range(s) else c(NA, NA)
}), 4))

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
cat("PROBE DONE\n")
