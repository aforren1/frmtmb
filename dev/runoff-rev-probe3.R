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
show <- function(lbl, r) {
  f <- r$value
  if (inherits(f, "error")) { cat(lbl, "ERROR", conditionMessage(f), "\n"); return(invisible()) }
  cat(lbl, ":", f$cert$level, rs(f), "|", wcls(r$w), "\n")
  v <- cap(vcov(f, full = TRUE))
  se <- sqrt(diag(v$value))
  print(signif(se, 5))
  cat("lost:", lostf(f), "| vcov warn:", wcls(v$w), "\n")
  s <- cap(summary(f))$value
  print(signif(rbind(s$fixed[, c("Estimate", "Est.Error"), drop = FALSE],
                     s$spec_pars[, c("Estimate", "Est.Error"), drop = FALSE]), 5))
}
y0 <- ob_y(201, -7, 9)
g3 <- factor(rep(c("a", "b", "c"), length.out = 300))
gg <- factor(rep(1:15, each = 20))
dP <- data.frame(y = y0, x = ob_x, g = g3, gg = gg)
cat("\n== P1. ordbeta no exact 0, profile = TRUE ==\n")
show("profile", cap(frm(y ~ x, family = ordbeta(), data = dP,
                        control = frmtmb_control(profile = TRUE))))
cat("\n== P2. ordbeta no exact 0, (1 | gg) in mu ==\n")
show("re", cap(frm(y ~ x + (1 | gg), family = ordbeta(), data = dP)))
cat("\n== P3. thres probit with (1 | gg) ==\n")
set.seed(3)
x0 <- rnorm(200)
yt <- cut(x0 + rnorm(200), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
dT <- data.frame(y = yt, x = x0, gg = factor(rep(1:20, each = 10)))
show("thres re", cap(frm(y | thres(4) ~ x + (1 | gg), data = dT,
                         family = cumulative("probit"))))
cat("\n== P4. ordbeta no exact 0, kappa ~ x ==\n")
show("kappa~x", cap(frm(bf(y ~ x, kappa ~ x), family = ordbeta(), data = dP)))
cat("PROBE DONE\n")
