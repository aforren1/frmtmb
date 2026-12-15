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
`%||%` <- function(a, b) if (is.null(a)) b else a
cat("\n== T1. ordbeta: variance left along N in cov_fixed_prop, per draw ==\n")
for (nm in c("ordbeta_no0", "ordbeta_no0_xig")) {
  for (k in 0:19) {
    f <- cap(runoff_fixtures[[nm]](k))$value
    if (arm != "after") break
    sdr <- ns$sdr_of(f)
    N <- f$cache$se_runoff_null
    P <- sdr$cov_fixed_prop
    if (is.null(P)) { cat(nm, k, "no prop\n"); next }
    on <- ns$outer_par_names(f)
    Pz <- P; Pz[!is.finite(Pz)] <- 0
    v <- colSums(N * (Pz %*% N)) / colSums(N^2)
    ro <- on %in% f$cache$se_runoff_named
    cat(sprintf("%s k=%2d %s | N'PN %.3g | diag prop run-off %s | kept var max %.3g | raw? %s | N load %s\n",
                nm, k, lostf(f), max(v),
                paste(signif(diag(P)[ro], 3), collapse = ","),
                max(diag(Pz)[!ro]), !is.null(sdr$cov_fixed_raw),
                paste(signif(N[ro, 1], 3), collapse = ",")))
  }
}
cat("\n== T2. thres probit draw 0: newdata on a grid past the run-off ==\n")
f <- cap(runoff_fixtures$thres_probit(0))$value
s <- summary(f)$fixed
I <- s[grep("^Intercept", rownames(s)), "Estimate"]; b <- s["x", "Estimate"]
nd <- data.frame(x = seq(4, 22, by = 0.5))
ft <- cap(fitted(f, newdata = nd))$value
eta <- b * nd$x
out <- data.frame(x = nd$x, d3 = round(I[3] - eta, 2),
  P3 = signif(ft[, "Estimate", 3], 3), P3se = signif(ft[, "Est.Error", 3], 3),
  P3lim = signif(1 - pnorm(I[2] - eta), 3),
  P4 = signif(ft[, "Estimate", 4], 3), P4se = signif(ft[, "Est.Error", 4], 3),
  P5 = signif(ft[, "Estimate", 5], 3), P5se = signif(ft[, "Est.Error", 5], 3))
print(out, row.names = FALSE)
cat("PROBE DONE\n")
