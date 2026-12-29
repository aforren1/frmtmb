# The restart loop on and off where nl_sign_probe() does not run (optim,
# profile, quadrature), and nonfinite_not_converged() on and off on the
# prior its documentation names. Rscript dev/prune-noprobe.R <lib> <starts>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/prune-lib.R")
ns <- asNamespace("frmtmb"); K <- as.numeric(a[2])
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
arm <- function(p, call) {
  o <- get(p, ns); r <- list()
  for (z in c("on", "off")) {
    f <- o; if (z == "off") body(f) <- pr_off[[p]]
    put(p, f); w <- character(0)
    m <- withCallingHandlers(tryCatch(call(), error = function(e) e),
      warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    r[[z]] <- if (inherits(m, "error")) list(NA, NA, conditionMessage(m)) else
      list(m$opt$objective, m$opt$convergence, paste(sort(unique(w)), collapse = ";"))
  }
  put(p, o); r
}
say <- function(tag, r) cat(sprintf("%-42s on %.4f code %s [%s] | off %.4f code %s [%s] | off-on %.4g\n", tag,
  r$on[[1]], r$on[[2]], substr(r$on[[3]], 1, 60), r$off[[1]], r$off[[2]], substr(r$off[[3]], 1, 60), r$off[[1]] - r$on[[1]]))
for (fam in c("cumulative", "acat", "bernoulli")) for (k in 1:4) for (m in c("optim", "profile", "quad")) {
  set.seed(1000 * k + 7); n <- 120; g <- factor(rep(1:12, 10))
  x <- round(rnorm(n), 3); e <- 1.5 * exp(0.6 * x) + rnorm(12, 0, 0.5)[g]
  y <- if (fam == "bernoulli") rbinom(n, 1, plogis(e - 1.5)) else as.integer(cut(e + rlogis(n), c(-Inf, 0.5, 1.5, 3, Inf)))
  d <- data.frame(x, y, g)
  fo <- if (m == "quad") bf(y ~ b1 * exp(b2 * x), b1 ~ 1 + (1 | g), b2 ~ 1, nl = TRUE) else
    bf(y ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE)
  say(paste("loop", fam, k, m), arm("nl_fit_off_saddle", function() frm(fo, data = d, family = get(fam, ns)(),
    quadrature = m == "quad", control = if (m == "optim") frmtmb_control(optimizer = "optim", starts = K) else
      frmtmb_control(profile = m == "profile", starts = K))))
}
for (k in 1:6) for (pr in c("lognormal(0, 1)", "gamma(2, 1)", "inv_gamma(2, 1)")) {
  set.seed(k); n <- 60; x <- rnorm(n); y <- -1.5 * x + rnorm(n)
  say(paste("nonfinite", k, pr), arm("nonfinite_not_converged", function() frm(y ~ x, data = data.frame(x, y),
    prior = set_prior(pr, class = "b", coef = "x", lb = 0), control = frmtmb_control(starts = K))))
}
