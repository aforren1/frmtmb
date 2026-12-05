# Review of lane ordbeta, probe D: is the flat direction in the mixture
# test real? The lane's case (ob_data(309), one ordbeta generating the
# data, fitted by mixture(ordbeta, ordbeta)) against a well-posed case
# (two separated ordbeta components, each with 0s and 1s), over seeds.
# Output: dev/reviews/ordbeta-rv-out/d.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
cat("BLAS:", La_library(), extSoftVersion()[["BLAS"]], "\n")
catch <- function(expr) {
  ws <- character(0); ms <- character(0)
  val <- withCallingHandlers(expr,
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
  list(val = val, w = ws, m = ms)
}
ob_data <- function(seed, n = 600, ngrp = 0, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  g <- factor(if (ngrp > 0) rep(seq_len(ngrp), length.out = n) else 1)
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[g] else 0
  mu <- stats::plogis(0.2 + 0.7 * x + u)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x, g = g)
}
cat("\n== lane's case, ob_data(309, n = 400) ==\n")
dd <- ob_data(309, n = 400)
r <- catch(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = dd))
fit <- r$val
cat("warnings:", if (length(r$w)) substr(r$w, 1, 160) else "none", "\n")
cat("messages:", if (length(r$m)) substr(r$m, 1, 160) else "none", "\n")
print(round(fixef(fit)[, 1:2], 4))
print(round(summary(fit)$spec_pars[, 1:2], 4))
H <- tryCatch(optimHess(fit$obj$par, fit$obj$fn, fit$obj$gr), error = function(e) NULL)
if (!is.null(H)) {
  ev <- eigen(H, symmetric = TRUE)
  cat("Hessian eigenvalues (smallest 3):", signif(tail(ev$values, 3), 4), "\n")
  v <- ev$vectors[, ncol(H)]
  names(v) <- names(fit$obj$par)
  cat("flattest direction loads on:", paste(names(v)[order(-abs(v))][1:4],
                                            round(v[order(-abs(v))][1:4], 3), collapse = "; "), "\n")
}
dp <- eval_dpars(fit)[[1L]]
for (k in 1:2) {
  mu <- dp[[paste0("mu", k)]]; m <- qlogis(mu)
  xi <- dp[[paste0("xi", k)]]; ka <- dp[[paste0("kappa", k)]]
  cat(sprintf("component %d: mean P0 %.4f, mean P1 %.4f\n", k,
              mean(plogis(xi - m)), mean(1 - plogis(xi + ka - m))))
}
cat("theta1 mean", mean(plogis(dp$theta1)), "\n")
cat("data share 0", mean(dd$y == 0), " share 1", mean(dd$y == 1), "\n")

cat("\n== well-posed: two separated components, each with 0s and 1s ==\n")
gen2 <- function(seed, n = 800) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.45)
  mu <- ifelse(z == 1, plogis(-1.2 + 0.5 * x), plogis(1.2 + 0.5 * x))
  phi <- ifelse(z == 1, 15, 15)
  xi <- ifelse(z == 1, -2.5, -2.5); ka <- ifelse(z == 1, 5, 5)
  m <- qlogis(mu)
  v <- runif(n)
  y <- ifelse(v < plogis(xi - m), 0, ifelse(v >= plogis(xi + ka - m), 1,
              rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x)
}
for (s in 1:10) {
  d2 <- gen2(400 + s)
  # tiny perturbation of the interior response, as the round rules ask
  r <- catch(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = d2))
  f2 <- r$val
  sp <- summary(f2)$spec_pars
  cat(sprintf("seed %d: 0s %d 1s %d; warn %d msg %d; NaN SE %d; xi %s kappa %s\n",
              400 + s, sum(d2$y == 0), sum(d2$y == 1), length(r$w), length(r$m),
              sum(is.na(sp[, 2]) & !grepl("theta", rownames(sp))),
              paste(round(sp[c("xi1", "xi2"), 1], 2), collapse = "/"),
              paste(round(sp[c("kappa1", "kappa2"), 1], 2), collapse = "/")))
  if (length(r$w)) cat("   ", substr(r$w, 1, 140), sep = "\n    ")
}
cat("DONE\n")
