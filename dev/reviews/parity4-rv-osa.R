# Reviewer of lane parity4: what else the new xbeta / zoib cdf_log slots
# reach: residuals(type = "osa"), a zoib mixture component, interval
# censoring and truncation of an xbeta mixture. Seed 20261206.
#   Rscript dev/reviews/parity4-rv-osa.R <lane|base>
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "lane"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(frmtmb); library(betareg)})
cat("arm:", arm, "lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
try_w <- function(expr) {
  ws <- character(0)
  r <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) {cat("ERROR:", conditionMessage(e), "\n"); NULL})
  if (length(ws)) cat("WARNINGS:", paste(substr(ws, 1, 200), collapse = " || "), "\n")
  r
}
set.seed(20261206)
n <- 300
x <- rnorm(n)
mu <- plogis(0.2 + 0.5 * x)
z <- rbeta(n, mu * 5, (1 - mu) * 5)
dx <- data.frame(x = x, y = pmin(pmax(1.4 * z - 0.2, 0), 1))
cat("xbeta data: zeros", sum(dx$y == 0), "ones", sum(dx$y == 1), "\n")
fx <- try_w(frm(bf(y ~ x), family = xbeta(), data = dx))
if (!is.null(fx)) {
  r <- try_w(residuals(fx, type = "osa"))
  if (!is.null(r)) {
    r <- as.numeric(r)
    dp <- frmtmb:::eval_dpars(fx)[[1L]]
    F <- betareg::pxbeta(dx$y, dp$mu, dp$phi, dp$kappa)
    Fm <- betareg::pxbeta(dx$y - 1e-12, dp$mu, dp$phi, dp$kappa)
    Fm[dx$y == 0] <- 0
    inner <- dx$y > 0 & dx$y < 1
    cat("osa interior: max |r - qnorm(F)|", signif(max(abs(r[inner] - qnorm(F[inner]))), 4), "\n")
    for (e in c(0, 1)) {
      i <- dx$y == e
      lo <- qnorm(Fm[i]); hi <- qnorm(F[i])
      if (e == 1) { lo <- qnorm(pmin(F[i], betareg::pxbeta(1 - 1e-12, dp$mu[i], dp$phi[i], dp$kappa[i]))); hi <- Inf }
      cat(sprintf("osa at y = %d: %d rows, inside own step %d, values %s\n", e, sum(i),
                  sum(r[i] >= lo - 1e-8 & r[i] <= hi + 1e-8),
                  paste(signif(head(r[i], 4), 4), collapse = " ")))
    }
  }
}
set.seed(20261207)
zo <- rbinom(n, 1, 0.2)
co <- rbinom(n, 1, 0.4)
yb <- rbeta(n, mu * 6, (1 - mu) * 6)
dz <- data.frame(x = x, y = ifelse(zo == 1, co, yb))
fz <- try_w(frm(bf(y ~ x), family = zero_one_inflated_beta(), data = dz))
if (!is.null(fz)) {
  r <- try_w(residuals(fz, type = "osa"))
  if (!is.null(r)) {
    r <- as.numeric(r)
    dp <- frmtmb:::eval_dpars(fz)[[1L]]
    a <- dp$mu * dp$phi; b <- (1 - dp$mu) * dp$phi
    F <- dp$zoi * (1 - dp$coi) + (1 - dp$zoi) * pbeta(dz$y, a, b)
    F[dz$y == 1] <- 1
    Fm <- ifelse(dz$y == 0, 0, ifelse(dz$y == 1, 1 - dp$zoi * dp$coi, F))
    inner <- dz$y > 0 & dz$y < 1
    cat("zoib osa interior: max |r - qnorm(F)|", signif(max(abs(r[inner] - qnorm(F[inner]))), 4), "\n")
    for (e in c(0, 1)) {
      i <- dz$y == e
      lo <- qnorm(Fm[i]); hi <- qnorm(F[i])
      cat(sprintf("zoib osa at y = %d: %d rows, inside own step %d, NA %d, values %s\n", e, sum(i),
                  sum(r[i] >= lo - 1e-8 & r[i] <= hi + 1e-8, na.rm = TRUE), sum(is.na(r[i])),
                  paste(signif(head(r[i], 4), 4), collapse = " ")))
    }
  }
}
cat("\n== mixture(zero_one_inflated_beta(), Beta()) with cens()\n")
dm <- data.frame(y = c(dz$y[dz$y > 0 & dz$y < 1][1:100]),
                 cc = sample(c("none", "right"), 100, TRUE, c(0.8, 0.2)))
invisible(try_w(frm(bf(y | cens(cc) ~ 1), family = mixture(zero_one_inflated_beta(), Beta()),
                    data = dm, dry_run = "frame")))

cat("\n== mixture(xbeta(), Beta()) with interval censoring\n")
set.seed(41)
nn <- 300
k <- runif(nn) < 0.5
y <- ifelse(k, rbeta(nn, 5, 15), rbeta(nn, 15, 5))
cc <- sample(c("none", "interval", "left"), nn, TRUE, c(0.7, 0.2, 0.1))
y2 <- ifelse(cc == "interval", pmin(y + 0.1, 0.999), NA)
di <- data.frame(y = y, y2 = y2, cc = cc)
fi <- try_w(frm(bf(y | cens(cc, y2) ~ 1, kappa1 = 0.05),
                family = mixture(xbeta(), Beta()), data = di))
if (!is.null(fi)) {
  dp <- frmtmb:::eval_dpars(fi)[[1L]]
  th <- if (!is.null(dp$theta1)) plogis(dp$theta1) else NA
  a2 <- dp$mu2 * dp$phi2; b2 <- (1 - dp$mu2) * dp$phi2
  y2f <- ifelse(is.na(y2), 0.5, y2); P1 <- function(q) betareg::pxbeta(q, dp$mu1, dp$phi1, 0.05)
  P2 <- function(q) pbeta(q, a2, b2)
  lik <- ifelse(cc == "none",
                th * betareg::dxbeta(y, dp$mu1, dp$phi1, 0.05) + (1 - th) * dbeta(y, a2, b2),
         ifelse(cc == "left", th * P1(y) + (1 - th) * P2(y),
                th * (P1(y2f) - P1(y)) + (1 - th) * (P2(y2f) - P2(y))))
  ll <- sum(log(lik))
  cat(sprintf("interval-censored mixture: logLik %.10f, reference %.10f, rel %.3g\n",
              as.numeric(logLik(fi)), ll, abs(as.numeric(logLik(fi)) - ll) / abs(ll)))
}
cat("\n== mixture(xbeta(), Beta()) truncated\n")
dt <- data.frame(y = y[y > 0.05 & y < 0.95])
ft <- try_w(frm(bf(y | trunc(lb = 0.05, ub = 0.95) ~ 1, kappa1 = 0.05),
                family = mixture(xbeta(), Beta()), data = dt))
if (!is.null(ft)) {
  dp <- frmtmb:::eval_dpars(ft)[[1L]]
  th <- plogis(dp$theta1)
  a2 <- dp$mu2 * dp$phi2; b2 <- (1 - dp$mu2) * dp$phi2
  P <- function(q) th * betareg::pxbeta(q, dp$mu1, dp$phi1, 0.05) + (1 - th) * pbeta(q, a2, b2)
  dens <- th * betareg::dxbeta(dt$y, dp$mu1, dp$phi1, 0.05) + (1 - th) * dbeta(dt$y, a2, b2)
  ll <- sum(log(dens) - log(P(0.95) - P(0.05)))
  cat(sprintf("truncated mixture: logLik %.10f, reference %.10f, rel %.3g\n",
              as.numeric(logLik(ft)), ll, abs(as.numeric(logLik(ft)) - ll) / abs(ll)))
  s <- try_w(frm_simulate(ft, nsim = 1, seed = 3))
  if (!is.null(s)) cat("simulate in window:", all(unlist(s) >= 0.05 & unlist(s) <= 0.95), "\n")
}
cat("DONE\n")
