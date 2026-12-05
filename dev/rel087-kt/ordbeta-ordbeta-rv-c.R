# Review of lane ordbeta, probe C: censored mixture with an ordbeta
# component against a direct computation; newdata outputs (ML and
# frmtmb.sample draws) with 0/1 rows.
# Output: dev/reviews/ordbeta-rv-out/c.txt
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    find.package("frmtmb.sample"), format(packageVersion("frmtmb.sample")),
    "brms", format(packageVersion("brms")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
show_w <- function(expr) {
  ws <- character(0)
  val <- withCallingHandlers(tryCatch(expr, error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n"); NULL }),
    warning = function(w) { ws <<- c(ws, conditionMessage(w));
      invokeRestart("muffleWarning") })
  if (length(ws)) cat("  WARN:", substr(ws, 1, 200), sep = "\n    ")
  invisible(val)
}
gen <- function(seed, n = 400, xi = -1.5, kappa = 3) {
  set.seed(seed)
  x <- rnorm(n)
  mu <- plogis(0.2 + 0.6 * x)
  m <- qlogis(mu)
  v <- runif(n)
  y <- ifelse(v < plogis(xi - m), 0, ifelse(v >= plogis(xi + kappa - m), 1,
              rbeta(n, mu * 6, (1 - mu) * 6)))
  data.frame(y = y, x = x, g = factor(rep(1:4, length.out = n)))
}
ob_d <- function(y, mu, phi, xi, kap) {
  m <- qlogis(mu)
  ifelse(y == 0, plogis(xi - m), ifelse(y == 1, 1 - plogis(xi + kap - m),
    (plogis(xi + kap - m) - plogis(xi - m)) * dbeta(y, mu * phi, (1 - mu) * phi)))
}
ob_F <- function(q, mu, phi, xi, kap) {
  m <- qlogis(mu)
  p0 <- plogis(xi - m); pc <- plogis(xi + kap - m) - p0
  ifelse(q < 0, 0, ifelse(q >= 1, 1, ifelse(q == 0, p0,
         p0 + pc * pbeta(q, mu * phi, (1 - mu) * phi))))
}

cat("\n== 1. mixture(ordbeta, gaussian), cens() ==\n")
n <- 400
d <- gen(11, n)
set.seed(12)
z <- rbinom(n, 1, 0.35) == 1
d$y[z] <- pmin(pmax(rnorm(sum(z), 0.55, 0.12), 0.01), 0.99)
d$cen <- sample(c("none", "left", "right", "interval"), n, TRUE,
                prob = c(0.6, 0.15, 0.15, 0.1))
d$cen[d$cen == "interval" & d$y >= 0.8] <- "none"
d$y2 <- d$y
iv <- d$cen == "interval"
d$y2[iv] <- d$y[iv] + 0.2
cat("rows at 0:", sum(d$y == 0), " at 1:", sum(d$y == 1), "; cens:\n")
print(table(d$cen, end = ifelse(d$y == 0, "0", ifelse(d$y == 1, "1", "in"))))
fc <- show_w(frm(bf(y | cens(cen, y2) ~ x), family = mixture(ordbeta, gaussian),
                 data = d))
if (!is.null(fc)) {
  dp <- eval_dpars(fc)[[1L]]
  cat("dpars:", names(dp), "\n")
  w1 <- if (!is.null(dp$theta1)) plogis(dp$theta1) else 1 - plogis(dp$theta2)
  w2 <- 1 - w1
  f <- function(y) w1 * ob_d(y, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * dnorm(y, dp$mu2, dp$sigma2)
  F <- function(q) w1 * ob_F(q, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * pnorm(q, dp$mu2, dp$sigma2)
  ll <- ifelse(d$cen == "none", log(f(d$y)),
        ifelse(d$cen == "left", log(F(d$y)),
        ifelse(d$cen == "right", log(1 - F(d$y)), log(F(d$y2) - F(d$y)))))
  cat(sprintf("logLik frmtmb %.10f direct %.10f rel %.3g\n",
              as.numeric(logLik(fc)), sum(ll),
              abs(as.numeric(logLik(fc)) - sum(ll)) / abs(sum(ll))))
  cat("weight of ordbeta:", round(w1[1], 4), "; estimates:\n")
  print(round(fixef(fc)[, 1:2], 4))
  print(round(summary(fc)$spec_pars[, 1:2], 4))
  # Same model with brms's convention cross-check: rows with cens at 0 or 1
  cat("left-censored rows at 0:", sum(d$cen == "left" & d$y == 0),
      "; right-censored rows at 1:", sum(d$cen == "right" & d$y == 1), "\n")
  ii <- which(d$cen == "right" & d$y == 1)
  if (length(ii)) cat("right-censored at 1: model P(Y > 1) =", (1 - F(1))[ii[1]],
                      "(ordbeta atom at 1 not counted)\n")
}

cat("\n== 2. ML outputs on newdata with 0/1 rows ==\n")
d3 <- gen(21, 300)
fgood <- frm(bf(y ~ x, phi ~ x), family = ordbeta(), data = d3)
nd <- data.frame(y = c(0, 1, 0.5, 1 - 2^-53, 1e-300, 0, 1),
                 x = c(-2, 2, 0, 1, -1, 3, -3))
fdp <- function(dp) as.numeric(fitted(fgood, newdata = nd, dpar = dp)[, "Estimate"])
mu <- fdp("mu"); phi <- fdp("phi"); xi <- fdp("xi"); kap <- fdp("kappa")
print(round(cbind(mu, phi, xi, kap), 5))
m <- qlogis(mu)
ep <- (plogis(xi + kap - m) - plogis(xi - m)) * mu + 1 - plogis(xi + kap - m)
ft_ <- fitted(fgood, newdata = nd)
cat("fitted vs epred formula max rel:", max(abs(ft_[, "Estimate"] - ep) / ep), "\n")
pr <- predict(fgood, newdata = nd)
print(pr)
for (ty in c("response", "pearson")) {
  r <- tryCatch(residuals(fgood, newdata = nd, type = ty),
                error = function(e) conditionMessage(e))
  cat("residuals", ty, ":\n"); print(r)
}
ex_resp <- nd$y - ep
cat("response residual vs y - epred, max abs diff:",
    tryCatch(max(abs(residuals(fgood, newdata = nd, type = "response")[, 1] - ex_resp)),
             error = function(e) NA), "\n")
s <- simulate(fgood, nsim = 400, seed = 5)
sv <- as.matrix(s)
dpa <- eval_dpars(fgood)[[1L]]
ma <- qlogis(dpa$mu)
p0 <- plogis(dpa$xi - ma); p1 <- 1 - plogis(dpa$xi + dpa$kappa - ma)
cat(sprintf("simulate 400 x %d: share 0 %.4f (model %.4f), share 1 %.4f (model %.4f), NA %d\n",
            nrow(sv), mean(sv == 0), mean(p0), mean(sv == 1), mean(p1), sum(is.na(sv))))
cat("mean of draws vs mean fitted:", mean(sv), mean(fitted(fgood)[, "Estimate"]), "\n")

cat("\n== 3. frmtmb.sample draws ==\n")
ds <- show_w(frm_sample(fgood, chains = 1, iter = 400, refresh = 0, seed = 3))
if (!is.null(ds)) {
  print(colnames(as.matrix(ds))[1:12])
  ll <- tryCatch(log_lik(ds, newdata = nd), error = function(e) {
    cat("log_lik error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(ll)) {
    # recompute from the draws' dpars
    mu_d <- tryCatch(posterior_epred(ds, newdata = nd, dpar = "mu"), error = function(e) NULL)
    phi_d <- tryCatch(posterior_epred(ds, newdata = nd, dpar = "phi"), error = function(e) NULL)
    xi_d <- tryCatch(posterior_epred(ds, newdata = nd, dpar = "xi"), error = function(e) NULL)
    ka_d <- tryCatch(posterior_epred(ds, newdata = nd, dpar = "kappa"), error = function(e) NULL)
    if (!is.null(mu_d) && !is.null(xi_d) && !is.null(ka_d) && !is.null(phi_d)) {
      Y <- matrix(nd$y, nrow(mu_d), ncol(mu_d), byrow = TRUE)
      ex <- log(ob_d(Y, mu_d, phi_d, xi_d, ka_d))
      cat("log_lik draws x newdata", dim(ll), "; max |diff| vs direct",
          max(abs(ll - ex)), "; nonfinite", sum(!is.finite(ll)), "\n")
      ep_d <- posterior_epred(ds, newdata = nd)
      mm <- qlogis(mu_d)
      epx <- (plogis(xi_d + ka_d - mm) - plogis(xi_d - mm)) * mu_d + 1 - plogis(xi_d + ka_d - mm)
      cat("posterior_epred vs formula max rel:", max(abs(ep_d - epx) / epx), "\n")
    } else cat("dpar draws not available\n")
  }
  pp <- tryCatch(posterior_predict(ds, newdata = nd), error = function(e) {
    cat("posterior_predict error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(pp)) cat("posterior_predict: share 0", mean(pp == 0), " share 1", mean(pp == 1),
                        " range", range(pp), "\n")
  for (o in c("probability", "pit", "density", "quantile")) {
    r <- tryCatch(posterior_predict(ds, newdata = nd, output = o),
                  error = function(e) paste("error:", conditionMessage(e)))
    cat("posterior_predict(output =", o, "):",
        if (is.character(r)) substr(r, 1, 150) else paste(dim(r), collapse = "x"), "\n")
  }
}
cat("DONE\n")
