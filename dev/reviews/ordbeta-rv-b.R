# Review of lane ordbeta, probe B: censored/truncated mixtures with an
# ordbeta component against a direct computation; the no-0/no-1 warning
# under weights, subset, designs without an intercept, mixtures and
# predict; newdata outputs with 0/1 rows.
# Output: dev/reviews/ordbeta-rv-out/b.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
show_w <- function(expr) {
  ws <- character(0)
  val <- withCallingHandlers(tryCatch(expr, error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n"); NULL }),
    warning = function(w) { ws <<- c(ws, conditionMessage(w));
      invokeRestart("muffleWarning") })
  if (length(ws)) cat("  WARN:", substr(ws, 1, 200), sep = "\n    ") else
    cat("  no warning\n")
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
set.seed(11)
n <- 400
d <- gen(11, n)
# a second component: gaussian around 0.5, clipped into (0, 1)
z <- rbinom(n, 1, 0.35) == 1
d$y[z] <- pmin(pmax(rnorm(sum(z), 0.55, 0.12), 0.01), 0.99)
d$cen <- sample(c("none", "left", "right", "interval"), n, TRUE,
                prob = c(0.6, 0.15, 0.15, 0.1))
d$y2 <- d$y
iv <- d$cen == "interval"
d$y2[iv] <- pmin(d$y[iv] + 0.2, 1)
cat("rows at 0:", sum(d$y == 0), " at 1:", sum(d$y == 1), "; cens", table(d$cen), "\n")
fc <- show_w(frm(bf(y | cens(cen, y2) ~ x), family = mixture(ordbeta, gaussian),
                 data = d))
if (!is.null(fc)) {
  dp <- eval_dpars(fc)[[1L]]
  print(names(dp))
  w1 <- plogis(dp$theta1); w2 <- 1 - w1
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
  # thetas
  cat("theta1 (weight of ordbeta):", round(w1[1], 4), "\n")
  # left-censored rows at y = 0 and right-censored at 1
  dd <- d[1:6, ]; dd$y <- c(0, 0, 1, 1, 0, 0.5); dd$y2 <- c(0, 0, 1, 1, 0.5, 1)
  dd$cen <- c("left", "right", "left", "right", "interval", "interval")
  ln <- tryCatch(log_lik(fc, newdata = dd), error = function(e) {
    cat("  log_lik newdata error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(ln)) {
    dp2 <- eval_dpars(fc, newdata = dd)[[1L]]
    w1n <- plogis(dp2$theta1)
    F2 <- function(q) w1n * ob_F(q, dp2$mu1, dp2$phi1, dp2$xi1, dp2$kappa1) +
      (1 - w1n) * pnorm(q, dp2$mu2, dp2$sigma2)
    ex <- c(log(F2(0))[1], log(1 - F2(0))[2], log(F2(1))[3], log(1 - F2(1))[4],
            log(F2(0.5) - F2(0))[5], log(F2(1) - F2(0.5))[6])
    print(rbind(frmtmb = as.numeric(ln), direct = ex))
  }
}

cat("\n== 2. mixture(ordbeta, gaussian), trunc(lb = 0, ub = 1) ==\n")
ft <- show_w(frm(bf(y | trunc(lb = 0, ub = 1) ~ x),
                 family = mixture(ordbeta, gaussian), data = d))
if (!is.null(ft)) {
  dp <- eval_dpars(ft)[[1L]]
  w1 <- plogis(dp$theta1); w2 <- 1 - w1
  f <- function(y) w1 * ob_d(y, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * dnorm(y, dp$mu2, dp$sigma2)
  F <- function(q) w1 * ob_F(q, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * pnorm(q, dp$mu2, dp$sigma2)
  # A: whole-mixture normalization by F(ub) - F(lb), the continuous rule
  llA <- sum(log(f(d$y)) - log(F(1) - F(0)))
  # B: per-component normalization (brms's rule for mixtures)
  Fo <- function(q) ob_F(q, dp$mu1, dp$phi1, dp$xi1, dp$kappa1)
  fB <- w1 * ob_d(d$y, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) / (Fo(1) - Fo(0)) +
    w2 * dnorm(d$y, dp$mu2, dp$sigma2) / (pnorm(1, dp$mu2, dp$sigma2) -
                                          pnorm(0, dp$mu2, dp$sigma2))
  llB <- sum(log(fB))
  # C: proper: the atom at lb belongs to [lb, ub], normalizer F(ub) - F(lb-)
  llC <- sum(log(f(d$y)) - log(F(1) - 0 * F(0) - (w2 * pnorm(0, dp$mu2, dp$sigma2))))
  cat(sprintf("logLik frmtmb %.8f; A (mixture, F(1)-F(0)) %.8f; B (per comp) %.8f; C (F(1)-F(0-)) %.8f\n",
              as.numeric(logLik(ft)), llA, llB, llC))
  # total probability of the model's truncated law on [0, 1], row 1
  i <- 1
  fi <- function(y) w1[i] * ob_d(y, dp$mu1[i], dp$phi1, dp$xi1, dp$kappa1) +
    w2[i] * dnorm(y, dp$mu2, dp$sigma2)
  inner <- integrate(function(y) sapply(y, fi), 0, 1, rel.tol = 1e-10)$value
  atoms <- fi(0) + fi(1) - 0 # atoms: ordbeta part only at 0 and 1
  atoms <- w1[i] * (ob_d(0, dp$mu1[i], dp$phi1, dp$xi1, dp$kappa1) +
                    ob_d(1, dp$mu1[i], dp$phi1, dp$xi1, dp$kappa1))
  Fi <- function(q) w1[i] * ob_F(q, dp$mu1[i], dp$phi1, dp$xi1, dp$kappa1) +
    w2[i] * pnorm(q, dp$mu2, dp$sigma2)
  cat(sprintf("row 1: total mass of the law frmtmb normalizes, (integral + atoms) / (F(1) - F(0)) = %.6f\n",
              (inner + atoms) / (Fi(1) - Fi(0))))
  cat("rows at 0:", sum(d$y == 0), "\n")
  # The same through simulate(): does simulate() honor trunc?
  s <- tryCatch(simulate(ft, nsim = 1, seed = 3)[[1]], error = function(e) {
    cat("  simulate error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(s)) cat("simulate: share 0", mean(s == 0), " share 1", mean(s == 1),
                       " range", range(s), "\n")
}
# same with lb = 0 only on gaussian-only data at 0? Proper case: lb below 0
ft2 <- show_w(frm(bf(y | trunc(lb = -0.5, ub = 1) ~ x),
                  family = mixture(ordbeta, gaussian), data = d))
if (!is.null(ft2)) {
  dp <- eval_dpars(ft2)[[1L]]
  w1 <- plogis(dp$theta1); w2 <- 1 - w1
  f <- function(y) w1 * ob_d(y, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * dnorm(y, dp$mu2, dp$sigma2)
  F <- function(q) w1 * ob_F(q, dp$mu1, dp$phi1, dp$xi1, dp$kappa1) +
    w2 * pnorm(q, dp$mu2, dp$sigma2)
  cat(sprintf("lb=-0.5: logLik frmtmb %.8f; whole-mixture %.8f\n",
              as.numeric(logLik(ft2)), sum(log(f(d$y)) - log(F(1) - F(-0.5)))))
}
cat("frm_compat trunc x zero_one_inflated_beta:\n")
print(frm_compat("trunc()", "zero_one_inflated_beta")[, c("feature_a", "feature_b", "status")])
print(frm_compat("trunc()", "mixture")[, c("feature_a", "feature_b", "status")])

cat("\n== 3. the no-0 / no-1 warning ==\n")
d3 <- gen(21, 300)
cat("rows at 0:", sum(d3$y == 0), " at 1:", sum(d3$y == 1), "\n")
cat("3a weight 0 on every row at 1:\n")
d3$w <- ifelse(d3$y == 1, 0, 1)
f3a <- show_w(frm(bf(y | weights(w) ~ x), family = ordbeta(), data = d3))
if (!is.null(f3a)) print(summary(f3a)$spec_pars[c("xi", "kappa"), 1:2])
cat("3b subset() excludes every row at 1 (with a second response):\n")
d3$s <- d3$y < 1
d3$z <- d3$x + rnorm(300)
f3b <- show_w(frm(bf(y | subset(s) ~ x, family = ordbeta()) + bf(z ~ x), data = d3))
if (!is.null(f3b)) print(summary(f3b)$spec_pars[grepl("xi|kappa", rownames(summary(f3b)$spec_pars)), 1:2])
cat("3c no 1, kappa ~ 0 + g (factor, no intercept column):\n")
no1 <- d3; no1$y[no1$y == 1] <- 0.99
f3c <- show_w(frm(bf(y ~ x, kappa ~ 0 + g), family = ordbeta(), data = no1))
if (!is.null(f3c)) print(fixef(f3c)[grepl("kappa", rownames(fixef(f3c))), 1:2])
cat("3d no 1, kappa ~ 0 + xp with xp > 0:\n")
no1$xp <- exp(no1$x)
f3d <- show_w(frm(bf(y ~ x, kappa ~ 0 + xp), family = ordbeta(), data = no1))
if (!is.null(f3d)) print(fixef(f3d)[grepl("kappa", rownames(fixef(f3d))), 1:2])
cat("3e no 1, mixture(ordbeta, ordbeta):\n")
f3e <- show_w(frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = no1))
if (!is.null(f3e)) print(summary(f3e)$spec_pars[grepl("kappa", rownames(summary(f3e)$spec_pars)), 1:2])
cat("3f both ends present, kappa ~ 0 + g (no false positive expected):\n")
f3f <- show_w(frm(bf(y ~ x, kappa ~ 0 + g), family = ordbeta(), data = d3[, 1:3]))
cat("3g no 1, kappa ~ 1 + (1 | g):\n")
f3g <- show_w(frm(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = no1))
cat("3h predict on newdata with no 1 from a good fit (no warning expected):\n")
fgood <- frm(bf(y ~ x), family = ordbeta(), data = d3[, 1:3])
show_w(predict(fgood, newdata = no1[1:20, ]))
show_w(fitted(fgood, newdata = no1[1:20, ]))
cat("3i no 0, link_xi = log1p:\n")
no0 <- d3[, 1:3]; no0$y[no0$y == 0] <- 0.01
f3i <- show_w(frm(bf(y ~ x), family = ordbeta(link_xi = "log1p"), data = no0))
if (!is.null(f3i)) print(summary(f3i)$spec_pars[c("xi", "kappa"), 1:2])
cat("3j no 1, kappa link identity:\n")
f3j <- show_w(frm(bf(y ~ x), family = ordbeta(link_kappa = "identity"), data = no1[, 1:3]))
if (!is.null(f3j)) print(summary(f3j)$spec_pars[c("xi", "kappa"), 1:2])

cat("\n== 4. newdata outputs with 0/1 rows ==\n")
nd <- data.frame(y = c(0, 1, 0.5, 1 - 1e-16, 1e-300, 0, 1), x = c(-2, 2, 0, 1, -1, 3, -3),
                 g = factor(1))
dpn <- eval_dpars(fgood, newdata = nd)[[1L]]
ll <- log_lik(fgood, newdata = nd)
ex <- log(ob_d(nd$y, dpn$mu, dpn$phi, dpn$xi, dpn$kappa))
print(rbind(log_lik = as.numeric(ll), direct = ex), digits = 10)
pr <- predict(fgood, newdata = nd)
print(head(pr, 7))
ft_ <- fitted(fgood, newdata = nd)
m <- qlogis(dpn$mu)
ep <- (plogis(dpn$xi + dpn$kappa - m) - plogis(dpn$xi - m)) * dpn$mu + 1 - plogis(dpn$xi + dpn$kappa - m)
cat("fitted vs epred formula max rel:", max(abs(ft_[, "Estimate"] - ep) / ep), "\n")
for (ty in c("response", "pearson")) {
  r <- tryCatch(residuals(fgood, newdata = nd, type = ty), error = function(e) conditionMessage(e))
  cat("residuals", ty, ":\n"); print(r)
}
s <- simulate(fgood, nsim = 200, seed = 5)
sv <- unlist(s)
cat("simulate: share 0", mean(sv == 0), " share 1", mean(sv == 1),
    " NaN", sum(is.na(sv)), "\n")
dpa <- eval_dpars(fgood)[[1L]]
ma <- qlogis(dpa$mu)
cat("model P0 mean", mean(plogis(dpa$xi - ma)), " P1 mean", mean(1 - plogis(dpa$xi + dpa$kappa - ma)), "\n")
cat("DONE\n")
