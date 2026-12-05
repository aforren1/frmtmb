# Reviewer probe (lane ppout): correctness edges of predict(output = ).
# Seed 20261203 for data. Lane library first.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib: frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| brms",
    as.character(packageVersion("brms")), dirname(find.package("brms")), "\n")
est <- function(fit, ...) {
  predict(fit, summary = FALSE, ndraws = 1, propagate_error = FALSE, ...)
}
tryv <- function(expr) tryCatch(expr, error = function(e) {
  cat("  ERROR:", conditionMessage(e), "\n"); NULL })

set.seed(20261203)
n <- 200
d <- data.frame(x = runif(n, -1, 1), tr = sample(5:12, n, TRUE))
d$yp <- rpois(n, exp(1 + d$x))
d$yb <- rbinom(n, d$tr, plogis(d$x))
d$yn <- rnbinom(n, mu = exp(1 + d$x), size = 2)

cat("\n== 1. discrete quantile round trip: quantile(probability(k)) == k\n")
fp <- frm(bf(yp ~ x), family = poisson(), data = d)
lam <- exp(as.numeric(frm_linpred(fp, type = "link")))
for (k in c(0, 1, 2, 3, 5, 8)) {
  P <- as.numeric(est(fp, output = "probability", q = k))
  Q <- as.numeric(est(fp, output = "quantile", p = P))
  Qr <- qpois(P, lam)
  Pr <- ppois(k, lam)
  cat(sprintf("  poisson k=%d: frmtmb Q!=k on %d of %d rows; qpois(P)!=k on %d; P vs ppois maxrel %.2e\n",
              k, sum(Q != k), n, sum(Qr != k), max(abs(P - Pr) / Pr)))
  # p exactly ppois(k) (what a user would pass)
  Q2 <- as.numeric(est(fp, output = "quantile", p = Pr))
  cat(sprintf("     p = ppois(k, lam): frmtmb Q!=k on %d rows (qpois gives k on %d)\n",
              sum(Q2 != k), sum(qpois(Pr, lam) == k)))
}
fb <- frm(bf(yb | trials(tr) ~ x), family = binomial(), data = d)
pb <- plogis(as.numeric(frm_linpred(fb, type = "link")))
for (k in c(0, 2, 4)) {
  Pr <- pbinom(k, d$tr, pb)
  Q2 <- as.numeric(est(fb, output = "quantile", p = Pr))
  cat(sprintf("  binomial k=%d p=pbinom(k): frmtmb Q!=k on %d; qbinom!=k on %d\n",
              k, sum(Q2 != k), sum(qbinom(Pr, d$tr, pb) != k)))
}
set.seed(1)
pr <- runif(n)
Qf <- as.numeric(est(fp, output = "quantile", p = pr))
cat(sprintf("  poisson random p: mismatches vs qpois %d of %d\n",
            sum(Qf != qpois(pr, lam)), n))
Qf <- as.numeric(est(fb, output = "quantile", p = pr))
cat(sprintf("  binomial random p: mismatches vs qbinom %d of %d\n",
            sum(Qf != qbinom(pr, d$tr, pb)), n))
cat("  binomial p=1:", unique(as.numeric(est(fb, output = "quantile", p = 1)) == d$tr), "\n")
cat("  binomial p=0:", unique(as.numeric(est(fb, output = "quantile", p = 0))), "\n")
cat("  poisson p=0, lower.tail=FALSE:",
    unique(as.numeric(est(fp, output = "quantile", p = 0, lower.tail = FALSE))), "\n")
cat("  poisson log.p p=-1e-20 (p ~ 1 - 1e-20):",
    head(as.numeric(est(fp, output = "quantile", p = -1e-20, log.p = TRUE))), " qpois:",
    head(qpois(-1e-20, lam, log.p = TRUE)), "\n")

cat("\n== 2. type of family objects: discrete PIT randomization\n")
fams <- list(poisson(), bernoulli(), binomial(), negbinomial(), geometric(),
             hurdle_poisson(), zero_inflated_poisson(), discrete_weibull(),
             brmsfamily("com_poisson"), beta_binomial(),
             mixture(poisson(), poisson()), mixture(gaussian(), gaussian()),
             hurdle_cumulative(), cumulative(), categorical(),
             zero_one_inflated_beta(), xbeta(), hurdle_gamma())
for (f in fams) {
  ff <- tryCatch(frmtmb:::as_frmtmb_family(f), error = function(e) NULL)
  if (is.null(ff)) { cat("  (could not convert", f$family, ")\n"); next }
  cat(sprintf("  %-32s type=%-12s cdf_log=%s cdf=%s\n", ff[["family"]],
              format(ff[["type"]] %||% "NULL"), !is.null(ff[["cdf_log"]]),
              !is.null(frmtmb:::fam_cdf_slot(ff))))
}

cat("\n== 3. mixture of two poissons: PIT and non-integer q\n")
set.seed(20261203)
dm <- data.frame(y = c(rpois(100, 2), rpois(100, 9)))
fm <- tryv(suppressWarnings(frm(bf(y ~ 1), family = mixture(poisson(), poisson()),
                                data = dm)))
if (!is.null(fm)) {
  F0 <- as.numeric(est(fm, output = "probability"))
  F1 <- as.numeric(est(fm, output = "probability", q = dm$y - 1))
  set.seed(4)
  pit <- as.numeric(est(fm, output = "pit"))
  cat(sprintf("  pit == F(y) exactly on %d of %d rows (randomized would be ~0)\n",
              sum(pit == F0), nrow(dm)))
  w <- (pit - F1) / (F0 - F1)
  cat("  w range:", range(w), "\n")
  a <- as.numeric(est(fm, output = "probability", q = 2.5))[1]
  b <- as.numeric(est(fm, output = "probability", q = 2))[1]
  cat(sprintf("  P(Y<=2.5)=%.15g P(Y<=2)=%.15g\n", a, b))
  dq <- as.numeric(est(fm, output = "density", q = 2.5))[1]
  cat(sprintf("  density at 2.5 = %g (a count has 0 mass there)\n", dq))
  qq <- as.numeric(est(fm, output = "quantile", p = 0.5))[1]
  cat(sprintf("  quantile at 0.5 = %.17g (integer? %s)\n", qq, qq == round(qq)))
}

cat("\n== 4. truncated poisson with a non-integer lb = 1.5, ub = 7\n")
set.seed(20261203)
y <- rpois(2000, exp(1.3)); y <- y[y >= 2 & y <= 7][1:80]
dt <- data.frame(x = runif(80, -1, 1), y = y)
ft <- tryv(frm(bf(y | trunc(lb = 1.5, ub = 7) ~ x), family = poisson(), data = dt))
if (!is.null(ft)) {
  lamt <- exp(as.numeric(frm_linpred(ft, type = "link")))
  Z <- ppois(7, lamt) - ppois(1, lamt)
  for (k in 1:8) {
    pr <- as.numeric(est(ft, output = "probability", q = k))
    de <- as.numeric(est(ft, output = "density", q = k))
    rp <- pmin(pmax((ppois(k, lamt) - ppois(1, lamt)) / Z, 0), 1)
    rd <- if (k < 2 || k > 7) 0 else dpois(k, lamt) / Z
    cat(sprintf("  k=%d prob maxabs %.2e dens maxabs %.2e\n", k,
                max(abs(pr - rp)), max(abs(de - rd))))
  }
  cat("  quantile p=0:", unique(as.numeric(est(ft, output = "quantile", p = 0))), "\n")
}

cat("\n== 5. brms 2.24.0 answers zero_one_inflated_beta and xbeta; frmtmb?\n")
set.seed(20261203)
nz <- 60
dz <- data.frame(x = runif(nz, -1, 1))
u <- runif(nz)
dz$y <- ifelse(u < 0.1, 0, ifelse(u < 0.2, 1, rbeta(nz, 3, 4)))
fz <- tryv(suppressWarnings(frm(bf(y ~ x), family = zero_one_inflated_beta(), data = dz)))
if (!is.null(fz)) {
  r <- tryCatch(est(fz, output = "probability"), error = function(e) conditionMessage(e))
  cat("  frmtmb zoib probability:", if (is.character(r)) r else "answered", "\n")
  r <- tryCatch(est(fz, output = "quantile", p = 0.5), error = function(e) conditionMessage(e))
  cat("  frmtmb zoib quantile:", if (is.character(r)) r else "answered", "\n")
  ep <- eval_dpars(fz)[[1L]]
  cat("  dpars:", names(ep), "\n")
  S <- 1L
  prep <- structure(list(ndraws = S, nobs = nz), class = "brmsprep")
  prep$dpars <- lapply(ep, function(v) matrix(rep_len(as.numeric(v), nz), S, nz))
  prep$family <- brms::brmsfamily("zero_one_inflated_beta")
  prep$family$fun <- prep$family$family
  prep$data <- list(Y = dz$y)
  ppb <- utils::getFromNamespace("posterior_predict.brmsprep", "brms")
  b1 <- tryCatch(ppb(prep, output = "probability"), error = function(e) conditionMessage(e))
  cat("  brms zoib probability:", if (is.character(b1)) b1 else
      sprintf("answered, range [%.3f, %.3f]", min(b1), max(b1)), "\n")
  b2 <- tryCatch(ppb(prep, output = "quantile", p = 0.5), error = function(e) conditionMessage(e))
  cat("  brms zoib quantile:", if (is.character(b2)) b2 else
      sprintf("answered, range [%.3f, %.3f]", min(b2), max(b2)), "\n")
  # brms's closed form at frmtmb's estimates
  mu <- as.numeric(ep$mu); phi <- as.numeric(ep$phi)
  zoi <- as.numeric(ep$zoi); coi <- as.numeric(ep$coi)
  ref <- brms::pzero_one_inflated_beta(dz$y, mu * phi, (1 - mu) * phi, zoi, coi)
  cat(sprintf("  brms closed form vs brms prep: maxabs %.2e\n", max(abs(ref - b1))))
}
cat("  betareg installed:", requireNamespace("betareg", quietly = TRUE), "\n")
cat("\ndone\n")
