# Reviewer short check (lane ppout, fix round 1).
# Usage: Rscript ppout-rv-short.R <arm> [merged-lib]
#   arm "lane": the lane library; "merged": core merged with lane trunc's
#   R files in <merged-lib>, then the lane library.
# Seeds: 20261203 for data, 11 for uniforms.
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "lane"
.libPaths(c(if (arm == "merged") a[2],
            "C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "| brms",
    as.character(packageVersion("brms")), dirname(find.package("brms")),
    "| trunc slots:", exists("gumbel_tails_log", asNamespace("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
est <- function(fit, ...) {
  predict(fit, summary = FALSE, ndraws = 1, propagate_error = FALSE, ...)
}
lse <- function(v) { m <- max(v); if (!is.finite(m)) m else m + log(sum(exp(v - m))) }
B <- 4096

## ---- 1. far tails: R's p functions, the family slots, a reference -----
cat("\n== 1. far tails, log scale: rel error = |l - ref| / |ref|\n")
mk <- function(f) ns$as_frmtmb_family(f)
cases <- list(
  gaussian = list(f = gaussian(), dp = list(mu = 0.3, sigma = 1.7),
    ref = function(x) { z <- (mpfr(x, B) - 0.3) / 1.7
      c(lF = asNumeric(log(pnorm(z))), lS = asNumeric(log(pnorm(-z)))) }),
  student = list(f = student(), dp = list(mu = 0.3, sigma = 1.7, nu = 4),
    ref = function(x) { t <- (mpfr(x, B) - 0.3) / 1.7
      # nu = 4 in closed form: F(t) = 1/2 + 3/8 u (1 - u^2 / 12),
      # u = t / sqrt(1 + t^2 / 4); tl is the tail beyond |t|
      at <- abs(t); u <- at / sqrt(1 + at^2 / 4)
      tl <- 0.5 - 3 / 8 * u * (1 - u^2 / 12)
      if (t > 0) c(lF = asNumeric(log(1 - tl)), lS = asNumeric(log(tl))) else
        c(lF = asNumeric(log(tl)), lS = asNumeric(log(1 - tl))) }),
  lognormal = list(f = lognormal(), dp = list(mu = 0.5, sigma = 0.6),
    ref = function(x) { z <- (log(mpfr(x, B)) - 0.5) / 0.6
      c(lF = asNumeric(log(pnorm(z))), lS = asNumeric(log(pnorm(-z)))) }),
  Gamma = list(f = Gamma(link = "log"), dp = list(mu = 2, shape = 3),
    ref = function(x) { Q <- igamma(mpfr(3, B), mpfr(x, B) * 3 / 2) / gamma(mpfr(3, B))
      c(lF = asNumeric(log(1 - Q)), lS = asNumeric(log(Q))) }),
  exponential = list(f = exponential(), dp = list(mu = 2),
    ref = function(x) { z <- mpfr(x, B) / 2
      c(lF = asNumeric(log(-expm1(-z))), lS = asNumeric(-z)) }),
  weibull = list(f = weibull(), dp = list(mu = 2, shape = 1.5),
    ref = function(x) { sc <- mpfr(2, B) / gamma(1 + 1 / mpfr(1.5, B))
      z <- (mpfr(x, B) / sc)^mpfr(1.5, B)
      c(lF = asNumeric(log(-expm1(-z))), lS = asNumeric(-z)) }),
  beta = list(f = Beta(), dp = list(mu = 0.3, phi = 10),
    ref = function(x) { Fx <- pbetaI(mpfr(x, B), 3, 7, precBits = B)
      c(lF = asNumeric(log(Fx)), lS = asNumeric(log(1 - Fx))) })
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  fam <- mk(cs$f)
  fast <- ns$pp_fast(fam, cs$dp, list(), 1L)
  cat(sprintf("-- %s (family slot name '%s', fast path: %s, cdf_log slot: %s)\n",
              nm, fam[["family"]], !is.null(fast), !is.null(fam[["cdf_log"]])))
  if (is.null(fast)) next
  xs <- c(fast$quant(log(1e-300), TRUE, TRUE), fast$quant(log(1e-16), TRUE, TRUE),
          fast$quant(log(1e-16), FALSE, TRUE), fast$quant(log(1e-300), FALSE, TRUE))
  lab <- c("F=1e-300", "F=1e-16", "S=1e-16", "S=1e-300")
  for (i in seq_along(xs)) {
    x <- xs[i]
    if (!is.finite(x)) { cat(sprintf("   %-9s x not finite (%g)\n", lab[i], x)); next }
    r <- cs$ref(x)
    fp <- fast$pair(x)
    sp <- tryCatch(ns$pp_pair(fam, x, cs$dp, list(), NULL, 1L),
                   error = function(e) list(lF = NA, lS = NA))
    re <- function(v, rf) abs(v - rf) / max(abs(rf), 1e-300)
    cat(sprintf("   %-9s x=%-12.6g ref lF=%-11.5g lS=%-11.5g | R: lF %.1e lS %.1e | slot: lF %.1e lS %.1e\n",
                lab[i], x, r[["lF"]], r[["lS"]], re(fp$lF, r[["lF"]]),
                re(fp$lS, r[["lS"]]), re(sp$lF, r[["lF"]]), re(sp$lS, r[["lS"]])))
  }
  # quantiles: R's q function against a bisection on the slot's tail,
  # each scored by the reference tail at the answer
  for (lt in c(TRUE, FALSE)) for (pl in c(log(1e-300), log(1e-16))) {
    xR <- fast$quant(pl, lt, TRUE)
    if (!is.finite(xR)) { cat(sprintf("   quantile %s log p=%.1f: R gives %g\n",
                                      if (lt) "lower" else "upper", pl, xR)); next }
    tl <- function(x) {
      s <- ns$pp_pair(fam, x, cs$dp, list(), NULL, 1L)
      if (lt) s$lF else s$lS
    }
    lo <- if (xR > 0) xR / 2 else xR - max(1, abs(xR))
    hi <- if (xR > 0) min(xR * 2, if (nm == "beta") 1 else Inf) else xR + max(1, abs(xR))
    if (nm == "beta" && xR > 0.5) { lo <- 0.5; hi <- 1 }
    ok <- TRUE
    for (k in 1:400) {
      mid <- if (lo > 0 && hi > 2 * lo) sqrt(lo) * sqrt(hi) else lo + (hi - lo) / 2
      if (mid <= lo || mid >= hi) break
      v <- tl(mid)
      if (is.na(v)) { ok <- FALSE; break }
      if ((lt && v >= pl) || (!lt && v <= pl)) hi <- mid else lo <- mid
    }
    xS <- if (ok) hi else NA
    sc <- function(x) { if (is.na(x)) return(NA); r <- cs$ref(x)
      abs((if (lt) r[["lF"]] else r[["lS"]]) - pl) / abs(pl) }
    cat(sprintf("   quantile %s log p=%-8.2f R x=%-12.6g err %.1e | slot bisection x=%-12.6g err %.1e\n",
                if (lt) "lower" else "upper", pl, xR, sc(xR), xS, sc(xS)))
  }
}

## counts: reference by sums of R's log masses
cat("\n-- counts (reference: log-sum of the log masses)\n")
cnt <- list(
  poisson3 = list(f = poisson(), dp = list(mu = 3), av = list(),
    lm = function(k) dpois(k, 3, log = TRUE), qs = c(0, 5, 30, 100, 200), top = 5000),
  poisson1000 = list(f = poisson(), dp = list(mu = 1000), av = list(),
    lm = function(k) dpois(k, 1000, log = TRUE), qs = c(300, 500, 700, 1300, 2000), top = 20000),
  negbinomial = list(f = negbinomial(), dp = list(mu = 3, shape = 2), av = list(),
    lm = function(k) dnbinom(k, size = 2, mu = 3, log = TRUE), qs = c(0, 10, 100, 400, 1000), top = 50000),
  geometric = list(f = geometric(), dp = list(mu = 3), av = list(),
    lm = function(k) dnbinom(k, size = 1, mu = 3, log = TRUE), qs = c(0, 10, 100, 400, 2000), top = 100000),
  binomial = list(f = binomial(), dp = list(mu = 0.3), av = list(trials = 2000),
    lm = function(k) dbinom(k, 2000, 0.3, log = TRUE), qs = c(10, 200, 500, 900, 1500), top = 2000)
)
for (nm in names(cnt)) {
  cs <- cnt[[nm]]
  fam <- mk(cs$f)
  fast <- ns$pp_fast(fam, cs$dp, cs$av, 1L)
  cat(sprintf("   %s: fast path %s\n", nm, !is.null(fast)))
  for (q in cs$qs) {
    rF <- lse(cs$lm(0:q))
    rS <- if (q >= cs$top) -Inf else lse(cs$lm((q + 1):cs$top))
    fp <- fast$pair(q)
    sp <- ns$pp_pair(fam, q, cs$dp, cs$av, NULL, 1L)
    re <- function(v, rf) if (rf == -Inf) (if (v == -Inf) 0 else Inf) else abs(v - rf) / max(abs(rf), 1e-300)
    cat(sprintf("     q=%-5d ref lF=%-11.5g lS=%-11.5g | R: lF %.1e lS %.1e | slot: lF %.1e lS %.1e\n",
                q, rF, rS, re(fp$lF, rF), re(fp$lS, rS), re(sp$lF, rF), re(sp$lS, rS)))
  }
}

## ---- 2. PIT: two ppois() against ppois() + dpois() ---------------------
cat("\n== 2. poisson PIT: F(y-1) + u (F(y) - F(y-1)) against F(y-1) + u dpois(y)\n")
set.seed(20261203)
lam <- rep(exp(0.5 + 0.5 * rnorm(1000)), 4000)
y <- rpois(length(lam), lam)
set.seed(11)
u <- runif(length(lam))
t1 <- system.time({F1 <- exp(ppois(y - 1, lam, log.p = TRUE)); F0 <- exp(ppois(y, lam, log.p = TRUE))
                   p1 <- F1 + u * (F0 - F1)})
t2 <- system.time({G1 <- exp(ppois(y - 1, lam, log.p = TRUE)); dd <- dpois(y, lam)
                   p2 <- G1 + u * dd})
cat(sprintf("   %d cells: two ppois %.2f s, ppois + dpois %.2f s\n", length(lam),
            t1[["elapsed"]], t2[["elapsed"]]))
cat(sprintf("   max |difference of forms| %.2e; increment F(y)-F(y-1) vs dpois(y): max rel %.2e\n",
            max(abs(p1 - p2)), max(abs((F0 - F1) - dd) / dd)))
# an exact reference on a subsample: the increment is the mass itself
idx <- seq(1, length(lam), by = 4000)
cat(sprintf("   at large y (upper tail), rel error of the increment: two-ppois %.2e, dpois %.2e\n",
            {k <- which(y > 3 * lam & y > 8)[1:200]; k <- k[!is.na(k)]
             max(abs((F0[k] - F1[k]) - dd[k]) / dd[k])}, 0))

## ---- 3. round trips and edges on truncated counts and p = 0, 1 --------
cat("\n== 3. truncated counts and p at 0 and 1\n")
set.seed(20261203)
yy <- rpois(3000, exp(1.3)); yy <- yy[yy >= 2 & yy <= 8][1:200]
dt <- data.frame(x = runif(200, -1, 1), y = yy)
ft <- frm(bf(y | trunc(lb = 2, ub = 8) ~ x), family = poisson(), data = dt)
for (k in 2:8) {
  P <- as.numeric(est(ft, output = "probability", q = k))
  Q <- as.numeric(est(ft, output = "quantile", p = P))
  S <- as.numeric(est(ft, output = "probability", q = k, lower.tail = FALSE))
  QS <- as.numeric(est(ft, output = "quantile", p = S, lower.tail = FALSE))
  LP <- as.numeric(est(ft, output = "probability", q = k, log.p = TRUE))
  QL <- as.numeric(est(ft, output = "quantile", p = LP, log.p = TRUE))
  cat(sprintf("   trunc [2,8] k=%d: quantile(probability(k)) != k on %d; upper tail %d; log.p %d of 200\n",
              k, sum(Q != k), sum(QS != k), sum(QL != k)))
}
ed <- function(fit, lab, ...) {
  v <- as.numeric(est(fit, output = "quantile", ...))
  cat(sprintf("   %-44s %s\n", lab, paste(sort(unique(v)), collapse = " ")))
}
ed(ft, "trunc [2,8] p=0", p = 0)
ed(ft, "trunc [2,8] p=1", p = 1)
ed(ft, "trunc [2,8] p=0 lower.tail=FALSE", p = 0, lower.tail = FALSE)
ed(ft, "trunc [2,8] p=1 lower.tail=FALSE", p = 1, lower.tail = FALSE)
ed(ft, "trunc [2,8] log.p p=-Inf", p = -Inf, log.p = TRUE)
ed(ft, "trunc [2,8] log.p p=0", p = 0, log.p = TRUE)
ed(ft, "trunc [2,8] p=1e-300", p = 1e-300)
ed(ft, "trunc [2,8] p=1-1e-16", p = 1 - 1e-16)
set.seed(20261203)
yl <- rnbinom(3000, mu = 3, size = 2); yl <- yl[yl >= 1][1:200]
dl <- data.frame(x = runif(200, -1, 1), y = yl)
fl <- frm(bf(y | trunc(lb = 1) ~ x), family = negbinomial(), data = dl)
ed(fl, "negbinomial trunc lb=1 p=0", p = 0)
ed(fl, "negbinomial trunc lb=1 p=1", p = 1)
ed(fl, "negbinomial trunc lb=1 p=1 lower.tail=FALSE", p = 1, lower.tail = FALSE)
for (k in c(1, 2, 4, 9)) {
  P <- as.numeric(est(fl, output = "probability", q = k))
  Q <- as.numeric(est(fl, output = "quantile", p = P))
  cat(sprintf("   negbinomial trunc lb=1 k=%d: quantile(probability(k)) != k on %d of 200\n",
              k, sum(Q != k)))
}
set.seed(20261203)
d <- data.frame(x = runif(200, -1, 1), tr = sample(5:12, 200, TRUE))
d$yp <- rpois(200, exp(1 + d$x)); d$yb <- rbinom(200, d$tr, plogis(d$x))
fp <- frm(bf(yp ~ x), family = poisson(), data = d)
fb <- frm(bf(yb | trials(tr) ~ x), family = binomial(), data = d)
ed(fp, "poisson p=0", p = 0); ed(fp, "poisson p=1", p = 1)
ed(fp, "poisson p=1e-300", p = 1e-300)
ed(fp, "poisson log.p p=-1e-17 (p = 1 - 1e-17)", p = -1e-17, log.p = TRUE)
lam <- exp(as.numeric(frm_linpred(fp, type = "link")))
v <- as.numeric(est(fp, output = "quantile", p = -1e-17, log.p = TRUE))
cat(sprintf("     against qpois(-1e-17, log.p = TRUE): %d mismatches\n",
            sum(v != qpois(-1e-17, lam, log.p = TRUE))))
ed(fp, "poisson p=0 lower.tail=FALSE", p = 0, lower.tail = FALSE)
v <- as.numeric(est(fb, output = "quantile", p = 1))
cat(sprintf("   binomial p=1 == trials on %d of 200; p=0: %s\n", sum(v == d$tr),
            paste(unique(as.numeric(est(fb, output = "quantile", p = 0))), collapse = " ")))
v <- as.numeric(est(fb, output = "quantile", p = 1, lower.tail = FALSE))
cat(sprintf("   binomial p=1 lower.tail=FALSE: %s\n", paste(unique(v), collapse = " ")))
set.seed(20261203)
do <- data.frame(x = rnorm(300))
do$y <- ordered(cut(do$x + rlogis(300), c(-Inf, -1, 0, 1, Inf), labels = letters[1:4]))
fo <- frm(bf(y ~ x), family = cumulative(), data = do)
ed(fo, "cumulative p=0", p = 0); ed(fo, "cumulative p=1", p = 1)
ed(fo, "cumulative p=0 lower.tail=FALSE", p = 0, lower.tail = FALSE)
ed(fo, "cumulative p=1 lower.tail=FALSE", p = 1, lower.tail = FALSE)

## ---- 4. zero_one_inflated_beta() and xbeta() against brms 2.24.0 ------
cat("\n== 4. zoib and xbeta against brms 2.24.0 at the estimates\n")
set.seed(20261203)
nz <- 80
dz <- data.frame(x = runif(nz, -1, 1))
uu <- runif(nz)
dz$y <- ifelse(uu < 0.1, 0, ifelse(uu > 0.85, 1, rbeta(nz, 2, 3)))
ppb <- utils::getFromNamespace("posterior_predict.brmsprep", "brms")
variants <- list(
  prob_y = list(output = "probability"),
  prob_0 = list(output = "probability", q = 0),
  prob_1 = list(output = "probability", q = 1),
  prob_05 = list(output = "probability", q = 0.5),
  prob_up_log = list(output = "probability", q = 0.5, lower.tail = FALSE, log.p = TRUE),
  dens_04 = list(output = "density", q = 0.4),
  dens_0 = list(output = "density", q = 0),
  dens_1 = list(output = "density", q = 1),
  quant_002 = list(output = "quantile", p = 0.02),
  quant_05 = list(output = "quantile", p = 0.5),
  quant_099 = list(output = "quantile", p = 0.99),
  quant_up = list(output = "quantile", p = 0.3, lower.tail = FALSE),
  quant_logp = list(output = "quantile", p = log(0.6), log.p = TRUE),
  quant_0 = list(output = "quantile", p = 0),
  quant_1 = list(output = "quantile", p = 1),
  pit = list(output = "pit"))
for (fn in c("zero_one_inflated_beta", "xbeta")) {
  f <- suppressWarnings(frm(bf(y ~ x), family = brms::brmsfamily(fn), data = dz))
  ep <- eval_dpars(f)[[1L]]
  prep <- structure(list(ndraws = 1L, nobs = nz), class = "brmsprep")
  prep$dpars <- lapply(ep, function(v) matrix(rep_len(as.numeric(v), nz), 1L, nz))
  prep$family <- brms::brmsfamily(fn)
  prep$family$fun <- prep$family$family
  prep$data <- list(Y = dz$y)
  cat(sprintf("-- %s, dpars %s\n", fn, paste(names(ep), collapse = " ")))
  for (vn in names(variants)) {
    v <- variants[[vn]]
    set.seed(11)
    fa <- tryCatch(as.numeric(do.call(est, c(list(f), v))), error = function(e) conditionMessage(e))
    set.seed(11)
    fbm <- tryCatch(as.numeric(do.call(ppb, c(list(prep), v))), error = function(e) conditionMessage(e))
    if (is.character(fa) || is.character(fbm)) {
      cat(sprintf("   %-12s frmtmb: %s | brms: %s\n", vn,
                  if (is.character(fa)) substr(fa, 1, 80) else "ok",
                  if (is.character(fbm)) substr(fbm, 1, 80) else "ok"))
      next
    }
    ok <- is.finite(fa) & is.finite(fbm)
    cat(sprintf("   %-12s maxrel %.2e  nonfinite same %s  frmtmb[1:3] %s  brms[1:3] %s\n", vn,
                if (any(ok)) max(abs(fa[ok] - fbm[ok]) / pmax(abs(fbm[ok]), 1e-300)) else NA,
                identical(is.finite(fa), is.finite(fbm)),
                paste(signif(fa[1:3], 6), collapse = ","), paste(signif(fbm[1:3], 6), collapse = ",")))
  }
}

## ---- 5. will CI install extraDistr and betareg for frmtmb.sample? ------
cat("\n== 5. frmtmb.sample's CI installs its Imports and Suggests with their hard deps\n")
dsc <- read.dcf("C:/Users/adf44/source/r/frmtmb-wt-ppout/extensions/frmtmb.sample/DESCRIPTION")
pk <- unlist(strsplit(paste(dsc[, intersect(c("Imports", "Suggests"), colnames(dsc))], collapse = ","), ","))
pk <- trimws(sub("[(].*", "", pk)); pk <- pk[nzchar(pk)]
db <- installed.packages()
deps <- unique(unlist(tools::package_dependencies(intersect(pk, rownames(db)), db = db,
                                                   which = c("Depends", "Imports", "LinkingTo"),
                                                   recursive = TRUE)))
for (p in c("extraDistr", "betareg")) {
  cat(sprintf("   %s: declared %s; a hard dependency of a declared package %s\n", p,
              p %in% pk, p %in% deps))
}
cat("\ndone\n")
