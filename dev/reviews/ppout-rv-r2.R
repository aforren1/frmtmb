# Reviewer short check, round 2 (lane ppout): the named-tail quantile
# rule on counts, continuous responses, truncated counts and categories,
# the support ends, and the count PIT by its mass against brms 2.24.0.
# Data seed 20261203, chain seed 7, PIT seed 11. Lane library.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "| frmtmb.sample",
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), "\n")
est <- function(fit, ...) {
  as.numeric(predict(fit, summary = FALSE, ndraws = 1,
                     propagate_error = FALSE, ...))
}
n <- 200

cat("\n== A. beta_binomial k = 7: the rows that differ\n")
set.seed(20261203)
d <- data.frame(x = runif(n, -1, 1), tr = sample(5:12, n, TRUE))
d$yh <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(1 + d$x)) + 1)
d$yz <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(1 + d$x)))
d$yb <- rbinom(n, d$tr, rbeta(n, 3, 3))
fbb <- frm(bf(yb | trials(tr) ~ x), family = beta_binomial(), data = d)
P <- est(fbb, output = "probability", q = 7)
Q <- est(fbb, output = "quantile", p = P)
S <- est(fbb, output = "probability", q = 7, lower.tail = FALSE)
QS <- est(fbb, output = "quantile", p = S, lower.tail = FALSE)
bad <- Q != 7
cat(sprintf("  lower: differ on %d rows; their trials %s; Q == trials on all of them: %s\n",
            sum(bad), paste(sort(unique(d$tr[bad])), collapse = ","),
            all(Q[bad] == d$tr[bad])))
cat(sprintf("  rows with trials >= 7: Q == 7 on %d of %d\n", sum(Q[d$tr >= 7] == 7),
            sum(d$tr >= 7)))
badu <- QS != 7
cat(sprintf("  upper: differ on %d rows; trials %s; QS == trials: %s\n", sum(badu),
            paste(sort(unique(d$tr[badu])), collapse = ","), all(QS[badu] == d$tr[badu])))
for (fam in c("zero_inflated_binomial", "zero_inflated_beta_binomial")) {
  dd <- d
  dd$yb <- ifelse(runif(n) < 0.3, 0, dd$yb)
  f <- suppressWarnings(frm(bf(yb | trials(tr) ~ x), family = brms::brmsfamily(fam), data = dd))
  cat(sprintf("  %s: p=1 == trials on %d of %d; upper p=0 == trials on %d; p=0 gives %s; upper p=1 gives %s\n",
              fam, sum(est(f, output = "quantile", p = 1) == dd$tr), n,
              sum(est(f, output = "quantile", p = 0, lower.tail = FALSE) == dd$tr),
              paste(unique(est(f, output = "quantile", p = 0)), collapse = ","),
              paste(unique(est(f, output = "quantile", p = 1, lower.tail = FALSE)), collapse = ",")))
}

cat("\n== B. continuous responses on the bisection path: round trips\n")
set.seed(20261203)
dc <- data.frame(x = runif(n, -1, 1))
cont <- list(
  skew_normal = list(skew_normal(), 1 + dc$x + abs(rnorm(n)) - rnorm(n, 0, 0.5)),
  exgaussian = list(exgaussian(), rnorm(n, 1 + dc$x, 0.5) + rexp(n, 1)),
  frechet = list(frechet(), exp(0.5 + dc$x) / (-log(runif(n)))^(1 / 4)),
  gen_extreme_value = list(gen_extreme_value(), 1 + dc$x - log(-log(runif(n)))),
  inverse.gaussian = list(inverse.gaussian(), rgamma(n, 4, 4 / exp(0.3 + 0.5 * dc$x))),
  shifted_lognormal = list(shifted_lognormal(), 0.3 + rlnorm(n, 0.5 + dc$x, 0.6)),
  asym_laplace = list(asym_laplace(), 1 + dc$x + rnorm(n) * 0.7),
  hurdle_gamma = list(hurdle_gamma(), ifelse(runif(n) < 0.3, 0, rgamma(n, 3, 3 / exp(0.5 + dc$x)))))
for (nm in names(cont)) {
  dc$y <- cont[[nm]][[2]]
  f <- tryCatch(suppressWarnings(suppressMessages(
    frm(bf(y ~ x), family = cont[[nm]][[1]], data = dc))), error = function(e) NULL)
  if (is.null(f)) { cat("  ", nm, "fit failed\n"); next }
  worst <- c(lo = 0, hi = 0, up = 0, tail = 0)
  for (pp in c(0.1, 0.4, 0.6, 0.9, 0.999999)) {
    qv <- est(f, output = "quantile", p = pp)
    back <- est(f, output = "probability", q = qv)
    ok <- qv != 0
    k <- if (pp < 0.5) "lo" else "hi"
    worst[k] <- max(worst[k], max(abs(back[ok] - pp) / min(pp, 1 - pp)))
    qu <- est(f, output = "quantile", p = pp, lower.tail = FALSE)
    bu <- est(f, output = "probability", q = qu, lower.tail = FALSE)
    ok <- qu != 0
    worst["up"] <- max(worst["up"], max(abs(bu[ok] - pp) / min(pp, 1 - pp)))
  }
  # far upper tail on the log scale
  qt_ <- est(f, output = "quantile", p = log(1e-12), lower.tail = FALSE, log.p = TRUE)
  bt <- est(f, output = "probability", q = qt_, lower.tail = FALSE, log.p = TRUE)
  worst["tail"] <- max(abs(bt - log(1e-12)) / abs(log(1e-12)))
  cat(sprintf("  %-18s round trip, rel to min(p, 1-p): p<1/2 %.1e  p>1/2 %.1e  upper %.1e  | upper log p=log(1e-12): %.1e\n",
              nm, worst["lo"], worst["hi"], worst["up"], worst["tail"]))
}

cat("\n== C. truncated counts on the bisection path\n")
set.seed(20261203)
yy <- rpois(3000, exp(1.3)); yy <- yy[yy >= 2 & yy <= 8][1:n]
ft <- frm(bf(y | trunc(lb = 2, ub = 8) ~ x), family = poisson(),
          data = data.frame(x = runif(n, -1, 1), y = yy))
yw <- floor(rweibull(4000, 1.5, exp(1))); yw <- yw[yw >= 1 & yw <= 9][1:n]
fw <- suppressWarnings(frm(bf(y | trunc(lb = 1, ub = 9) ~ x), family = discrete_weibull(),
                           data = data.frame(x = runif(n, -1, 1), y = yw)))
yn <- rnbinom(4000, mu = 3, size = 2); yn <- yn[yn >= 1][1:n]
fn <- frm(bf(y | trunc(lb = 1) ~ x), family = negbinomial(),
          data = data.frame(x = runif(n, -1, 1), y = yn))
tr <- list(poisson_2_8 = list(ft, 2:8, 2, 8), discrete_weibull_1_9 = list(fw, 1:9, 1, 9),
           negbinomial_lb1 = list(fn, c(1, 2, 4, 9), 1, Inf))
for (nm in names(tr)) {
  f <- tr[[nm]][[1]]
  m <- c(0, 0, 0, 0)
  for (k in tr[[nm]][[2]]) {
    P <- est(f, output = "probability", q = k)
    S <- est(f, output = "probability", q = k, lower.tail = FALSE)
    LP <- est(f, output = "probability", q = k, log.p = TRUE)
    m <- m + c(sum(est(f, output = "quantile", p = P) != k),
               sum(est(f, output = "quantile", p = S, lower.tail = FALSE) != k & S > 0),
               sum(est(f, output = "quantile", p = LP, log.p = TRUE) != k),
               sum(est(f, output = "quantile", p = pmin(P * (1 + 2e-16), 1)) != k & P < 1))
  }
  e <- function(...) paste(unique(est(f, output = "quantile", ...)), collapse = ",")
  cat(sprintf("  %-22s mismatches over k: lower %d, upper %d, log.p %d, p(1+2e-16) %d | p=0: %s p=1: %s upper p=0: %s upper p=1: %s\n",
              nm, m[1], m[2], m[3], m[4], e(p = 0), e(p = 1),
              e(p = 0, lower.tail = FALSE), e(p = 1, lower.tail = FALSE)))
}

cat("\n== D. categories\n")
set.seed(20261203)
do <- data.frame(x = rnorm(300))
do$y <- ordered(cut(do$x + rlogis(300), c(-Inf, -1, 0, 1, Inf), labels = letters[1:4]))
do$yc <- factor(sample(letters[1:4], 300, TRUE, prob = c(0.4, 0.3, 0.2, 0.1)))
fo <- frm(bf(y ~ x), family = cumulative(), data = do)
fcat <- frm(bf(yc ~ x), family = categorical(), data = do)
for (nm in c("cumulative", "categorical")) {
  f <- if (nm == "cumulative") fo else fcat
  m <- c(0, 0, 0, 0)
  for (k in 1:4) {
    P <- est(f, output = "probability", q = k)
    S <- est(f, output = "probability", q = k, lower.tail = FALSE)
    m <- m + c(sum(est(f, output = "quantile", p = P) != k),
               sum(est(f, output = "quantile", p = S, lower.tail = FALSE) != k & S > 0),
               sum(est(f, output = "quantile", p = pmin(P * (1 + 2e-16), 1)) != k & P < 1),
               sum(est(f, output = "quantile", p = P * (1 - 4e-16)) != k))
  }
  e <- function(...) paste(unique(est(f, output = "quantile", ...)), collapse = ",")
  cat(sprintf("  %-12s mismatches over k=1..4: lower %d, upper %d, p(1+2e-16) %d, p(1-4e-16) %d | p=0: %s p=1: %s upper p=0: %s upper p=1: %s\n",
              nm, m[1], m[2], m[3], m[4], e(p = 0), e(p = 1),
              e(p = 0, lower.tail = FALSE), e(p = 1, lower.tail = FALSE)))
}

cat("\n== E. the count PIT against brms 2.24.0 at the same draws, set.seed(11) on both\n")
ppb <- utils::getFromNamespace("posterior_predict.brmsprep", "brms")
prep_of <- function(ds, data, bfam, lb = NULL, ub = NULL) {
  S_ <- nrow(ds$draws); nn <- nrow(data)
  idx <- frmtmb.sample:::draws_index(ds)
  dps <- lapply(seq_len(S_), function(k) eval_dpars(frmtmb.sample:::draws_fit_at(ds, k, idx))[[1L]])
  nms <- names(dps[[1L]])
  prep <- structure(list(ndraws = S_, nobs = nn), class = "brmsprep")
  prep$dpars <- lapply(stats::setNames(nms, nms), function(dn)
    t(vapply(dps, function(dp) rep_len(as.numeric(dp[[dn]]), nn), numeric(nn))))
  prep$family <- brms::brmsfamily(bfam); prep$family$fun <- prep$family$family
  prep$data <- list(Y = data$y, trials = data$tr, lb = if (!is.null(lb)) rep(lb, nn),
                    ub = if (!is.null(ub)) rep(ub, nn))
  prep
}
set.seed(20261203)
de <- data.frame(x = runif(40, -1, 1), tr = sample(5:12, 40, TRUE))
yt <- rpois(400, exp(1.3)); yt <- yt[yt >= 2 & yt <= 8][1:40]
pit_cases <- list(
  poisson = list(f = poisson(), y = rpois(40, exp(1 + de$x))),
  negbinomial = list(f = negbinomial(), y = rnbinom(40, mu = exp(1 + de$x), size = 3)),
  binomial = list(f = binomial(), y = rbinom(40, de$tr, plogis(de$x)), tr = TRUE),
  bernoulli = list(f = bernoulli(), y = rbinom(40, 1, plogis(de$x))),
  geometric = list(f = geometric(), y = rnbinom(40, mu = exp(1 + de$x), size = 1)),
  hurdle_poisson = list(f = hurdle_poisson(), y = ifelse(runif(40) < 0.3, 0, rpois(40, exp(1 + de$x)) + 1)),
  poisson_trunc = list(f = poisson(), y = yt, lb = 2, ub = 8))
for (nm in names(pit_cases)) {
  cs <- pit_cases[[nm]]
  dd <- de; dd$y <- cs$y
  lhs <- if (isTRUE(cs$tr)) "y | trials(tr)" else if (!is.null(cs$lb))
    sprintf("y | trunc(lb = %d, ub = %d)", cs$lb, cs$ub) else "y"
  fit <- suppressWarnings(suppressMessages(frm(bf(as.formula(paste(lhs, "~ x"))),
                                               family = cs$f, data = dd)))
  ds <- suppressWarnings(suppressMessages(frm_sample(fit, chains = 1, iter = 46,
                                                     warmup = 40, refresh = 0, seed = 7)))
  bfam <- if (nm == "poisson_trunc") "poisson" else cs$f$family
  prep <- prep_of(ds, dd, bfam, cs$lb, cs$ub)
  res <- c()
  for (v in list(list(output = "pit"), list(output = "pit", lower.tail = FALSE),
                 list(output = "pit", q = 3))) {
    set.seed(11); a <- do.call(posterior_predict, c(list(ds), v))
    after_a <- runif(1)
    set.seed(11); b <- do.call(ppb, c(list(prep), v))
    after_b <- runif(1)
    res <- c(res, sprintf("%.1e%s", max(abs(a - b) / pmax(abs(b), 1e-300)),
                          if (after_a == after_b) "" else " (stream differs after)"))
  }
  cat(sprintf("  %-15s pit maxrel %s; upper %s; q=3 %s\n", nm, res[1], res[2], res[3]))
}
cat("\ndone\n")
