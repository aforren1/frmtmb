# Lane nlpole: the new assertions on every rounding of the data a few ulps
# apart, k = 0 to 23, one process. Gaussian designs perturb y * (1 + 2e-15
# k); bernoulli designs perturb x * (1 + 2e-15 k).
#   DENSE  seeds 1 to 3: the default says frmtmb_nl_pole_start, no warning,
#          and reaches the fit from (1, -2) to 1e-6 of the gap it closes
#   NEAR   seeds 1 to 3 (5199): the same against the fit from the pole
#   WALL   bernoulli with the pole on a row, seed 3: the warning
#          frmtmb_nl_pole_wall alone,
#          no frmtmb_nl_pole_start, b clear of the poles
#   SEP    5208, seeds 2 to 4 from (1221, -2.01): frmtmb_separation, no
#          standard error finite
#   (fix round 1: SEPPRIOR, BINWALL and CARRIED; round 2: LOOSEHOLE and
#   CAUCHY; round 3: PAIR and DENSE15, at the end)
#   NOPOLE truth b 0.5, every row, seeds 1 to 3: identical() to the same
#          fit with nl_pole_jumps() returning NULL; no message, no warning
# Prints one line per design with the counts, and FAIL lines.
#   NLPOLE_ARM=after Rscript dev/nlpole-ulp.R [ks]
args <- commandArgs(trailingOnly = TRUE)
ks <- if (length(args)) eval(parse(text = args[1])) else 0:23
source("dev/nlpole-common.R")
jumps_on <- get("nl_pole_jumps", ns)
has <- function(r, cls) cls %in% c(attr(r, "wc"), attr(r, "mc"))
warned <- function(r) length(attr(r, "wc")) > 0
off_fit <- function(d) {
  suppressWarnings(suppressMessages(frm(band_form, data = d,
    control = frmtmb_control(nl_starts = FALSE))))
}
ref_fit <- function(d, from) {
  suppressWarnings(suppressMessages(frm(band_form, data = d,
    start = list(beta = from), control = frmtmb_control(nl_starts = FALSE))))
}
tally <- function(tag, ok, extra = "") {
  cat(sprintf("ULP %s: %d draws, %d pass%s\n", tag, length(ok), sum(ok),
              extra))
}
reach_check <- function(tag, d, from) {
  ok <- logical(0); dmax <- 0
  for (k in ks) {
    dk <- d
    dk$y <- dk$y * (1 + 2e-15 * k)
    r <- tt(frm(band_form, data = dk))
    ref <- ref_fit(dk, from)
    gap <- llv(ref) - llv(off_fit(dk))
    diff <- abs(llv(r) - llv(ref))
    dmax <- max(dmax, diff)
    pass <- !iserr(r) && has(r, "frmtmb_nl_pole_start") && !warned(r) &&
      gap > 0 && diff < 1e-6 * gap
    if (!pass) cat("FAIL", tag, "k", k, "ll", llv(r), "ref", llv(ref),
                   "warn", wsum(r), "msg", msum(r), "\n")
    ok <- c(ok, pass)
  }
  tally(tag, ok, sprintf(", largest |default - from start| %.3g", dmax))
}
dense <- function(s) {
  set.seed(s)
  x <- runif(400, 0, 4)
  data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2))
}
for (s in 1:3) reach_check(paste("DENSE", s), dense(s), c(1, -2))
for (s in 1:3) {
  d <- band_data(s)
  p <- min(d$x[d$x > 2]) - 0.003
  set.seed(s + 700)
  d$y <- 1 / (d$x - p) + rnorm(nrow(d), 0, 0.2)
  reach_check(paste("NEAR", s), d, c(1, -p))
}
# the pole on a row (dev/nlpole-wallsup.R, seed 3)
d <- band_data(3)
x1 <- min(d$x[d$x > 2])
set.seed(503)
p <- plogis(2 / (d$x - x1))
p[d$x == x1] <- 1
d$y <- rbinom(nrow(d), 1, p)
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$x <- dk$x * (1 + 2e-15 * k)
  r <- tt(frm(band_form, data = dk, family = bernoulli()))
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_wall") &&
    !has(r, "frmtmb_nl_pole_start") &&
    identical(unique(attr(r, "wc")), "frmtmb_nl_pole_wall") &&
    r$estimates$beta[2] > -min(dk$x)
  if (!pass) cat("FAIL WALL k", k, "ll", llv(r), "warn", wsum(r), "msg",
                 msum(r), "\n")
  ok <- c(ok, pass)
}
tally("WALL 3", ok)
for (s in 2:4) {
  d <- band_data(s)
  d$y <- as.integer(d$x > 2)
  ok <- logical(0)
  for (k in ks) {
    dk <- d
    dk$x <- dk$x * (1 + 2e-15 * k)
    r <- tt(frm(band_form, data = dk, family = bernoulli(),
                start = list(beta = c(1221, -2.01))))
    se <- if (iserr(r)) 1 else
      suppressWarnings(fixef(r))[, "Est.Error"]
    pass <- !iserr(r) && has(r, "frmtmb_separation") && !any(is.finite(se))
    if (!pass) cat("FAIL SEP", s, "k", k, "warn", wsum(r), "\n")
    ok <- c(ok, pass)
  }
  tally(paste("SEP", s), ok)
}
for (s in 1:3) {
  set.seed(s)
  d <- data.frame(x = runif(400, 0, 4))
  d$y <- 1 / (d$x + 0.5) + rnorm(400, 0, 0.2)
  ok <- logical(0)
  for (k in ks) {
    dk <- d
    dk$y <- dk$y * (1 + 2e-15 * k)
    assignInNamespace("nl_pole_jumps", jumps_on, ns)
    r1 <- tt(frm(band_form, data = dk))
    assignInNamespace("nl_pole_jumps", function(wr, yr) NULL, ns)
    r0 <- tt(frm(band_form, data = dk))
    assignInNamespace("nl_pole_jumps", jumps_on, ns)
    same <- identical(llv(r1), llv(r0)) &&
      identical(r1$opt$par, r0$opt$par) &&
      identical(attr(r1, "wc"), attr(r0, "wc")) &&
      identical(attr(r1, "mc"), attr(r0, "mc"))
    pass <- same && !warned(r1) && !length(attr(r1, "mc"))
    if (!pass) cat("FAIL NOPOLE", s, "k", k, "\n")
    ok <- c(ok, pass)
  }
  tally(paste("NOPOLE", s), ok)
}
# fix round 1: separated bernoulli data under proper priors, seed 802 (a
# converged penalized fit): no frmtmb_separation, finite standard errors,
# code 0; x perturbed
pr <- c(prior(normal(0, 2), nlpar = "a"), prior(normal(-2, 1), nlpar = "b"))
set.seed(802)
x <- runif(100, 0, 4)
d <- data.frame(x = x, y = as.integer(x > 2))
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$x <- dk$x * (1 + 2e-15 * k)
  r <- tt(frm(band_form, data = dk, family = bernoulli(), prior = pr,
              start = list(beta = c(1, -2))))
  se <- if (iserr(r)) NA else suppressWarnings(fixef(r))[, "Est.Error"]
  pass <- !iserr(r) && !has(r, "frmtmb_separation") && all(is.finite(se))
  if (!pass) cat("FAIL SEPPRIOR k", k, "warn", wsum(r), "\n")
  ok <- c(ok, pass)
}
tally("SEPPRIOR 802", ok)
# fix round 1: binomial (20 trials) with the pole on a row of 20 of 20,
# the review's binnear seed 5: the warning frmtmb_nl_pole_wall
set.seed(5)
x <- runif(300, 0, 4)
x <- x[abs(x - 2) > 0.3]
p0 <- min(x[x > 2]) - 0.003
set.seed(905)
d <- data.frame(x = x, n = 20L)
d$y <- rbinom(nrow(d), 20, plogis(1 / (x - p0)))
fb <- bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE)
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$x <- dk$x * (1 + 2e-15 * k)
  r <- tt(frm(fb, data = dk, family = binomial()))
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_wall")
  if (!pass) cat("FAIL BINWALL k", k, "warn", wsum(r), "msg", msum(r), "\n")
  ok <- c(ok, pass)
}
tally("BINWALL 5", ok)
# fix round 1, user decision (a): one row moved by 8 (40 noise sd) under
# c + a / (x + b): the pole fit is kept with frmtmb_nl_pole_carried; y
# perturbed
set.seed(101)
x <- runif(400, 0, 4)
y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
kk <- order(x)[200]
y[kk] <- y[kk] + 8
d <- data.frame(x = x, y = y)
fc <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$y <- dk$y * (1 + 2e-15 * k)
  r <- tt(frm(fc, data = dk))
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_carried") &&
    has(r, "frmtmb_nl_pole_start") &&
    identical(unique(attr(r, "wc")), "frmtmb_nl_pole_carried")
  if (!pass) cat("FAIL CARRIED k", k, "warn", wsum(r), "msg", msum(r), "\n")
  ok <- c(ok, pass)
}
tally("CARRIED 101", ok)
# fix round 2: lane nlband's loose-hole design (n 60, 0.2 / (x - 2) +
# N(0, 2), seed 513), a true pole: frmtmb_nl_pole_start and no warning
for (h in seq(0.2, 1.6, by = 0.02)) {
  set.seed(13)
  x <- runif(2000, 0, 4)
  x <- x[abs(x - 2) > h][seq_len(60)]
  hs <- ns$nl_pole_holes(sort(unique(-x)))
  if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
}
set.seed(513)
d <- data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2))
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$y <- dk$y * (1 + 2e-15 * k)
  r <- tt(frm(band_form, data = dk))
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_start") && !warned(r)
  if (!pass) cat("FAIL LOOSEHOLE k", k, "warn", wsum(r), "msg", msum(r), "\n")
  ok <- c(ok, pass)
}
tally("LOOSEHOLE 513", ok)
# fix round 2: cauchy(0, 1) on a, seed 804: no frmtmb_separation, the
# convergence warning kept; x perturbed
prc <- c(prior(cauchy(0, 1), nlpar = "a"), prior(normal(-2, 1), nlpar = "b"))
set.seed(804)
x <- runif(100, 0, 4)
d <- data.frame(x = x, y = as.integer(x > 2))
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$x <- dk$x * (1 + 2e-15 * k)
  r <- tt(frm(band_form, data = dk, family = bernoulli(), prior = prc,
              start = list(beta = c(1, -2))))
  pass <- !iserr(r) && !has(r, "frmtmb_separation") &&
    has(r, "frmtmb_conv_code")
  if (!pass) cat("FAIL CAUCHY804 k", k, "warn", wsum(r), "\n")
  ok <- c(ok, pass)
}
tally("CAUCHY 804", ok)
# fix round 3: two adjacent rows moved by 8, seed 7005, the pole on one:
# frmtmb_nl_pole_carried alone, naming both rows; y perturbed
set.seed(7005)
x <- runif(400, 0, 4)
y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
kk <- order(x)[200:201]
y[kk] <- y[kk] + 8
d <- data.frame(x = x, y = y)
both <- sprintf("(%d and %d)", kk, rev(kk))
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$y <- dk$y * (1 + 2e-15 * k)
  r <- tt(frm(fc, data = dk))
  wt <- paste(attr(r, "w"), collapse = " ")
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_start") &&
    identical(unique(attr(r, "wc")), "frmtmb_nl_pole_carried") &&
    any(vapply(both, grepl, NA, wt, fixed = TRUE))
  if (!pass) cat("FAIL PAIR k", k, "warn", wsum(r), "msg", msum(r), "\n")
  ok <- c(ok, pass)
}
tally("PAIR 7005", ok)
# fix round 3: 15 rows of 1 / (x - 2) + N(0, 1), seed 15002, where both
# refits meet: frmtmb_nl_pole_start and no warning
set.seed(15002)
x <- runif(15, 0, 4)
d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(15, 0, 1))
ok <- logical(0)
for (k in ks) {
  dk <- d
  dk$y <- dk$y * (1 + 2e-15 * k)
  r <- tt(frm(band_form, data = dk))
  pass <- !iserr(r) && has(r, "frmtmb_nl_pole_start") && !warned(r)
  if (!pass) cat("FAIL DENSE15 k", k, "warn", wsum(r), "msg", msum(r), "\n")
  ok <- c(ok, pass)
}
tally("DENSE15 15002", ok)
cat("DONE\n")
