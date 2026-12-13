# rel089 flat fix, tier findings item 1, second reading: the fits of
# test-gp-by.R (296, 510), test-nl-starts-control.R (101) and
# test-nonfinite-gradient.R (69) with the held-out set as the flat test
# had it, the rules before the punch list and before V2, and the
# objective in unit-diagonal steps along each flat direction.
#   Rscript dev/rel089-flatfix/tier-probe2.R [gpby296] [gpby510] [nlstarts] [nonfinite] > log
source("dev/rel089-flatfix/probe-lib.R")
args <- commandArgs(TRUE)
cases <- if (length(args)) args else c("gpby296", "gpby510", "nlstarts", "nonfinite")
gpby_data <- function(n = 60, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = round(stats::runif(n, 0, 6), 1),
                  f = factor(rep(c("a", "b", "c"), length.out = n)),
                  w = stats::runif(n, 0.5, 2))
  d$y <- 0.5 + ifelse(d$f == "a", sin(d$x),
                      ifelse(d$f == "b", cos(d$x), 0.2 * d$x)) +
    stats::rnorm(n, 0, 0.3)
  d
}
if ("gpby296" %in% cases) {
  d <- gpby_data()
  fit <- frm(bf(y ~ gp(x, by = f)), data = d)
  d$z <- stats::runif(nrow(d), 0, 3)
  r <- catch(frm(bf(y ~ gp(x, z, by = f, iso = FALSE, k = 5)), data = d))
  report("gp-by 296: gp(x, z, by = f, iso = FALSE, k = 5)", r$fit, r$warn)
  print(summary(r$fit)$gp)
  # the same data without z: each level's x length scale where z is absent
  r1 <- catch(frm(bf(y ~ gp(x, by = f, k = 5)), data = d))
  cat("\n  reference gp(x, by = f, k = 5) without z: level", r1$fit$cert$level, "\n")
  print(summary(r1$fit)$gp)
}
if ("gpby510" %in% cases) {
  d <- gpby_data()
  set.seed(31)
  d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(nrow(d), 0, 0.4)
  d$ysig <- 0.5 + sin(d$x) +
    stats::rnorm(nrow(d), 0, exp(-1 + 0.3 * (d$f == "b") * sin(d$x)))
  r <- catch(frm(mvbf(bf(y ~ gp(x, by = f, k = 8)), bf(y2 ~ gp(x, k = 6))) +
                   set_rescor(FALSE), data = d, family = gaussian()))
  report("gp-by 510 fm: mvbf(y ~ gp(x, by = f, k = 8), y2 ~ gp(x, k = 6))", r$fit, r$warn)
  print(summary(r$fit)$gp)
  r <- catch(frm(bf(y2 ~ gp(x, k = 6)), data = d))
  report("reference: y2 ~ gp(x, k = 6) alone", r$fit, r$warn)
  print(summary(r$fit)$gp)
}
if ("nlstarts" %in% cases) {
  set.seed(101)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3))
  d$y <- 1.5 * exp(0.6 * d$x) + 0.3 * d$z + rnorm(n, 0, 0.5)
  body <- bf(y ~ b1 * (1 - exp(-b2 * x)), b1 + b2 ~ 1, nl = TRUE)
  r <- catch(frm(body, data = d, control = frmtmb_control(nl_starts = FALSE)))
  report("nl-starts off (line 101)", r$fit, r$warn, steps = c(-1, -0.1, -0.01, 0.01, 0.1, 1))
}
if ("nonfinite" %in% cases) {
  set.seed(20261005 + 31)
  n <- 400
  x <- rnorm(n)
  rnorm(n)
  sample(c("a", "b"), n, TRUE)
  rbinom(n, 1, 0.4)
  rlogis(n)
  runif(n)
  runif(n, 0.5, 2)
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
  r <- catch(frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                            sratio("cloglog"), acat()), data = d))
  rp <- report("nonfinite-gradient: three-component mixture", r$fit, r$warn,
               steps = c(-1, -0.1, -0.01, 0.01, 0.1, 1))
  f <- r$fit
  # component 1 scaled about its own centre: slope and thresholds times s
  p <- f$opt$par
  nm <- ns$cert_flat_names(f)
  i1 <- c(which(nm == "mu1_x"), which(nm == "mu1_Intercept[1]"))
  il <- grep("^log\\(mu1_Intercept", nm)
  f0 <- as.numeric(f$obj$fn(p))
  for (s in c(0.5, 0.9, 1.1, 2)) {
    q <- p; q[i1] <- p[i1] * s; q[il] <- p[il] + log(s)
    cat(sprintf("  component 1 scaled by %g: objective change %.4g\n", s, as.numeric(f$obj$fn(q)) - f0))
  }
}
cat("\nTIER PROBE2 DONE\n")
