# Items 1 to 4: what each case reads on an arm (OLRE_ARM), with the
# estimates and SEs of its outer parameters. Data drawn from each model.
source("dev/olre-hdr.R")
source("dev/olre-lib.R")
what <- commandArgs(TRUE)
if (!length(what)) what <- c("student", "mo", "resig", "nl")

if ("student" %in% what) {
  cat("\n======== item 1: student(), y ~ x + (1 | obs), tau 0.5, sigma 0.6, n 300\n")
  for (nu in c(3, 5, 10, 30, 100, 1000)) for (s in 1:2) {
    set.seed(100 * s + nu)
    n <- 300
    d <- data.frame(x = rnorm(n), obs = factor(seq_len(n)))
    d$y <- 1 + d$x + rnorm(n, 0, 0.5) + 0.6 * rt(n, df = nu)
    r <- olre_run(frm(y ~ x + (1 | obs), family = student(), data = d))
    olre_show(sprintf("student nu %g seed %d", nu, s), r)
  }
  cat("\n-- the same with nu fixed at its true value (bf(nu = ))\n")
  for (nu in c(3, 30, 1000)) {
    set.seed(100 + nu)
    n <- 300
    d <- data.frame(x = rnorm(n), obs = factor(seq_len(n)))
    d$y <- 1 + d$x + rnorm(n, 0, 0.5) + 0.6 * rt(n, df = nu)
    r <- olre_run(frm(bf(y ~ x + (1 | obs), nu = nu), family = student(), data = d))
    olre_show(sprintf("student nu fixed %g", nu), r)
  }
}

if ("mo" %in% what) {
  cat("\n======== item 2: sigma ~ mo(z), y ~ x + (1 | obs), z in 1:4\n")
  for (s in 1:3) {
    set.seed(s)
    n <- 400
    d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
    lsig <- log(c(0.3, 0.5, 0.6, 1.0))[d$z]
    d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, exp(lsig))
    r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z)), data = d))
    olre_show(sprintf("sigma ~ mo(z) seed %d", s), r)
    if (s == 1) {
      r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z) + x), data = d))
      olre_show("sigma ~ mo(z) + x (absent: a slope)", r)
      r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ 0 + mo(z)), data = d))
      olre_show("sigma ~ 0 + mo(z) (absent: no intercept)", r)
      d$g <- factor(sample(c("a", "b"), n, TRUE))
      r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ g + mo(z)), data = d))
      olre_show("sigma ~ g + mo(z) (not saturated)", r)
      r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ factor(z)), data = d))
      olre_show("sigma ~ factor(z) (H1, for comparison)", r)
    }
  }
}

if ("resig" %in% what) {
  cat("\n======== item 3: sigma ~ 1 + (1 | h), y ~ x + (1 | obs)\n")
  for (H in c(5, 10, 30)) for (s in 1:2) {
    set.seed(10 * H + s)
    n <- 300
    d <- data.frame(x = rnorm(n), h = factor(sample(seq_len(H), n, TRUE)),
                    obs = factor(seq_len(n)))
    u <- rnorm(H, 0, 0.4)
    d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d$h]))
    r <- olre_run(frm(bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h)), data = d))
    olre_show(sprintf("sigma ~ (1|h), H %d seed %d", H, s), r)
  }
}

if ("nl" %in% what) {
  cat("\n======== item 4: one-level term in one nlpar, constant in another\n")
  set.seed(4)
  n <- 200
  d <- data.frame(x = rnorm(n), g1 = factor("a"), f = factor(rep(c("p", "q"), length.out = n)))
  d$y <- 1 + 0.7 + 0.5 * d$x + rnorm(n, 0, 0.6)
  d$yx <- 1 + 0.7 * d$x + rnorm(n, 0, 0.6)
  d$ye <- exp(0.2 + 0.3 + 0.1 * d$x) + rnorm(n, 0, 0.3)
  cases <- list(
    "y ~ a + b, a ~ 1, b ~ 0 + (1|g1)" =
      bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
    "y ~ a + b + c * x, a ~ 1, b ~ 0 + (1|g1), c ~ 1" =
      bf(y ~ a + b + c * x, a ~ 1, b ~ 0 + (1 | g1), c ~ 1, nl = TRUE),
    "ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1|g1)" =
      bf(ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1 | g1), nl = TRUE),
    "y ~ a + b, a ~ 0 + f, b ~ 0 + (1|g1)" =
      bf(y ~ a + b, a ~ 0 + f, b ~ 0 + (1 | g1), nl = TRUE),
    "absent: yx ~ a + b * x, a ~ 1, b ~ 0 + (1|g1)" =
      bf(yx ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
    "absent: y ~ a + b, a ~ 0 + x, b ~ 0 + (1|g1)" =
      bf(y ~ a + b, a ~ 0 + x, b ~ 0 + (1 | g1), nl = TRUE),
    "own design (caught before): y ~ a + b, a ~ 1, b ~ 1 + (1|g1)" =
      bf(y ~ a + b, a ~ 0 + x, b ~ 1 + (1 | g1), nl = TRUE))
  for (k in names(cases)) {
    r <- olre_run(frm(cases[[k]], data = d))
    olre_show(k, r)
  }
}
