# Lane ppout, item 2 (brms#1923): the truncated mean of a count against
# brms's posterior_epred_trunc_<family>() at frmtmb's estimates.
# Usage: Rscript dev/ppout-epred-trunc.R <arm>
#   arm 224: lane library + brms 2.24.0; 223: base build + brms 2.23.0;
#   base224: base build + brms 2.24.0. Seed 20261203.
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "224"
.libPaths(c(if (arm == "224") "C:/Users/adf44/source/r/wt-ppout-lib",
            if (arm != "223") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| brms",
    as.character(packageVersion("brms")), dirname(find.package("brms")),
    "\n")
n <- 40
mk <- function(gen, lb, ub) {
  set.seed(20261203)
  d <- data.frame(x = runif(n, -1, 1), tr = sample(8:14, n, TRUE))
  y <- gen(d)
  d$y <- pmin(pmax(y, lb), ub)
  d
}
cases <- list(
  poisson = list(f = poisson(), lb = 2, ub = 9,
                 gen = function(d) rpois(n, exp(1.3 + 0.4 * d$x))),
  negbinomial = list(f = negbinomial(), lb = 1, ub = 15,
                     gen = function(d) rnbinom(n, mu = exp(1.3 + d$x),
                                               size = 3)),
  negbinomial2 = list(f = brmsfamily("negbinomial2"), lb = 1, ub = 15,
                      gen = function(d) rnbinom(n, mu = exp(1.3 + d$x),
                                                size = 3)),
  geometric = list(f = geometric(), lb = 1, ub = 15,
                   gen = function(d) rnbinom(n, mu = exp(1 + d$x), size = 1)),
  binomial = list(f = binomial(), lb = 2, ub = 7, tr = TRUE,
                  gen = function(d) rbinom(n, d$tr, plogis(-0.5 + d$x)))
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  d <- mk(cs$gen, cs$lb, cs$ub)
  lhs <- if (isTRUE(cs$tr)) "y | trials(tr) + " else "y | "
  form <- as.formula(paste0(lhs, "trunc(lb = ", cs$lb, ", ub = ", cs$ub,
                            ") ~ x"))
  fit <- suppressWarnings(frm(bf(form), family = cs$f, data = d))
  dp <- eval_dpars(fit)[[1L]]
  fm <- as.numeric(fitted(fit)[, "Estimate"])
  prep <- structure(list(ndraws = 2L, nobs = n), class = "brmsprep")
  prep$dpars <- lapply(dp, function(v) {
    matrix(rep_len(as.numeric(v), n), 2, n, byrow = TRUE)
  })
  prep$family <- brms::brmsfamily(nm)
  prep$data <- list(trials = d$tr)
  lbm <- matrix(cs$lb, 2, n)
  ubm <- matrix(cs$ub, 2, n)
  fn <- get(paste0("posterior_epred_trunc_", nm), asNamespace("brms"))
  bm <- suppressMessages(fn(prep, lbm, ubm))[1, ]
  # the exclusive convention, P(Y > lb), by hand, to show which one
  # each side reads
  mu <- if (nm == "binomial") dp$mu else dp$mu
  excl <- vapply(seq_len(n), function(i) {
    ks <- (cs$lb + 1):cs$ub
    pk <- switch(nm,
      poisson = dpois(ks, mu[i]),
      binomial = dbinom(ks, d$tr[i], mu[i]),
      geometric = dnbinom(ks, mu = mu[i], size = 1),
      negbinomial = dnbinom(ks, mu = mu[i], size = dp$shape[1]),
      negbinomial2 = dnbinom(ks, mu = mu[i], size = 1 / dp$sigma[1]))
    sum(ks * pk) / sum(pk)
  }, 0)
  cat(sprintf("EPRED %-13s brms-vs-frmtmb maxrel=%.3e | exclusive-vs-frmtmb maxrel=%.3e | brms-vs-exclusive maxrel=%.3e\n",
              nm, max(abs(bm - fm) / fm), max(abs(excl - fm) / fm),
              max(abs(bm - excl) / excl)))
}
