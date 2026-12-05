# Reviewer: fit time, tape build time and per-evaluation time, base vs
# lane, on moderately large ordinal models; plus the doubles density
# (what log_lik() of draws reads) repeated as for 200 draws.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-perf.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
set.seed(20261204)
n <- 5000
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(sample(c("a", "b"), n, TRUE)),
                grp = factor(sample(1:100, n, TRUE)))
re <- rnorm(100, 0, 0.7)
u <- rlogis(n) + 0.8 * d$x + re[as.integer(d$grp)]
d$y <- 1L + (u > -1.5) + (u > -0.3) + (u > 0.8) + (u > 2)
cases <- list(
  "cumulative logit (1|grp)" = list(bf(y ~ x + (1 | grp)), quote(cumulative())),
  "cumulative probit (1|grp)" = list(bf(y ~ x + (1 | grp)), quote(cumulative("probit"))),
  "cumulative logit cs (1|grp)" = list(bf(y ~ cs(x) + (1 | grp)), quote(cumulative())),
  "cumulative logit gr (1|grp)" = list(bf(y | thres(gr = g) ~ x + (1 | grp)), quote(cumulative())),
  "sratio logit (1|grp)" = list(bf(y ~ x + (1 | grp)), quote(sratio())),
  "acat probit (1|grp)" = list(bf(y ~ x + (1 | grp)), quote(acat("probit"))),
  "cumulative logit fixed" = list(bf(y ~ x + z), quote(cumulative())),
  "cratio cloglog disc" = list(bf(y ~ x, disc ~ 0 + z), quote(cratio("cloglog")))
)
reps <- as.integer(Sys.getenv("RV_REPS", "2"))
for (nm in names(cases)) {
  cc <- cases[[nm]]
  fam <- eval(cc[[2]])
  tb <- system.time(o <- suppressWarnings(suppressMessages(
    frm(cc[[1]], data = d, family = fam, dry_run = "objective"))))[["elapsed"]]
  p <- o$obj$par
  te <- system.time(for (i in 1:20) {
    o$obj$fn(p)
    o$obj$gr(p)
  })[["elapsed"]] / 20
  tf <- numeric(reps)
  ll <- NA
  for (r in seq_len(reps)) {
    tf[r] <- system.time(fit <- suppressWarnings(suppressMessages(
      frm(cc[[1]], data = d, family = fam))))[["elapsed"]]
    ll <- as.numeric(logLik(fit))
  }
  cat(sprintf("PERF %-30s tape %.2f s  fn+gr %.4f s  fit min %.2f s (%s)  logLik %.10f\n",
              nm, tb, te, min(tf), paste(sprintf("%.2f", tf), collapse = ","),
              ll))
}
# the doubles density, 200 evaluations at n = 5000
for (lk in c("logit", "probit", "cauchit")) {
  for (fn in c("cumulative", "sratio", "acat")) {
    fam <- get(fn)(lk)
    raw <- c(-1.5, log(1.2), log(1.1), log(1.2))
    dp <- list(mu = 0.8 * d$x, disc = rep(1, n))
    t <- system.time(for (i in 1:200) {
      v <- fam$lpdf(d$y, dp, list(), list(tau_raw = raw))
    })[["elapsed"]]
    cat(sprintf("DBL %-10s %-8s 200 evals %.3f s  sum %.10f\n", fn, lk, t,
                sum(v)))
  }
}
cat("DONE perf", arm, "\n")
