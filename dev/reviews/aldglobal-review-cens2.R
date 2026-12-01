# Review of lane aldglobal, item 5: ald_cens_unbounded() on a model with
# a maximum: the quantile fixed and a bound that keeps mu below the one
# exact row. Rscript dev/reviews/aldglobal-review-cens2.R <lane|base>
a <- commandArgs(TRUE)
lib_arg <- a[1]
source("dev/reviews/aldglobal-review-common.R")
set.seed(20261021)
n <- 80
ya <- 1 + stats::rnorm(n)
d <- data.frame(ca = rep("right", n), yac = rep(min(ya), n))
d$ca[1] <- "none"
d$yac[1] <- min(ya) + 1
ub <- min(ya) + 0.5
for (pr in list(NULL, set_prior("", class = "Intercept", ub = ub))) {
  r <- cap(frm(bf(yac | cens(ca) ~ 1, quantile = 0.5),
               family = asym_laplace(), data = d, prior = pr))
  f <- r$v
  if (inherits(f, "error")) { cat("ERROR", conditionMessage(f), "\n"); next }
  cat(sprintf("%s: code %d ll %.6f | %s\n", if (is.null(pr)) "no bound" else
                "Intercept ub below the exact row", f$opt$convergence,
              as.numeric(logLik(f)),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  print(round(f$opt$par, 5))
  for (m in r$wm) cat("   W:", substr(gsub("[[:space:]]+", " ", m), 1, 230),
                      "\n")
}
# the likelihood in the box at mu = ub (the censored rows and the exact
# row both want mu up), p = 0.5, in log sigma
p <- 0.5
ll_box <- function(ls) {
  mu <- ub; s <- exp(ls)
  r <- d$yac[1] - mu
  le <- log(p) + log1p(-p) - log(s) - r * (p - (r < 0)) / s
  cc <- d$yac[-1]
  le + sum(log1p(-p * exp((1 - p) * (cc - mu) / s)))
}
o <- stats::optimize(ll_box, c(-30, 5), maximum = TRUE, tol = 1e-12)
cat(sprintf("box maximum at mu = ub: ll %.6f at log sigma %.5f\n",
            o$objective, o$maximum))
for (ls in c(-3, -5, -10, -20)) cat(sprintf("  ll at log sigma %d: %.4f\n", ls,
                                            ll_box(ls)))
cat("DONE\n")
