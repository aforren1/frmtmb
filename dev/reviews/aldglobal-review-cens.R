# Review of lane aldglobal, items 5 and 6: ald_cens_unbounded() on a
# model WITH a maximum, and a quantile box with sigma ~ z against the
# reference. Rscript dev/reviews/aldglobal-review-cens.R <lane|base>
a <- commandArgs(TRUE)
lib_arg <- a[1]
source("dev/reviews/aldglobal-review-common.R")
show <- function(tag, r) {
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%-40s ERROR %s\n", tag, substr(conditionMessage(f), 1, 160)))
    return(invisible(NULL))
  }
  cat(sprintf("%-40s code %d ll %.6f | %s\n", tag, f$opt$convergence,
              as.numeric(logLik(f)),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  sep <- r$wm[r$wc == "frmtmb_separation"]
  if (length(sep)) cat("   separation:", substr(sep[1], 1, 140), "\n")
  print(round(f$opt$par, 4))
  invisible(f)
}

# (a) one exact row above 79 rows right censored at their minimum, mu ~ 1
set.seed(20261021)
n <- 80
ya <- 1 + stats::rnorm(n)
d <- data.frame(ca = rep("right", n), yac = rep(min(ya), n))
d$ca[1] <- "none"
d$yac[1] <- min(ya) + 1
show("(a) mu ~ 1, no bound", cap(frm(yac | cens(ca) ~ 1,
                                     family = asym_laplace(), data = d)))
# the same with an upper bound on the intercept BELOW the exact row:
# mu cannot reach the exact row, so its density falls to 0 as sigma -> 0
# and the likelihood has a maximum inside the box
ub <- min(ya) + 0.5
f <- show("(a) mu ~ 1, Intercept ub below exact row",
          cap(frm(yac | cens(ca) ~ 1, family = asym_laplace(), data = d,
                  prior = set_prior("", class = "Intercept", ub = ub))))
# direct: the likelihood in the box, profiled by optim over (log sigma,
# logit p) at mu = ub (the censored rows want mu large; the exact row too)
ll_box <- function(t) {
  mu <- ub; s <- exp(t[1]); p <- plogis(t[2])
  r <- d$yac[1] - mu
  le <- log(p) + log1p(-p) - log(s) - r * (p - (r < 0)) / s
  # right censored rows at c below mu: P(Y > c) = 1 - p exp((1-p)(c-mu)/s)
  cc <- d$yac[-1]
  lc <- log1p(-p * exp((1 - p) * (cc - mu) / s))
  le + sum(lc)
}
o <- stats::optim(c(0, 0), function(t) -ll_box(t), control = list(reltol = 1e-14))
cat(sprintf("   box max at mu = ub: ll %.6f at log sigma %.4f, logit p %.4f\n",
            -o$value, o$par[1], o$par[2]))
for (ls in c(-5, -10, -20)) cat(sprintf("   ll at log sigma %d: %.4f\n", ls,
                                        ll_box(c(ls, o$par[2]))))

# (b) mu ~ x with a bound on the slope that keeps the location from
# passing through the exact row above every censoring point? (the
# least-change construction ignores bounds)
set.seed(5)
n <- 60
x <- stats::rnorm(n)
d2 <- data.frame(x = x, cc = "right", y = 0)
d2$y <- -abs(x) - 1          # censoring points
d2$cc[1] <- "none"; d2$x[1] <- 0; d2$y[1] <- 0
show("(b) mu ~ x, no bound", cap(frm(y | cens(cc) ~ x,
                                     family = asym_laplace(), data = d2)))
show("(b) mu ~ x, slope ub -0.5", cap(frm(y | cens(cc) ~ x,
                                          family = asym_laplace(), data = d2,
                                          prior = set_prior("", class = "b",
                                                            ub = -0.5))))

# (c) quantile box with sigma ~ z (bounded quantile constant)
set.seed(9101)
n <- 200
d3 <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
d3$y <- 1 + 0.5 * d3$x + exp(0.8 * d3$z) * stats::rnorm(n)
for (bx in list(c(0.6, 0.8), c(0.05, 0.15), c(0.45, 0.47))) {
  r <- cap(frm(bf(y ~ x, sigma ~ z, quantile ~ 1), family = asym_laplace(),
               data = d3, prior = set_prior("", class = "Intercept",
                                            dpar = "quantile",
                                            lb = qlogis(bx[1]),
                                            ub = qlogis(bx[2]))))
  f <- r$v
  if (inherits(f, "error")) { cat("ERROR", conditionMessage(f), "\n"); next }
  ref <- ref_est(cbind(1, d3$x), d3$y, d3$z, rep(1, n), p_lo = bx[1],
                 p_hi = bx[2])
  judge(sprintf("(c) quantile box [%g, %g]", bx[1], bx[2]), r, ref)
}
cat("DONE\n")
