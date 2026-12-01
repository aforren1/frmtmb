# Short review of aldglobal fix round 1, finding 5: the review's case
# (dev/reviews/aldglobal-review-held.R) with the new `free =` argument,
# as ald_polish() passes it (the free smooth parameters).
#   Rscript dev/reviews/aldglobal-short-held.R
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
ns <- asNamespace("frmtmb")
set.seed(611)
n <- 400
x1 <- stats::rnorm(n)
x2 <- x1 + 0.1 * stats::rnorm(n)
y <- ifelse(stats::runif(n) < stats::plogis(-1 + 0.8 * x1 - 0.4 * x2), 0,
            brms::rasym_laplace(n, 1, 1, 0.5))
d <- data.frame(y = y, x1 = x1, x2 = x2)
f <- suppressWarnings(frm(bf(y ~ 1, zi ~ x1 + x2, quantile = 0.5),
                          family = zero_inflated_asym_laplace(), data = d))
nm <- ns$outer_par_names(f)
par <- f$opt$par
j <- which(nm == "zi_x1")
smooth <- which(nm %in% c("sigma_(Intercept)", "zi_(Intercept)", "zi_x2"))
zfree <- which(grepl("^zi_", nm) & nm != "zi_x1")
fn <- function(p) f$obj$fn(p)
tol <- 2e-5
for (delta in c(0, 0.005, 0.01, 0.02, 0.05)) {
  q <- par
  q[j] <- par[j] - delta
  if (delta > 0) {
    o <- stats::nlminb(q[zfree], function(v) { q[zfree] <- v; fn(q) })
    q[zfree] <- o$par
  }
  ok <- ns$ald_held_ok(f$obj, q, j, integer(0), tol, free = smooth)
  gain <- fn(q) - fn(par)
  cat(sprintf("delta %.3f: true gain %.3e (%.1f x tol) -> %s\n", delta, gain,
              gain / tol, if (is.null(ok)) "NULL (passes)" else ok))
}
# the held parameter at an UPPER bound below its optimum (outward
# gradient): must pass
q <- par; q[j] <- par[j] - 0.05
o <- stats::nlminb(q[zfree], function(v) { q[zfree] <- v; fn(q) })
q[zfree] <- o$par
ok <- ns$ald_held_ok(f$obj, q, integer(0), j, tol, free = smooth)
cat("upper bound below the optimum (outward gradient):", if (is.null(ok)) "NULL (passes)" else ok,
    "\n")
cat("DONE\n")
