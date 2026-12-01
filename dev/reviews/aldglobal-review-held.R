# Review of lane aldglobal, item 6: ald_held_ok() reads the gain of a
# step back into the box from the diagonal H[j, j], with the other smooth
# parameters held. With a free parameter correlated with the held one,
# the gain of the step that moves both is g^2 / (2 S), S the Schur
# complement, larger by 1 / (1 - rho^2). A ZI-ALD fit with zi ~ x1 + x2,
# corr(x1, x2) about 0.995: zi_x1 is put at a pretend bound below
# its optimum (a lower bound with the optimum inside the box), the rest re-optimized with it held (the state ald_local()
# leaves), and ald_held_ok() is asked whether the likelihood rises into
# the box. Rscript dev/reviews/aldglobal-review-held.R lane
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
print(nm)
par <- f$opt$par
j <- which(nm == "zi_x1")
free <- which(grepl("^zi_", nm) & nm != "zi_x1")
fn <- function(p) f$obj$fn(p)
H <- ns$obj_he_cached(f$obj, par)
rho <- stats::cov2cor(solve(H[c(j, free), c(j, free)]))[1, 2]
cat(sprintf("corr of zi_x1 with zi_x2 in the inverse Hessian: %.4f\n", rho))
tol <- 2e-5
for (delta in c(0.02, 0.05, 0.1)) {
  q <- par
  q[j] <- par[j] - delta          # pretend LOWER bound below the optimum
  o <- stats::nlminb(q[free], function(v) { q[free] <- v; fn(q) })
  q[free] <- o$par
  ok <- ns$ald_held_ok(f$obj, q, j, integer(0), tol)
  gain <- fn(q) - fn(par)          # what freeing zi_x1 gains
  g <- drop(f$obj$gr(q))[j]
  Hq <- ns$obj_he_cached(f$obj, q)
  cat(sprintf(paste0("delta %.2f: gradient %.4g, 1-D gain %.3e, Schur gain ",
                     "%.3e, true gain %.3e (tol %.0e) -> ald_held_ok %s\n"),
              delta, g, g^2 / (2 * Hq[j, j]),
              g^2 / (2 * (Hq[j, j] - Hq[j, free] %*% solve(Hq[free, free],
                                                         Hq[free, j]))),
              gain, tol, if (is.null(ok)) "NULL (passes)" else ok))
}
cat("DONE\n")
