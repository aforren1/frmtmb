# Review of lane aldglobal, 5178 with a scale model: two responses, one
# with sigma ~ z (quantile estimated) and one y2 ~ x; the joint fit's
# logLik against the two references.
#   Rscript dev/reviews/aldglobal-review-mv.R lane
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
for (s in 1:6) {
  set.seed(9200 + s)
  n <- 200
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + exp(0.8 * d$z) * stats::rnorm(n)
  d$y2 <- 1 + 0.5 * d$x + exp(1.2 * d$z) * stats::rnorm(n)
  r <- cap(frm(bf(y ~ x, sigma ~ z) + bf(y2 ~ x, sigma ~ z, quantile = 0.2) +
                 set_rescor(FALSE), family = asym_laplace(), data = d))
  X <- cbind(1, d$x)
  ref1 <- ref_est(X, d$y, d$z, rep(1, n))
  ref2 <- ref_fixed(X, d$y2, d$z, rep(1, n), 0.2)
  judge(sprintf("mv s%d", s), r, list(ll = ref1$ll + ref2$ll,
                                      edge = ref1$edge || ref2$edge))
}
cat("DONE\n")
