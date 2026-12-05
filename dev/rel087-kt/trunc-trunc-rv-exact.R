# Reviewer of lane trunc: the far windows of test-trunc-tails.R through
# row_lpdf(exact = TRUE), the path log_lik() of draws reads, against the
# test's closed-form references.
#   TRUNC_ARM=lane Rscript dev/reviews/trunc-rv-exact.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
E <- new.env(parent = asNamespace("frmtmb"))
src <- readLines(file.path(wt, "tests/testthat/test-trunc-tails.R"))
# only the definitions, not the test_that() blocks
stop_at <- grep("^test_that", src)[1] - 1L
eval(parse(text = src[seq_len(stop_at)]), envir = E)
for (k in E$tt_cases()) {
  fam <- E$tt_fam(k[[2]])
  av <- list(cens = 2, cens_y2 = k[[5]])
  v0 <- as.numeric(frmtmb:::row_lpdf(fam, k[[4]], k[[4]], k[[3]], av, NULL))
  v1 <- as.numeric(frmtmb:::row_lpdf(fam, k[[4]], k[[4]], k[[3]], av, NULL,
                                     exact = TRUE))
  r <- k[[6]]
  cat(sprintf("%-28s ref %16.10g | objective %9.2e | exact %9.2e\n", k[[1]],
              r, abs(v0 - r) / max(1, abs(r)), abs(v1 - r) / max(1, abs(r))))
}
# a mixture of the closed-form families far up, exact and not
fam <- frmtmb:::as_frmtmb_family(mixture(exponential(), weibull()))
dp <- list(mu1 = 1, mu2 = 1, shape2 = 2, theta1 = 0)
av <- list(cens = 2, cens_y2 = 905)
r <- log(0.5) - 900 + log(-expm1(-5))
for (ex in c(FALSE, TRUE)) {
  v <- as.numeric(frmtmb:::row_lpdf(fam, 900, 900, dp, av, NULL, exact = ex))
  cat(sprintf("mixture(exponential, weibull) (900, 905] exact %-5s rel %9.2e\n",
              ex, abs(v - r) / abs(r)))
}
cat("DONE trunc-rv-exact\n")
