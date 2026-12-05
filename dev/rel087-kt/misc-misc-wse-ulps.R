# test-mixture-weight-se.R's reference-fit comparisons over 20 ulp
# perturbations of y (y * (1 + 2e-15 k)): the largest |SE / reference
# SE - 1| under refcat = NA with and without the normal(0, 5) prior, and
# the largest SE with the prior. Usage: Rscript misc-wse-ulps.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
mk <- function(K, seed) {
  set.seed(seed)
  n <- 400
  x <- stats::rnorm(n)
  eta <- cbind(0, 0.5 + 0.8 * x, if (K == 3) -0.2 - 0.6 * x)
  P <- exp(eta) / rowSums(exp(eta))
  k <- apply(P, 1, function(p) sample.int(K, 1L, prob = p))
  data.frame(x = x, y = stats::rnorm(n, c(-3, 0, 3)[seq_len(K)][k], 0.8))
}
nd <- data.frame(x = c(-1, 0, 1))
for (K in 2:3) {
  d0 <- mk(K, if (K == 2) 1450 else 3)
  comps <- rep(list(gaussian()), K)
  th <- lapply(seq_len(K), function(j) {
    stats::as.formula(paste0("theta", j, " ~ x"))
  })
  pr <- do.call(c, lapply(seq_len(K), function(j) {
    c(set_prior("normal(0, 5)", class = "Intercept",
                dpar = paste0("theta", j)),
      set_prior("normal(0, 5)", class = "b", dpar = paste0("theta", j)))
  }))
  wp <- 0
  wn <- 0
  mx <- 0
  nw <- 0
  for (k in 0:19) {
    d <- d0
    d$y <- d$y * (1 + 2e-15 * k)
    fp <- withCallingHandlers(frm(do.call(bf, c(list(y ~ 1), th)),
      family = do.call(mixture, c(comps, list(refcat = NA))), data = d,
      prior = pr), warning = function(w) {
        nw <<- nw + 1
        invokeRestart("muffleWarning")
      })
    fn <- suppressWarnings(frm(do.call(bf, c(list(y ~ 1), th)),
      family = do.call(mixture, c(comps, list(refcat = NA))), data = d))
    f0 <- frm(do.call(bf, c(list(y ~ 1), th[-K])),
              family = do.call(mixture, comps), data = d)
    for (j in seq_len(K - 1L)) {
      dp <- paste0("theta", j)
      r <- fitted(f0, dpar = dp, newdata = nd)[, "Est.Error"]
      gp <- fitted(fp, dpar = dp, newdata = nd)[, "Est.Error"]
      gn <- fitted(fn, dpar = dp, newdata = nd)[, "Est.Error"]
      wp <- max(wp, abs(gp / r - 1))
      wn <- max(wn, abs(gn / r - 1))
      mx <- max(mx, gp)
    }
  }
  cat(sprintf(paste("K = %d: prior |SE/ref - 1| max %.3e (test 0.02), no",
                    "prior %.3e (test 1e-3), largest SE %.4f, warnings of",
                    "the prior fits %d\n"), K, wp, wn, mx, nw))
}
sink()
