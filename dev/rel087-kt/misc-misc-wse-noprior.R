# After the full-softmax delta method: the SE of a predicted weight under
# refcat = NA without a prior, against the reference-category fit (the
# same function of the same model). Two data sets: the test's
# (mwse_data(2, 1450)) and the review's (dev/reviews/misc-rv-refcat.R).
# Usage: Rscript misc-wse-noprior.R <out> [lib]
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
nd <- data.frame(x = c(-1, 0, 1))
one <- function(lab, d, K) {
  comps <- rep(list(gaussian()), K)
  th <- lapply(seq_len(K), function(j) {
    stats::as.formula(paste0("theta", j, " ~ x"))
  })
  ws <- character()
  h <- function(w) {
    ws <<- c(ws, substr(conditionMessage(w), 1, 70))
    invokeRestart("muffleWarning")
  }
  f <- withCallingHandlers(frm(do.call(bf, c(list(y ~ 1), th)),
    family = do.call(mixture, c(comps, list(refcat = NA))), data = d),
    warning = h)
  f0 <- frm(do.call(bf, c(list(y ~ 1), th[-K])),
            family = do.call(mixture, comps), data = d)
  for (k in seq_len(K - 1L)) {
    g <- withCallingHandlers(fitted(f, dpar = paste0("theta", k),
                                    newdata = nd), warning = h)
    r <- fitted(f0, dpar = paste0("theta", k), newdata = nd)
    cat(sprintf("%s K=%d theta%d: SE refcat=NA %s | reference %s | ratio %s\n",
                lab, K, k, paste(format(g[, "Est.Error"], digits = 6),
                                 collapse = " "),
                paste(format(r[, "Est.Error"], digits = 6), collapse = " "),
                paste(format(g[, "Est.Error"] / r[, "Est.Error"], digits = 6),
                      collapse = " ")))
  }
  cat("  warnings:", length(ws), "\n")
  for (w in unique(ws)) cat("   ", w, "\n")
}
mk <- function(K, seed) {
  set.seed(seed)
  n <- 400
  x <- stats::rnorm(n)
  eta <- cbind(0, 0.5 + 0.8 * x, if (K == 3) -0.2 - 0.6 * x)
  P <- exp(eta) / rowSums(exp(eta))
  k <- apply(P, 1, function(p) sample.int(K, 1L, prob = p))
  data.frame(x = x, y = stats::rnorm(n, c(-3, 0, 3)[seq_len(K)][k], 0.8))
}
one("test data", mk(2, 1450), 2)
one("test data", mk(3, 3), 3)
set.seed(1450)
n <- 400
x <- rnorm(n)
cls <- rbinom(n, 1, plogis(-0.3 + 0.8 * x))
dr <- data.frame(x = x, y = ifelse(cls == 1, rnorm(n, 4, 1), rnorm(n, 0, 1)))
one("review data", dr, 2)
sink()
