# Semantic step 4 of the 0.89.0 consolidation, frmtmb.latent's ?hmm
# clause "diagnose() printing 'No convergence problems detected'": what
# the certificate says of the fit that clause describes, the two-state
# model with a random intercept per state mean, 25 sequences of 30 (probe
# D4 of test-hmm-starts.R, seed 2026), fitted from the cold start.
#   Rscript dev/rel089-ms4-hmmdoc.R <libs separated by ;>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " frmtmb.latent", format(packageVersion("frmtmb.latent")),
    " brms", format(packageVersion("brms")), "\n")
d4_data <- function() {
  set.seed(2026)
  K <- 2L; N <- 25L; Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3); sg <- c(0.6, 0.6); sd_b <- c(0.7, 0.5)
  stat <- local({
    A <- rbind(t(diag(K) - G), 1)
    drop(qr.solve(A, c(rep(0, K), 1)))
  })
  b <- cbind(stats::rnorm(N, 0, sd_b[1L]), stats::rnorm(N, 0, sd_b[2L]))
  d <- do.call(rbind, lapply(seq_len(N), function(g) {
    s <- integer(Tg)
    s[1L] <- sample.int(K, 1L, prob = stat)
    for (t in seq_len(Tg - 1L)) s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
    data.frame(ID = g, t = seq_len(Tg),
               y = stats::rnorm(Tg, mu[s] + b[g, s], sg[s]))
  }))
  d$gf <- factor(d$ID)
  d
}
src <- readLines(file.path("extensions", "frmtmb.latent", "tests",
                           "testthat", "test-hmm-starts.R"))
# the probe's formula and family, as the test file writes them
eval(parse(text = src[grep("^d4_form <- function", src)]))
i <- grep("^d4_fam <- function", src)
eval(parse(text = src[i:(i + 2L)]))
fit <- withCallingHandlers(frm(d4_form(), family = d4_fam(), data = d4_data()),
                           warning = function(w) {
                             cat("WARNING", class(w)[1L], conditionMessage(w), "\n")
                             invokeRestart("muffleWarning")
                           },
                           message = function(m) {
                             cat("MESSAGE", class(m)[1L], conditionMessage(m))
                             invokeRestart("muffleMessage")
                           })
cat("logLik", format(as.numeric(logLik(fit)), digits = 12),
    " code", fit$opt$convergence, "\n")
cat("level", fit$cert$level, " tier", fit$cert$scope$tier,
    " means", fit$cert$scope$means, "\n")
cat("max|grad|", format(max(abs(fit$obj$gr(fit$opt$par))), digits = 6), "\n")
print(diagnose(fit))
cat("MS4 DONE\n")
