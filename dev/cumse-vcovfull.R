# Lane cumse, item 4953: vcov(full = TRUE) of a REML fit with a lost
# parameter. Two designs from the short check of lane sparsese:
#   sd    dev/reviews/sparsese-short-vcovfull.R (100 groups, group sd 0,
#         degree-7 gaussian, seed 1), REML and ML;
#   cor   dev/reviews/sparsese-short-vcovneg.R ((1 + x1 | g), seed 2, the
#         correlation lost at its boundary), REML.
#   Rscript dev/cumse-vcovfull.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "\n")
say <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    cat("W:", substr(conditionMessage(w), 1, 200), "\n")
    invokeRestart("muffleWarning")
  }, message = function(m) {
    cat("M:", substr(conditionMessage(m), 1, 200), "\n")
    invokeRestart("muffleMessage")
  })
}
ng <- 100L
set.seed(1)
n <- 2L * ng
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)))
d$y <- sin(3 * d$x) + stats::rnorm(ng, 0, 0)[d$g] + stats::rnorm(n, 0, 0.3)
for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
for (REML in c(TRUE, FALSE)) {
  cat("== sd design, REML", REML, "\n")
  fit <- say(frm(fo, data = d, REML = REML))
  s <- frmtmb:::sdr_of(fit)
  cat("theta", fit$opt$par[["theta"]], "lost:",
      paste(names(s$se_lost), s$se_lost), "\n")
  cat("vcov(full = TRUE):\n")
  print(say(vcov(fit, full = TRUE)))
  cat("cov_fixed_prop:\n")
  print(s$cov_fixed_prop)
  cat("summary()$random:\n")
  print(say(summary(fit))$random)
}
cat("== cor design, REML\n")
set.seed(2)
ng <- 30L
n <- 300L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)),
                h = factor(sample(rep(seq_len(12), length.out = n))),
                f = factor(rep(c("a", "b"), each = 1, length.out = n)))
for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
ug <- stats::rnorm(ng, 0, 0.5)
sg <- stats::rnorm(ng, 0, 0.4)
uh <- stats::rnorm(12, 0, 0.3)
eta <- sin(3 * d$x) + ug[d$g] + 0.3 * (d$f == "b")
d$y <- eta + sg[d$g] * d$x + stats::rnorm(n, 0, 0.3)
fit <- say(frm(y ~ x1 + x2 + x3 + x4 + x5 + (1 + x1 | g), data = d,
               REML = TRUE))
s <- frmtmb:::sdr_of(fit)
cat("lost:", paste(names(s$se_lost), s$se_lost), " opt par:",
    format(fit$opt$par, digits = 6), "\n")
cat("vcov(full = TRUE):\n")
print(say(vcov(fit, full = TRUE)))
cat("cov_fixed_prop:\n")
print(s$cov_fixed_prop)
cat("summary()$random:\n")
print(say(summary(fit))$random)
cat("summary()$fixed:\n")
print(say(summary(fit))$fixed)
