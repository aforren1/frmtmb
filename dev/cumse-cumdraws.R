# Lane cumse, item 4915: the cumulative REML fit of seed 2 (30 groups of 10
# rows, degree-5 raw polynomial) against the same model without the group
# term, over 20 draws that move the covariate by k * 2e-15 of itself, as
# the test in test-se-reparam-reml.R does. Per draw: what was lost, and the
# largest |a / b - 1| of fitted()'s Est.Error (in-sample, new rows) and of
# summary()'s coefficient and threshold Est.Error.
#   Rscript dev/cumse-cumdraws.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(2)
d0 <- data.frame(x = stats::runif(300, 1, 2),
                 g = factor(rep(1:30, length.out = 300)),
                 f = factor(rep(c("a", "b"), length.out = 300)))
eta <- sin(3 * d0$x) + stats::rnorm(30, 0, 0.5)[d0$g] + 0.3 * (d0$f == "b")
invisible(stats::rnorm(300, 0, 0.3))
d0$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                    labels = c("lo", "mid", "hi")), ordered = TRUE)
rows <- c(1:6, 151:156)
rel <- function(a, b) max(abs(a / b - 1))
for (k in 0:19) {
  d <- d0
  d$x <- d0$x * (1 + 2e-15 * k)
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  nd <- d[rows, ]
  fit <- q(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g), data = d,
               family = cumulative(), REML = TRUE))
  ref <- q(frm(yc ~ x1 + x2 + x3 + x4 + x5, data = d,
               family = cumulative(), REML = TRUE))
  s <- frmtmb:::sdr_of(fit)
  fi <- q(fitted(fit))[, "Est.Error", ]
  ri <- q(fitted(ref))[, "Est.Error", ]
  fn <- q(fitted(fit, newdata = nd))[, "Est.Error", ]
  rn <- q(fitted(ref, newdata = nd))[, "Est.Error", ]
  sa <- q(summary(fit))$fixed[, "Est.Error"]
  sb <- q(summary(ref))$fixed[, "Est.Error"]
  cat(sprintf(paste0("k %2d  log sd %9.3f  lost [%s]  in-sample %.3e  new %.3e",
                     "  summary %.3e  max fitted %.4f\n"),
              k, fit$opt$par[["theta"]],
              paste(names(s$se_lost), s$se_lost), rel(fi, ri), rel(fn, rn),
              rel(sa, sb), max(fi)))
}
