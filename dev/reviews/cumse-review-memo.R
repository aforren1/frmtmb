# Review of lane cumse: joint_cov_inverse()'s memo. Can a reader get a
# stale covariance after update(), a list copy, saveRDS/readRDS, or a
# changed option; and how much does the memo add to a saved fit?
#   Rscript cumse-review-memo.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
mk <- function(seed, n = 400L, ng = 200L) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  d$y <- sin(3 * d$x) + stats::rnorm(ng, 0, 0.5)[d$g] + stats::rnorm(n, 0, 0.3)
  d
}
fo <- y ~ x1 + x2 + x3 + x4 + x5 + (1 | g)
d1 <- mk(1)
d2 <- mk(2)
fit <- q(frm(fo, data = d1, family = gaussian(), REML = TRUE))
f0 <- tempfile(fileext = ".rds"); saveRDS(fit, f0)
v1 <- q(vcov(fit)); vf1 <- q(vcov(fit, full = TRUE))
f1 <- tempfile(fileext = ".rds"); saveRDS(fit, f1)
cat(sprintf("saved size before vcov %.0f KB, after %.0f KB\n",
            file.size(f0) / 1024, file.size(f1) / 1024))
cat("cache entries after vcov:", paste(sort(ls(fit$cache)), collapse = " "),
    "\n")
# update() to other data
fu <- q(update(fit, data = d2))
cat("update shares cache env:", identical(fu$cache, fit$cache), "\n")
vu <- q(vcov(fu))
fresh <- q(frm(fo, data = d2, family = gaussian(), REML = TRUE))
vfr <- q(vcov(fresh))
cat(sprintf("update vs fresh max rel %.3e; update vs original max rel %.3e\n",
            max(abs(vu / vfr - 1)), max(abs(vu / v1 - 1))))
# a list copy whose sdreport is replaced (as a caller that swaps it would):
# the memo must not answer for the old Q
cp <- fit
cp$cache <- fit$cache            # shared, as a list copy shares it
old <- fit$cache$sdr
fit$cache$sdr <- fresh$cache$sdr %||% frmtmb:::sdr_of(fresh)
vs <- q(vcov(fit))
cat(sprintf("swapped sdr: vcov vs fresh max rel %.3e (stale would be %.3e)\n",
            max(abs(vs / vfr - 1)), max(abs(v1 / vfr - 1))))
fit$cache$sdr <- old
vb <- q(vcov(fit))
cat(sprintf("restored sdr: vcov vs first max rel %.3e\n", max(abs(vb / v1 - 1))))
# saveRDS / readRDS
rd <- readRDS(f1)
vr <- q(vcov(rd))
cat(sprintf("readRDS: vcov vs first max rel %.3e, identical %s\n",
            max(abs(vr / v1 - 1)), identical(vr, v1)))
# the option that moves the dense/sparse limit, changed after the memo
options(frmtmb.joint_root_max = 50)
vo <- q(vcov(fit))
fit2 <- q(frm(fo, data = d1, family = gaussian(), REML = TRUE))
vo2 <- q(vcov(fit2))
cat(sprintf(paste("limit 50 after memo: vcov vs first max rel %.3e; a fit",
                  "made under limit 50: vs first %.3e, root rows %d\n"),
            max(abs(vo / v1 - 1)), max(abs(vo2 / v1 - 1)),
            length(attr(frmtmb:::sdr_of(fit2)$joint_root, "rows"))))
f2 <- tempfile(fileext = ".rds"); q(vcov(fit2)); saveRDS(fit2, f2)
cat(sprintf("sparse-route fit saved size after vcov %.0f KB\n",
            file.size(f2) / 1024))
