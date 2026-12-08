# Lane slopes2, item 5643: what joint_cov_inverse()'s memo adds to a
# saved fit, and what vcov() costs, on the review's design (a gaussian
# REML fit of a degree-5 raw polynomial with (1 | g), whose coefficients
# are taped whitened, so the joint covariance has a dense factor):
# 200 groups (607 joint parameters) and 3500 groups (3507).
# The values are saved for dev/slopes2-memocmp.R.
# Usage: Rscript dev/slopes2-memo.R <lib|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/rellib-r28" else
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
mk <- function(seed, n, ng) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(n, 1, 2),
                  g = factor(rep(seq_len(ng), length.out = n)))
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  d$y <- sin(3 * d$x) + stats::rnorm(ng, 0, 0.5)[d$g] + stats::rnorm(n, 0, 0.3)
  d
}
fo <- y ~ x1 + x2 + x3 + x4 + x5 + (1 | g)
kb <- function(x) {
  f <- tempfile(fileext = ".rds")
  saveRDS(x, f)
  on.exit(unlink(f))
  file.size(f) / 1024
}
keep <- list()
for (ng in c(200L, 3500L)) {
  fit <- q(frm(fo, data = mk(1, 2L * ng, ng), family = gaussian(),
               REML = TRUE))
  np <- length(fit$obj$env$par)
  s0 <- kb(fit)
  t1 <- system.time(v1 <- q(vcov(fit)))[["elapsed"]]
  s1 <- kb(fit)
  t2 <- system.time(v2 <- q(vcov(fit, full = TRUE)))[["elapsed"]]
  t3 <- system.time(sm <- q(summary(fit)))[["elapsed"]]
  t4 <- system.time(hy <- q(hypothesis(fit, "x1 + x2 = 0")))[["elapsed"]]
  s2 <- kb(fit)
  t5 <- system.time(v3 <- q(vcov(fit, full = TRUE)))[["elapsed"]]
  cat(sprintf(paste("groups %d, joint parameters %d: RDS %.0f KB fresh, %.0f",
                    "after vcov(), %.0f after vcov(full), summary(),",
                    "hypothesis(); cache %s\n  time vcov() %.2f, vcov(full)",
                    "%.2f (again %.2f), summary() %.2f, hypothesis() %.2f s\n"),
              ng, np, s0, s1, s2,
              paste(sort(ls(fit$cache)), collapse = " "), t1, t2, t5, t3, t4))
  keep[[as.character(ng)]] <- list(v1 = v1, v2 = v2,
                                   se = fixef(fit)[, "Est.Error"],
                                   hy = hy$hypothesis$Est.Error)
}
saveRDS(keep, paste0("dev/rel088-kt/cost2/out/slopes2-memo-", a[1], ".rds"))
cat("END\n")
