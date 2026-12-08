# Review of lane compoisk: frmtmb's com_poisson log mass against brms
# 2.24.0's own R functions (brms:::dcom_poisson) on a random grid, and
# Rmpfr at 128 bits at the worst disagreements to say which is right.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
cat("frmtmb", format(packageVersion("frmtmb")), "brms",
    format(packageVersion("brms")), "Rmpfr", format(packageVersion("Rmpfr")), "\n")
set.seed(2024)
N <- 1200
mu <- exp(runif(N, log(1e-3), log(1e6)))
sh <- exp(runif(N, log(1e-4), log(1e3)))
sd <- sqrt(pmax(mu, 1) / sh)
keep <- sd < 3e3
mu <- mu[keep]; sh <- sh[keep]; sd <- sd[keep]
k <- sample(c(-3, 0, 2, 6), length(mu), replace = TRUE)
y <- pmax(0, round(floor(mu) + k * sd))
fr <- frmtmb:::cmp_sums(sh * log(mu), sh, y, y, rep(0, length(y)))$val
br <- vapply(seq_along(mu), function(i) {
  tryCatch(brms:::dcom_poisson(y[i], mu[i], sh[i], log = TRUE),
           error = function(e) NA_real_)
}, 0)
appr <- log(mu) + log(sh) >= log(200) & log(mu) - log(sh) >= log(50)
rd <- abs(fr - br) / pmax(abs(br), 1)
cat(sprintf("points %d, brms errors %d (all outside approx: %s), frmtmb NaN %d\n",
            length(mu), sum(is.na(br)), all(!appr[is.na(br)]), sum(is.na(fr))))
for (a in c(TRUE, FALSE)) {
  i <- which(appr == a & is.finite(rd))
  cat(sprintf("brms %-6s n %4d: max rel |frmtmb - brms| %.2e, median %.2e, > 1e-10: %d\n",
              if (a) "approx" else "sum", length(i), max(rd[i]), median(rd[i]),
              sum(rd[i] > 1e-10)))
}
cat("brms errors at (mu, shape, sd):\n")
ie <- which(is.na(br))
print(head(data.frame(mu = mu[ie], shape = sh[ie], sd = sd[ie]), 8))

# Rmpfr at the worst 12 disagreements
B <- 128
mp_lpmf <- function(m, s, yy) {
  llam <- s * log(mpfr(m, B))
  md <- floor(m)
  sdd <- sqrt(max(m, 1) / s)
  lo <- max(0, floor(md - 14 * sdd - 50))
  hi <- ceiling(md + 14 * sdd + 50 + 200 / s)
  # extend until the end weights are exp(-120) of the max
  lwd <- function(j) j * asNumeric(llam) - s * lgamma(j + 1)
  while (lwd(hi) > lwd(md) - 120 || asNumeric(llam) - s * log(hi + 1) > 0)
    hi <- hi + ceiling(4 * sdd) + 10
  while (lo > 0 && lwd(lo) > lwd(md) - 120) lo <- max(0, lo - ceiling(4 * sdd) - 10)
  tot <- mpfr(0, B)
  mx <- lwd(md)
  for (st in seq(lo, hi, by = 20000)) {
    j <- mpfr(st:min(hi, st + 19999), B)
    tot <- tot + sum(exp(j * llam - s * lgamma(j + 1) - mx))
  }
  asNumeric(yy * llam - s * lgamma(mpfr(yy + 1, B)) - (mx + log(tot)))
}
ord <- order(-ifelse(is.finite(rd), rd, -1))[1:12]
res <- t(vapply(ord, function(i) {
  ref <- mp_lpmf(mu[i], sh[i], y[i])
  c(mu[i], sh[i], y[i], appr[i], abs(fr[i] - ref) / max(abs(ref), 1),
    abs(br[i] - ref) / max(abs(ref), 1))
}, numeric(6)))
colnames(res) <- c("mu", "shape", "y", "brms_approx", "frmtmb_err", "brms_err")
print(signif(as.data.frame(res), 4))
cat("RV4 DONE\n")
