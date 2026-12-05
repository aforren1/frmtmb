# Reviewer probe D (lane compois): windows of small mass in the LOWER
# tail (left-censoring under trunc(lb), interval censoring below the
# mode), where log_window_two() takes S(lo) - S(hi) and so needs log S
# near 0 to relative accuracy. RV_ARM=before runs the base build.
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
cat("arm", arm, "lib:", dirname(find.package("frmtmb")), "frmtmb", format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
lse <- function(v) { v <- v[is.finite(v)]; if (!length(v)) return(-Inf); m <- max(v); m + log(sum(exp(v - m))) }
cref <- function(mu, nu) {
  K <- ceiling(mu + 80 * sqrt(mu / nu + 1) + 300); y <- 0:K; lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) { lw <- y * ll - lg; sum(y * exp(lw - lse(lw))) }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40), tol = 1e-15)$root
  lw <- y * ll - lg; list(y = y, lp = lw - lse(lw))
}
mref <- function(mu, s) {
  K <- ceiling(mu + 80 * sqrt(mu / s + 1) + 300); y <- 0:K
  lw <- s * (y * log(mu) - lgamma(y + 1)); list(y = y, lp = lw - lse(lw))
}
win <- function(r, lo, hi) lse(r$lp[r$y > lo & r$y <= hi])
cases <- list(
  # family, dpars, Y, aterms, window (lo, hi] of the numerator, normalizer window
  list("left y=1 lb=1 ub=16", 1, list(cens = -1, trunc_lb = 1, trunc_ub = 16), c(0, 1), c(0, 16)),
  list("left y=2 lb=1",       2, list(cens = -1, trunc_lb = 1), c(0, 2), c(0, Inf)),
  list("interval (0,1]",      0, list(cens = 2, cens_y2 = 1), c(0, 1), NULL),
  list("interval (1,3]",      1, list(cens = 2, cens_y2 = 3), c(1, 3), NULL),
  list("trunc lb=1 ub=2, y=1", 1, list(trunc_lb = 1, trunc_ub = 2), c(0, 1), c(0, 2))
)
run <- function(fam, dp, r, label) {
  for (cs in cases) {
    got <- tryCatch(as.numeric(frmtmb::row_lpdf(fam, cs[[2]], cs[[2]], dp, cs[[3]], NULL, exact = TRUE)),
                    error = function(e) NA)
    ref <- win(r, cs[[4]][1], cs[[4]][2]) - (if (is.null(cs[[5]])) 0 else win(r, cs[[5]][1], cs[[5]][2]))
    if (cs[[1]] == "trunc lb=1 ub=2, y=1") ref <- r$lp[2] - win(r, 0, 2)
    cat(sprintf("%-14s %-22s frmtmb %14.6f ref %14.6f diff %.2e\n", label, cs[[1]], got, ref, got - ref))
  }
}
for (p in list(c(5, 50), c(20, 3), c(8, 10), c(3, 2))) {
  r <- cref(p[1], p[2])
  run(compois(), list(mu = p[1], nu = p[2]), r, sprintf("cp(%g,%g)", p[1], p[2]))
  if (arm == "after") {
    r2 <- mref(p[1], p[2])
    run(brmsfamily("com_poisson"), list(mu = p[1], shape = p[2]), r2, sprintf("cmp(%g,%g)", p[1], p[2]))
  }
}
cat("\n== log S at q below the mode: relative error of S's complement, F(q) = 1 - S(q)\n")
for (p in list(c(5, 50), c(20, 3))) {
  r <- cref(p[1], p[2])
  for (q in 0:3) {
    cd <- frmtmb:::compois_cdf_log(q, p[1], p[2])
    rF <- lse(r$lp[r$y <= q])
    cat(sprintf("compois(%g,%g) q %d: log(-lS) %.6f vs ref log F %.6f (lF %.6f)\n", p[1], p[2], q,
                log(-cd$lS), rF, cd$lF))
  }
}
cat("\n== a fit: left-censored rows under trunc(lb = 1), concentrated counts\n")
set.seed(4)
n <- 200
y <- vapply(1:n, function(i) { k <- 0:40; lw <- 20 * (k * log(6) - lgamma(k + 1)); sample(k, 1, prob = exp(lw - max(lw))) }, 0)
d <- data.frame(y = pmax(y, 1), cc = 0L)
d$cc[1:5] <- -1L; d$y[1:5] <- 1
f <- tryCatch(frm(y | cens(cc) + trunc(lb = 1) ~ 1, family = compois(), data = d), error = function(e) conditionMessage(e))
if (is.character(f)) cat("fit error:", f, "\n") else {
  cat("fit compois: ll", as.numeric(logLik(f)), " estimates", fixef(f)[, 1], "\n")
  print(fixef(f))
}
cat("DONE\n")
