# Reviewer of lane smallsilent, items 6062 and 6084: the GEV's tape
# lpdf, cdf and lccdf, with gradient and Hessian in (mu, log sigma,
# log1p xi), against a 256-bit Rmpfr reference (central differences
# for the derivatives), over xi near 0, negative and positive, and x
# across the range. Then the exact-tie Hessian of ad_min_far(), and two
# censored fits saved for a base/lane compare.
#   Rscript smallsilent-rv-gev.R <lane|base>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(Rmpfr)})
D <- "C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews"
cat("arm", arm, "lib", dirname(find.package("frmtmb")), "\n")
P <- 512
fam <- gen_extreme_value()
mk <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = expm1(p[3]),
                       .eta_mu = p[1], .eta_sigma = p[2], .eta_xi = p[3])
tape_all <- function(slot, y, p0) {
  tp <- RTMB::MakeTape(function(p) fam[[slot]](y, mk(p), list()), p0)
  list(v = tp(p0), g = as.vector(tp$jacobian(p0)),
       h = matrix(tp$jacfun()$jacobian(p0), 3))
}
# the reference, as an mpfr function of the three linear predictors
ref_f <- function(slot, y, p) {
  mu <- p[[1]]; ls <- p[[2]]; ex <- p[[3]]
  xi <- expm1(ex)
  x <- (y - mu) / exp(ls)
  h <- if (asNumeric(xi) == 0 && asNumeric(abs(ex)) == 0) x else
    log1p(xi * x) / xi
  switch(slot,
         lpdf = -ls - log1p(xi * x) - h - exp(-h),
         cdf = exp(-exp(-h)),
         lccdf = log(-expm1(-exp(-h))))
}
ref_all <- function(slot, y, p0) {
  pm <- lapply(p0, mpfr, precBits = P)
  ym <- mpfr(y, P)
  v <- ref_f(slot, ym, pm)
  e1 <- mpfr(1e-30, P)
  g <- vapply(1:3, function(k) {
    pp <- pm; pq <- pm
    pp[[k]] <- pp[[k]] + e1; pq[[k]] <- pq[[k]] - e1
    asNumeric((ref_f(slot, ym, pp) - ref_f(slot, ym, pq)) / (2 * e1))
  }, 1)
  e2 <- mpfr(1e-18, P)
  H <- matrix(0, 3, 3)
  for (i in 1:3) for (j in 1:3) {
    sh <- function(si, sj) {
      pp <- pm
      pp[[i]] <- pp[[i]] + si * e2
      pp[[j]] <- pp[[j]] + sj * e2
      ref_f(slot, ym, pp)
    }
    H[i, j] <- asNumeric((sh(1, 1) - sh(1, -1) - sh(-1, 1) + sh(-1, -1)) /
                           (4 * e2 * e2))
  }
  list(v = asNumeric(v), g = g, h = H)
}
xis <- c(-0.9, -0.5, -0.1, -1e-4, -1e-8, 0, 1e-8, 1e-4, 0.1, 0.5, 1, 2)
xs <- c(-1e40, -1e20, -1e19, -1e17, -1e16, -1e10, -1e3, -30, -5, -1, -0.1,
        0, 0.1, 1, 5, 30, 700, 745, 1e3, 1e10, 1e16, 1e17, 1e19, 1e20, 1e40)
rel <- function(a, b, sc = abs(b)) ifelse(a == b, 0, abs(a - b) / sc)
rows <- list()
for (xi in xis) for (x in xs) {
  t <- 1 + xi * x
  if (!(t > 1e-6)) next
  p0 <- c(0, 0, log1p(xi))
  for (slot in c("lpdf", "cdf", "lccdf")) {
    tv <- tape_all(slot, x, p0)
    rv <- ref_all(slot, x, p0)
    # derivatives relative to the row's largest entry
    gs <- max(abs(rv$g)); hs <- max(abs(rv$h))
    rows[[length(rows) + 1L]] <- data.frame(
      xi = xi, x = x, slot = slot, tape = tv$v, ref = rv$v,
      ev = rel(tv$v, rv$v, pmax(abs(rv$v), 1e-300)),
      eg = if (!is.finite(gs)) NA_real_ else if (gs > 0) max(rel(tv$g, rv$g, gs)) else max(abs(tv$g)),
      eh = if (!is.finite(hs)) NA_real_ else if (hs > 0) max(rel(tv$h, rv$h, hs)) else max(abs(tv$h)),
      fin = all(is.finite(c(tv$v, tv$g, tv$h))))
  }
}
res <- do.call(rbind, rows)
for (s in c("lpdf", "cdf", "lccdf")) {
  r <- res[res$slot == s, ]
  cat(sprintf(paste("GEV %-5s rows %d nonfinite %d value off>1e-9 %d",
                    "grad off>1e-6 %d hess off>1e-5 %d | max ev %.2e",
                    "max eg %.2e max eh %.2e\n"),
              s, nrow(r), sum(!r$fin), sum(r$ev > 1e-9, na.rm = TRUE),
              sum(r$eg > 1e-6, na.rm = TRUE), sum(r$eh > 1e-5, na.rm = TRUE),
              max(r$ev[r$fin], na.rm = TRUE), max(r$eg[r$fin], na.rm = TRUE), max(r$eh[r$fin], na.rm = TRUE)))
  cat("  rows whose reference derivative is not finite:", sum(is.na(r$eg) | is.na(r$eh)), "
")
}
bad <- res[which(!res$fin | res$ev > 1e-9 | res$eg > 1e-6 | res$eh > 1e-5 | is.na(res$eg)), ]
cat("rows off or nonfinite:\n")
print(utils::head(bad[order(-bad$ev), ], 60), digits = 4)
# the exact tie xi x = 1, identity link on xi so the product is exact
fi <- gen_extreme_value(link_xi = "identity")
for (k in c(40, 166, 340, 346, 360)) {
  xi <- 2^-k; x <- 2^k
  p0 <- c(0, 0, xi)
  mk2 <- function(p) list(mu = p[1], sigma = exp(p[2]), xi = p[3],
                          .eta_mu = p[1], .eta_sigma = p[2], .eta_xi = p[3])
  for (slot in c("lpdf", "cdf", "lccdf")) {
    tp <- RTMB::MakeTape(function(p) fi[[slot]](x, mk2(p), list()), p0)
    h <- tp$jacfun()$jacobian(p0)
    g <- tp$jacobian(p0)
    cat(sprintf("TIE xi 2^-%d %-5s value %.10g grad finite %s hess nonfinite %d max|hess| %.3g\n",
                k, slot, tp(p0), all(is.finite(g)), sum(!is.finite(h)),
                max(abs(h[is.finite(h)]))))
  }
}
if (exists("ad_min_far", asNamespace("frmtmb"))) {
  amf <- get("ad_min_far", asNamespace("frmtmb"))
  for (m in c(1, 0.69, 700)) {
    tp <- RTMB::MakeTape(function(p) amf(p[1], m), m)
    cat(sprintf("AD_MIN_FAR tie at m %g: value %g grad %g hessian %g\n", m,
                tp(m), tp$jacobian(m), tp$jacfun()$jacobian(m)))
    for (dx in c(2.2e-16, 1e-10, 1e-3)) {
      xx <- m * (1 + dx)
      cat(sprintf("AD_MIN_FAR m %g x m(1+%g): grad %.3g hessian %.3g\n", m, dx,
                  tp$jacobian(xx), tp$jacfun()$jacobian(xx)))
    }
  }
}
# censored fits the old form handled: saved for a base/lane compare
set.seed(7)
n <- 300
dd <- data.frame(x = rnorm(n))
dd$y <- evd::rgev(n, loc = 1 + 0.5 * dd$x, scale = 1.3, shape = 0.15)
dd$c <- ifelse(dd$y > quantile(dd$y, 0.85), "right",
               ifelse(dd$y < quantile(dd$y, 0.05), "left", "none"))
dd$yr <- exp(dd$y / 4)
fits <- list(
  gev_cens = frm(bf(y | cens(c) ~ x), family = gen_extreme_value(), data = dd),
  gev_plain = frm(bf(y ~ x), family = gen_extreme_value(), data = dd),
  fre_cens = frm(bf(yr | cens(c) ~ x), family = frechet(), data = dd))
fs <- lapply(fits, function(f) list(par = f$opt$par, ll = as.numeric(logLik(f)),
                                     conv = f$opt$convergence,
                                     se = tryCatch(sqrt(diag(vcov(f))),
                                                   error = function(e) NA)))
saveRDS(fs, file.path(D, paste0("smallsilent-rv-gevfits-", arm, ".rds")))
for (nm in names(fs)) cat(sprintf("FIT %-9s logLik %.10f conv %d\n", nm,
                                  fs[[nm]]$ll, fs[[nm]]$conv))
ob <- file.path(D, "smallsilent-rv-gevfits-base.rds")
if (arm == "lane" && file.exists(ob)) {
  b <- readRDS(ob)
  for (nm in names(fs)) {
    cat(sprintf("FITCMP %-9s par identical %s ll identical %s se identical %s max par diff %.3g\n",
                nm, identical(fs[[nm]]$par, b[[nm]]$par),
                identical(fs[[nm]]$ll, b[[nm]]$ll),
                identical(fs[[nm]]$se, b[[nm]]$se),
                max(abs(fs[[nm]]$par - b[[nm]]$par))))
  }
}
cat("done\n")
