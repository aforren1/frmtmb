# Review of lane compoisk (lane build): history and row-order dependence
# of compois()'s warm-started rate solve, cross-model state, and what a
# fit reports past the mode limit.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
cc <- frmtmb:::compois_cache
reset <- function() {
  for (nm in c("recent", "asked", "solve_last")) {
    if (exists(nm, envir = cc, inherits = FALSE)) rm(list = nm, envir = cc)
  }
}
set.seed(515)
n <- 300
x <- rnorm(n)
z <- rnorm(n)
# two data sets: moderate (mean ~ 8, nu ~ 2) and underdispersed near
# whole-number means (nu ~ 40)
mk <- function(b0, nu0) {
  data.frame(x, z, y = draw(exp(b0 + 0.2 * x), nu0))
}
dA <- mk(log(8), 2)
dB <- mk(log(3), 40)
perm <- sample(n)
fA <- bf(y ~ x, nu ~ z)
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1))

for (lab in c("A", "B")) {
  d <- if (lab == "A") dA else dB
  fit <- frm(fA, family = compois(), data = d)
  pstar <- fit$opt$par
  cat(sprintf("\n%s: fit logLik %.10f conv %s par %s\n", lab,
              as.numeric(logLik(fit)), fit$opt$convergence,
              paste(sprintf("%.6g", pstar), collapse = " ")))
  ob <- frm(fA, family = compois(), data = d, dry_run = "objective")$obj
  obp <- frm(fA, family = compois(), data = d[perm, ],
             dry_run = "objective")$obj
  # fresh
  reset(); f0 <- ob$fn(pstar); g0 <- ob$gr(pstar)
  # after a far point (no warm start) and after a near point (warm start)
  reset(); ob$fn(pstar + c(0.3, 0, 0.3, 0)); f1 <- ob$fn(pstar); g1 <- ob$gr(pstar)
  reset(); ob$fn(pstar * (1 + 1e-3)); f2 <- ob$fn(pstar); g2 <- ob$gr(pstar)
  # a path of 30 random near points then pstar
  reset(); set.seed(9)
  for (i in 1:30) ob$fn(pstar + rnorm(4, 0, 0.05))
  f3 <- ob$fn(pstar); g3 <- ob$gr(pstar)
  # permuted rows, fresh and after the same path
  reset(); fp <- obp$fn(pstar); gp <- obp$gr(pstar)
  cat(sprintf("%s fn: fresh %.15g | after far %.3e | after near %.3e | after path %.3e | permuted rows %.3e\n",
              lab, f0, f1 - f0, f2 - f0, f3 - f0, fp - f0))
  cat(sprintf("%s gr rel diff: far %.2e near %.2e path %.2e permuted %.2e\n",
              lab, rel(g1, g0), rel(g2, g0), rel(g3, g0), rel(gp, g0)))
  # whole fit on permuted rows
  fitp <- frm(fA, family = compois(), data = d[perm, ])
  cat(sprintf("%s fit on permuted rows: logLik diff %.3e, max par diff %.3e\n",
              lab, as.numeric(logLik(fitp)) - as.numeric(logLik(fit)),
              max(abs(fitp$opt$par - pstar))))
}

# the solve alone: cold vs warm start, over a grid including the
# staircase (large nu, mean near a whole number)
cat("\nsolve: cold vs warm start\n")
set.seed(11)
m <- c(exp(runif(400, log(0.01), log(500))), 1 + 1e-9, 2 - 1e-9, 3, 5 + 1e-7)
nu <- c(exp(runif(400, log(0.01), log(300))), 200, 200, 300, 150)
cold <- frmtmb:::cmp_solve(log(m), nu)
warm1 <- frmtmb:::cmp_solve(log(m), nu, start = cold + 1e-3 * nu)
warm2 <- frmtmb:::cmp_solve(log(m), nu, start = cold - 0.3)
d1 <- abs(warm1 - cold) / pmax(abs(cold), 1)
d2 <- abs(warm2 - cold) / pmax(abs(cold), 1)
cat(sprintf("max rel diff in llam: warm(+1e-3 nu) %.2e, warm(-0.3) %.2e; NaN cold %d warm %d %d\n",
            max(d1, na.rm = TRUE), max(d2, na.rm = TRUE), sum(is.na(cold)),
            sum(is.na(warm1)), sum(is.na(warm2))))
w <- which.max(pmax(d1, d2))
cat(sprintf("worst at mean %.10g nu %.6g: cold %.17g warm %.17g %.17g\n",
            m[w], nu[w], cold[w], warm1[w], warm2[w]))
# the effect on the log mass of y at mean + 3 sd
fam <- compois()
lpd <- function(ll, mm, nn) {
  y <- round(mm + 3 * sqrt(mm / nn) + 1)
  frmtmb:::cmp_sums(ll, nn, y, y, 0)$val
}
e <- abs(lpd(warm2, m, nu) - lpd(cold, m, nu))
cat(sprintf("max |lpmf(warm) - lpmf(cold)| %.2e at mean %.6g nu %.6g\n",
            max(e, na.rm = TRUE), m[which.max(e)], nu[which.max(e)]))
ord <- order(-e)[1:5]
print(data.frame(mean = m[ord], nu = nu[ord], dlp = e[ord]))

# cross-model: two models of the same row count, interleaved
cat("\ncross-model\n")
obA <- frm(fA, family = compois(), data = dA, dry_run = "objective")$obj
obB <- frm(fA, family = compois(), data = dB, dry_run = "objective")$obj
obC <- frm(bf(y ~ x, shape ~ z), family = "com_poisson", data = dA,
           dry_run = "objective")$obj
reset()
a0 <- obA$fn(obA$par + 0.1); ga0 <- obA$gr(obA$par + 0.1)
b0 <- obB$fn(obB$par + 0.1)
c0 <- obC$fn(obC$par + 0.1); gc0 <- obC$gr(obC$par + 0.1)
for (i in 1:3) {
  b <- obB$fn(obB$par + 0.1 + 0.01 * i)
  a <- obA$fn(obA$par + 0.1); ga <- obA$gr(obA$par + 0.1)
  cc1 <- obC$fn(obC$par + 0.1); gcc <- obC$gr(obC$par + 0.1)
  cat(sprintf("round %d: A fn diff %.3e gr %.2e | C fn diff %.3e gr %.2e\n",
              i, a - a0, rel(ga, ga0), cc1 - c0, rel(gcc, gc0)))
}

# past the mode limit: counts above 1e9
cat("\nmode limit\n")
set.seed(3)
dbig <- data.frame(x = rnorm(30))
dbig$y <- round(2e9 + rnorm(30, 0, sqrt(2e9)))
for (fm in list("com_poisson", compois())) {
  r <- tryCatch({
    ft <- frm(bf(y ~ x), family = fm, data = dbig)
    sprintf("returned: logLik %s conv %s message %s", format(logLik(ft)),
            ft$opt$convergence, ft$opt$message)
  }, error = function(e) paste("ERROR:", conditionMessage(e)),
     warning = function(w) paste("WARNING:", conditionMessage(w)))
  cat(if (is.character(fm)) fm else "compois", ":", r, "\n")
}
cat("RV3 DONE\n")
