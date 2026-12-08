# Review of lane compoisk (lane build): (1) compois()'s solve from a
# warm start in the staircase region, and the log mass it gives; (2)
# what a fit past the mode limit (counts above 1e9) returns and reports;
# (3) which rows of rv-1 had non-finite derivative scores.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
cs <- frmtmb:::cmp_sums
cat("(1) solve, cold vs warm from the solution at a nearby mean\n")
for (m in c(3, 3 + 1e-6, 2.5)) for (nv in c(10, 30, 60, 100, 300)) {
  cold <- frmtmb:::cmp_solve(log(m), nv)
  for (m0 in c(m * 1.02, m / 1.02, m * 1.3)) {
    st <- frmtmb:::cmp_solve(log(m0), nv)
    warm <- frmtmb:::cmp_solve(log(m), nv, start = st)
    y <- c(floor(m) - 1, floor(m), floor(m) + 1)
    lc <- cs(rep(cold, 3), rep(nv, 3), y, y, rep(0, 3))$val
    lw <- cs(rep(warm, 3), rep(nv, 3), y, y, rep(0, 3))$val
    E <- cs(c(cold, warm), c(nv, nv), c(0, 0), c(-1, -1), c(1, 1), 2L)
    if (abs(warm - cold) > 1e-9 * abs(cold)) {
      cat(sprintf(paste0("mean %.7g nu %g from mean %.4g: llam cold %.10g warm %.10g;",
                         " E %.17g / %.17g; Var/E %.2e; |dlpmf| at y=%s: %s\n"),
                  m, nv, m0, cold, warm, E$der[[1]][1, 1], E$der[[1]][2, 1],
                  E$der[[2]][1, 1] / m, paste(y, collapse = ","),
                  paste(sprintf("%.2e", abs(lw - lc)), collapse = " ")))
    }
  }
}
cat("(1b) the fit's own path: compois on counts near 3 at nu ~ 60\n")
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(77)
n <- 200
d <- data.frame(x = rnorm(n))
d$y <- draw(rep(3.4, n), 8)
cat("y table:", paste(names(table(d$y)), table(d$y), sep = ":", collapse = " "), "\n")
ob <- frm(bf(y ~ 1), family = compois(), data = d, dry_run = "objective")$obj
cc <- frmtmb:::compois_cache
reset <- function() if (exists("solve_last", envir = cc, inherits = FALSE))
  rm("solve_last", envir = cc)
fit <- frm(bf(y ~ 1), family = compois(), data = d)
ps <- fit$opt$par
cat("fit par", ps, "logLik", as.numeric(logLik(fit)), "\n")
for (pp in list(ps, c(log(3), 4), c(log(3), 5), c(log(3), 6))) {
  reset(); f0 <- ob$fn(pp); g0 <- ob$gr(pp)
  reset(); ob$fn(pp + c(0.01, 0.05)); f1 <- ob$fn(pp); g1 <- ob$gr(pp)
  reset(); ob$fn(pp - c(0.01, 0.05)); f2 <- ob$fn(pp); g2 <- ob$gr(pp)
  cat(sprintf("par (%.4g, %.4g): fn cold %.12g, after +step %.2e, after -step %.2e; gr cold %s, +%s, -%s\n",
              pp[1], pp[2], f0, f1 - f0, f2 - f0,
              paste(sprintf("%.6g", g0), collapse = ","),
              paste(sprintf("%.6g", g1), collapse = ","),
              paste(sprintf("%.6g", g2), collapse = ",")))
}

cat("\n(2) counts above 1e9\n")
set.seed(3)
dbig <- data.frame(x = rnorm(30))
dbig$y <- round(2e9 + rnorm(30, 0, sqrt(2e9)))
for (fm in list("com_poisson", compois())) {
  ws <- character()
  ft <- tryCatch(withCallingHandlers(
    frm(bf(y ~ x), family = fm, data = dbig),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
  lab <- if (is.character(fm)) fm else "compois"
  if (inherits(ft, "error")) {
    cat(lab, ": ERROR", conditionMessage(ft), "\n")
  } else {
    cat(sprintf("%s: returned; logLik %s; convergence %s; message '%s'; par %s\n",
                lab, format(as.numeric(logLik(ft))), ft$opt$convergence,
                ft$opt$message, paste(signif(ft$opt$par, 6), collapse = " ")))
    s <- tryCatch(capture.output(print(ft)), error = function(e) conditionMessage(e))
    cat("  print:", head(s, 12), sep = "\n  ")
  }
  cat("  warnings:", unique(ws), sep = "\n   ")
  if (!is.character(fm)) break
}
# compois(): one objective at the start values, 3 rows, under a time limit
for (k in c(1, 3)) {
  d3 <- dbig[seq_len(k), , drop = FALSE]
  ob3 <- frm(bf(y ~ 1), family = compois(), data = d3, dry_run = "objective")$obj
  t0 <- proc.time()[[3]]
  setTimeLimit(elapsed = 240, transient = TRUE)
  v <- tryCatch(ob3$fn(ob3$par), error = function(e) paste("stopped:", conditionMessage(e)))
  setTimeLimit()
  cat(sprintf("compois, %d row(s) near 2e9: one objective at the start -> %s after %.1f s\n",
              k, format(v), proc.time()[[3]] - t0))
  t0 <- proc.time()[[3]]
  setTimeLimit(elapsed = 240, transient = TRUE)
  v <- tryCatch(frmtmb:::cmp_solve(log(2e9), 1), error = function(e) paste("stopped:", conditionMessage(e)))
  setTimeLimit()
  cat(sprintf("  cmp_solve(log(2e9), nu = 1) -> %s after %.1f s\n", format(v),
              proc.time()[[3]] - t0))
}

cat("\n(3) rv-1 rows with non-finite derivative scores\n")
A <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews/compoisk-rv-out/rv1-A.rds")
mu <- A$mu; nu <- A$nu; n <- length(mu)
r <- cs(nu * log(mu), nu, numeric(n), rep(-1, n), rep(1, n), 4L)
bad <- which(!is.finite(rowSums(do.call(cbind, r$der))) |
               apply(abs(r$der[[2]]), 1, max) == 0)
for (i in bad) {
  cat(sprintf("mu %.4g nu %.4g: logZ %.6g d1 %s d2 %s nonfinite %d\n", mu[i], nu[i],
              r$val[i], paste(sprintf("%.3g", r$der[[1]][i, ]), collapse = ","),
              paste(sprintf("%.3g", r$der[[2]][i, ]), collapse = ","),
              sum(!is.finite(unlist(lapply(r$der, function(v) v[i, ]))))))
}
cat("RV7 DONE\n")
