# Lane seremeas, consolidation diagnosis: frmtmb.sample's test-flat-prior.R
# fit y ~ x + (1 + x + z | g) (fp_data(), seed 5, 8 groups of 6). What the
# check does on it, the Richardson Hessian of the objective's gradient at
# the estimate, the objective along its smallest eigenvector, and the
# profile of the objective in each theta (the others re-optimized).
#   Rscript dev/seremeas-fp.R <lib: r27|r28|lane> [twin]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
twin <- "twin" %in% a
lib <- switch(arm,
              r27 = "C:/Users/adf44/source/r/rellib-r27",
              r28 = "C:/Users/adf44/source/r/rellib-r28",
              lane = c("C:/Users/adf44/source/r/wt-seremeas-lib",
                       "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "arm", arm, "twin", twin, "\n")
set.seed(5)
G <- 8; n <- 6
d <- data.frame(g = factor(rep(seq_len(G), each = n)),
                t = rep(seq_len(n), G), x = stats::rnorm(G * n),
                z = stats::rnorm(G * n))
d$y <- 1 + 0.5 * d$x + stats::rnorm(G, 0, 0.5)[d$g] + stats::rnorm(G * n)
if (twin) {
  # the same model in other coordinates of the slopes: x and z shifted and
  # scaled, which maps the covariance of (1, x, z) linearly
  d$x <- (d$x - 0.7) * 2.5
  d$z <- (d$z + 0.4) / 1.7
}
w <- character(0)
fit <- withCallingHandlers(frm(y ~ x + (1 + x + z | g), data = d),
  warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
  message = function(x) { w <<- c(w, paste("M:", conditionMessage(x))); invokeRestart("muffleMessage") })
cat(paste0("  cond: ", substr(w, 1, 200)), sep = "\n")
s <- frmtmb:::sdr_of(fit)
p <- fit$opt$par
nm <- frmtmb:::outer_par_names(fit)
cat("code", fit$opt$convergence, " objective", sprintf("%.10f", fit$opt$objective), "\n")
cat("par", paste(nm, sprintf("%.5g", p)), "\n")
cat("lost [", paste(names(s$se_lost), s$se_lost), "] remeasured [",
    paste(s$se_axis$rows, collapse = ","), "]\n")
cat("SE", paste(nm, sprintf("%.5g", sqrt(diag(s$cov.fixed)))), "\n")
h <- fit$cache$hessian_fixed
cat("FD H diag", sprintf("%.4g", diag(h$H)), "\nFD noise rowmax",
    sprintf("%.3g", apply(abs(h$E), 1, max)), "\n")
gr <- function(x) as.numeric(fit$obj$gr(x))
fn <- function(x) as.numeric(fit$obj$fn(x))
for (st in c(1e-3, 1e-2)) {
  J <- numDeriv::jacobian(gr, p, method = "Richardson",
                          method.args = list(d = st, r = 6))
  R <- (J + t(J)) / 2
  e <- eigen(R, symmetric = TRUE)
  cat(sprintf("Richardson (d = %g) eigenvalues %s\n", st,
              paste(sprintf("%.4g", e$values), collapse = " ")))
  v <- e$vectors[, ncol(R)]
  cat("  smallest eigenvector", paste(nm, sprintf("%.3f", v)), "\n")
}
fn(p)
f0 <- fn(p)
cat("objective along the smallest eigenvector (f(p + t v) - f(p)):\n")
for (t in c(-3, -1, -0.3, -0.1, 0.1, 0.3, 1, 3)) {
  cat(sprintf("  t %5.1f: %.6g\n", t, fn(p + t * v) - f0))
}
# profile of each theta: the others re-optimized from the estimate
th <- which(names(p) == "theta")
for (j in th) {
  out <- character(0)
  for (dl in c(-3, -1, -0.3, 0.3, 1, 3)) {
    q0 <- p[-j]
    pf <- function(q) { x <- p; x[-j] <- q; x[j] <- p[j] + dl; fn(x) }
    pg <- function(q) { x <- p; x[-j] <- q; x[j] <- p[j] + dl; gr(x)[-j] }
    o <- tryCatch(suppressWarnings(stats::nlminb(q0, pf, pg)),
                  error = function(e) NULL)
    out <- c(out, sprintf("%+.1f:%s", dl,
                          if (is.null(o)) "NA" else sprintf("%.5g", o$objective - f0)))
  }
  cat(sprintf("profile %s (at %.4g): %s\n", nm[j], p[j], paste(out, collapse = " ")))
}
fn(p)
cat("DONE\n")
