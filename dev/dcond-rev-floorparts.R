# Reviewer (d089 dcond): which part of the lane's floor decides on the
# known cases of dev/dcond-rev-instrument.R (parts B and C, x = 1e6 + z):
# fl_e = |v|' E |v| (asymmetry) or fl_d = |c(h) - c(h/2)|, against the
# rounding noise along v (sd over 20 step jitters) and the eigenvalue's
# own error against the AD Hessian (part B).
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 200)
source("dev/dcond-measure-lib.R")
parts <- function(fit, label, Href = NULL) {
  obj <- fit$obj; p0 <- fit$opt$par; np <- length(p0)
  gr <- function(p) as.numeric(obj$gr(p))
  Href <- Href %||% dcond_href(fit, gr, p0)$H
  T_jo <- diag(1 / sqrt(abs(diag(Href))), np)
  for (nm in c("natural", "jacobi_opt")) {
    T <- if (nm == "natural") diag(1, np) else T_jo
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    m <- dcond_fdH(grT, np, 1e-3)
    ev <- eigen(m$H, symmetric = TRUE)
    for (k in seq_len(np)) {
      v <- ev$vectors[, k]; a <- abs(v)
      cs <- function(s) sum(v * (grT(s * v) - grT(-s * v))) / (2 * s)
      fl_e <- sum(a * (m$E %*% a)); fl_d <- abs(cs(1e-3) - cs(5e-4))
      nz <- stats::sd(vapply(1:20, function(j) cs(1e-3 * (1 + j * 1e-3)), 0))
      tv <- drop(T %*% v)
      cat(sprintf("%-28s %-10s k %d lambda %10.3e true %10.3e c(h) %10.3e fl_e %9.2e fl_d %9.2e noise %9.2e -> %s\n",
                  label, nm, k, ev$values[k], sum(tv * (Href %*% tv)), cs(1e-3), fl_e, fl_d, nz,
                  if (abs(ev$values[k]) > max(fl_e, fl_d)) "resolved" else "below"))
    }
  }
}
set.seed(11)
n <- 200
dB <- data.frame(z = rnorm(n)); dB$x <- 1e6 + dB$z
dB$y <- 1 + 0.5 * dB$z + rnorm(n)
fB <- frm(y ~ x, family = gaussian(), data = dB)
parts(fB, "B noRE x=1e6+z (AD ref)", fB$obj$he(fB$opt$par))
set.seed(12)
dC <- data.frame(g = factor(rep(1:30, each = 10)), z = rnorm(300))
dC$y <- 1 + 0.5 * dC$z + rnorm(30, 0, 0.7)[dC$g] + rnorm(300)
dC$x <- 1e6 + dC$z
fC <- frm(y ~ x + (1 | g), family = gaussian(), data = dC)
parts(fC, "C LMM x=1e6+z (Richardson)")
cat("DONE\n")
