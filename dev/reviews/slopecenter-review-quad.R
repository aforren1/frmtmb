# Review of lane slopecenter: why y ~ x + I(x^2) + (1 + x | g) with x a
# calendar year gets fixef SEs 2.75 times too large on the lane's build.
# Hypothesis: se_reparam_cov() takes outer_re_hessian(), the Hessian
# along outer_re_basis(), which reparameterizes the covariance block
# only, in place of reparam_hessian_refined() along reparam_basis()'s M,
# which also holds the design block of (1, x, x^2). In this session only
# (nothing on disk changes) outer_re_hessian() is replaced by NULL and
# the covariance recomputed.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(numDeriv)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
set.seed(7)
g <- factor(rep(1:20, each = 15))
z <- rnorm(300)
eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, x = 2000 + 3 * z, y = eta + rnorm(300))
m <- mean(d$x); sx <- sd(d$x)
dz <- d; dz$x <- (d$x - m) / sx
for (form in list(y ~ x + I(x^2) + (1 + x | g),
                  y ~ x + I(x^2) + I(x^3) + (1 + x | g))) {
  cat("\n==", deparse(form), "\n")
  fd <- frm(form, data = d, control = frmtmb_control(autoscale = FALSE))
  fz <- frm(form, data = dz)
  ib <- which(names(fz$opt$par) == "beta")
  nb <- length(ib)
  Hz <- numDeriv::jacobian(function(p) fz$obj$gr(p), fz$opt$par,
                           method = "Richardson")
  Vz <- solve((Hz + t(Hz)) / 2)[ib, ib]
  # x^k = sum_j choose(k, j) m^(k-j) s^j xz^j: raw coefs = Ab beta_z
  P <- matrix(0, nb, nb)
  for (k in 0:(nb - 1)) for (j in 0:k) P[k + 1, j + 1] <- choose(k, j) *
    m^(k - j) * sx^j
  Ab <- solve(P)  # xz-basis coefs from raw: beta_z = P' beta_raw
  Ab <- t(solve(P))
  seb <- sqrt(diag(Ab %*% Vz %*% t(Ab)))
  cat("reported fixef SE / Richardson twin:",
      signif(fixef(fd)[, "Est.Error"] / seb, 4), "\n")
  sdr <- ns$sdr_of(fd)
  cat("tier / route:", paste(names(sdr)[grepl("tier|lost|route", names(sdr))],
                             collapse = ","), "\n")
  H <- ns$fit_outer_hessian(fd)$H
  p <- fd$opt$par
  r1 <- ns$se_reparam_cov(fd, H, p)
  M <- ns$reparam_basis(fd$frame, names(p), est = fd$estimates)
  cat("reparam_basis blocks:", paste(vapply(attr(M, "blocks"), `[[`, "",
                                           "kind"), collapse = ","), "\n")
  cat("se_reparam_cov as built: ", if (is.null(r1)) "NULL" else
    signif(sqrt(diag(r1$V))[seq_len(nb)] / seb, 4), "\n")
  orig <- ns$outer_re_hessian
  unlockBinding("outer_re_hessian", ns)
  assign("outer_re_hessian", function(...) NULL, envir = ns)
  r2 <- ns$se_reparam_cov(fd, H, p)
  assign("outer_re_hessian", orig, envir = ns)
  lockBinding("outer_re_hessian", ns)
  cat("se_reparam_cov, outer_re_hessian() off:", if (is.null(r2)) "NULL" else
    signif(sqrt(diag(r2$V))[seq_len(nb)] / seb, 4), "\n")
  h <- ns$outer_re_hessian(fd, p)
  if (!is.null(h)) {
    Dt <- sqrt(diag(h$H))
    ev <- eigen(h$H / outer(Dt, Dt), symmetric = TRUE, only.values = TRUE)$values
    cat("outer_re_hessian(): kappa at unit diagonal", signif(max(ev) / min(ev), 3),
        "\n")
  }
}
