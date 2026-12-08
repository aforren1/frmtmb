.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
set.seed(1)
n <- 300L
ng <- 30L
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng),
                                                     length.out = n)))
d$g2 <- factor(paste0("h", d$g))
d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] + stats::rnorm(n, 0, 0.5)
fit <- suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2), data = d))
sdr <- frmtmb:::sdr_of(fit)
cat("cov_fixed_prop null:", is.null(sdr$cov_fixed_prop), "\n")
Q <- frmtmb:::joint_precision(fit)
cat("Q null:", is.null(Q), "\n")
jc <- frmtmb:::get_joint_cov(fit)
cat("repaired:", jc$repaired, " null dim:", dim(jc$null), "\n")
print(table(names(fit$obj$env$par)))
if (!is.null(jc$null)) print(summary(abs(jc$null[names(fit$obj$env$par) == "b", 1])))
cat("flat:", !is.null(jc$flat), " flat cols:", jc$flat$cols, "\n")
r <- fit$obj$env$random
J <- -as.matrix(Matrix::solve(Q[r, r], Q[r, -r]))
lift <- list(null = jc$null, flat = jc$flat, units = jc$units)
tr <- frmtmb:::joint_cov_lift_alias(fit, sdr, lift, J, r)
print(summary(abs(tr$null[names(fit$obj$env$par) == "b", 1])))
U <- sdr$se_null
pn <- names(fit$obj$env$par); f <- setdiff(seq_along(pn), r)
cat("NROW U", NROW(U), "len f", length(f), "ncol J", ncol(J), "nrow J", nrow(J), "len r", length(r), "finite", all(is.finite(J)), "has_expand", isTRUE(fit$frame[["has_expand"]]), "\n")
M <- matrix(0, length(pn), NCOL(U)); M[f, ] <- U; M[r, ] <- J %*% U
cat("bnd", frmtmb:::se_null_boundary(fit, sdr), "\n")
for (lp in fit$frame$linpreds) {
  cat("lp", lp$resp, lp$dpar, "par", lp$par, "idx", lp$idx, "Z", !is.null(lp$Z), "X", ncol(lp$X), "\n")
  mb <- M[pn == "b", 1]
  if (!is.null(lp$Z)) cat("  Z move", max(abs(as.numeric(frmtmb:::lp_Z(fit, lp) %*% mb))), "\n")
}
cat("max b move", max(abs(M[pn == "b", 1])), "\n")
nd <- d[1:4, ]
lp <- fit$frame$linpreds[[1]]
ed <- frmtmb:::lp_eta_design(fit, lp, nd, TRUE, FALSE)
fit2 <- frmtmb:::re_resolve(fit, ~ (1 | g), "fitted()")
print(names(fit2))
lb <- frmtmb::frm_lp_basis(fit, newdata = nd, re_formula = ~ (1 | g))
print(lb$coef_names)
print(lb$A)
print(lb$se_nonest)
jc <- frmtmb:::get_joint_cov(fit)
print(frmtmb:::jc_nonest(jc, lb$A, lb$coef_pos))
print(jc$flat$tol); print(jc$flat$scale[lb$coef_pos])
print(jc$null[lb$coef_pos, ])
