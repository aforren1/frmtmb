# Review of lane cumse: jcs_fd_root() with qr.solve(tol = 0) where the
# drawn parameters' covariance is exactly singular (rank 2 of 3) but chol()
# of its correlation succeeds on rounding, so jcs_psd_factor() keeps the
# chol() factor with a pivot near sqrt(eps). The exact Vrest[b, b] is
# Qrr^-1 = 0.25 whatever Vf is (V_bd = J Vf). Prints, per draw, whether
# chol() took it, the factor's condition number, and Vrest[b, b] - 0.25
# relative to 0.25, for J scaled by `js`.
#   Rscript cumse-review-qrsolve.R <base|lane> <sd of the log scales>
arm <- commandArgs(trailingOnly = TRUE)[1]
ssd <- as.numeric(commandArgs(trailingOnly = TRUE)[2])
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
set.seed(11)
res <- NULL
for (js in c(1, 1e2, 1e4)) for (i in 1:200) {
  A <- matrix(stats::rnorm(6), 3, 2)
  s <- exp(stats::rnorm(3, 0, ssd))
  Vf <- (A %*% t(A)) * outer(s, s)
  C <- Vf / sqrt(outer(diag(Vf), diag(Vf)))
  R <- tryCatch(chol(C), error = function(e) NULL)
  if (is.null(R)) next
  Jm <- matrix(stats::rnorm(3) * js / s, 1, 3)
  Qrr <- Matrix::forceSymmetric(Matrix::sparseMatrix(i = 1, j = 1, x = 4))
  S <- structure(
    list(L = Matrix::Cholesky(Qrr, perm = TRUE, super = TRUE, LDL = FALSE),
         r = 1L, f = 2:4, J = Jm, Vf = Vf, p = 4L,
         names = c("b", "beta", "beta", "theta"),
         M = Matrix::sparseMatrix(i = 1:4, j = 1:4, x = 1), Rf = NULL),
    class = "frm_joint_sparse")
  out <- tryCatch(frmtmb:::jcs_fd_root(S, c(2L, 3L, 4L, 1L), 3L),
                  error = function(e) conditionMessage(e))
  vbb <- (Jm %*% Vf %*% t(Jm))[1, 1] + 0.25
  if (is.character(out)) {
    res <- rbind(res, data.frame(js = js, kappa = kappa(R, exact = TRUE),
                                 err = NA_real_, msg = out))
  } else {
    res <- rbind(res, data.frame(js = js, kappa = kappa(R, exact = TRUE),
                                 err = (out$Vrest[4, 4] - 0.25) / 0.25,
                                 msg = ""))
  }
}
for (js in unique(res$js)) {
  r <- res[res$js == js, ]
  cat(sprintf(paste("J scale %g: %d draws chol() took; stopped %d;",
                    "kappa(R) %.2g..%.2g; |Vrest[b,b] rel err| max %.3g,",
                    "median %.3g; Vrest[b,b] < 0 in %d\n"),
              js, nrow(r), sum(r$msg != ""), min(r$kappa), max(r$kappa),
              suppressWarnings(max(abs(r$err), na.rm = TRUE)),
              suppressWarnings(stats::median(abs(r$err), na.rm = TRUE)),
              sum(r$err < -1, na.rm = TRUE)))
}
cat("messages:", paste(unique(res$msg[res$msg != ""]), collapse = " | "), "\n")
