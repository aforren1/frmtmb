# Lane cumse, item 4963: jcs_fd_root() on a sparse joint covariance whose
# drawn parameters' sds differ by up to 1e9 and correlate (the unit case of
# test-se-reparam-reml.R), at several ratios.
#   Rscript dev/cumse-qrsolve.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "\n")
for (ratio in 10^c(0, 3, 6, 7, 8, 9, 12)) {
  s <- c(1, 2, ratio)
  Cr <- matrix(0.5, 3, 3)
  diag(Cr) <- 1
  Qrr <- Matrix::forceSymmetric(Matrix::sparseMatrix(i = 1, j = 1, x = 4))
  S <- structure(
    list(L = Matrix::Cholesky(Qrr, perm = TRUE, super = TRUE, LDL = FALSE),
         r = 1L, f = 2:4, J = matrix(c(0.3, 0.2, 0.1) / s, 1, 3),
         Vf = Cr * outer(s, s), p = 4L,
         names = c("b", "beta", "beta", "theta"),
         M = Matrix::sparseMatrix(i = 1:4, j = 1:4, x = 1), Rf = NULL),
    class = "frm_joint_sparse")
  pos <- c(2L, 3L, 4L, 1L)
  r <- tryCatch({
    out <- frmtmb:::jcs_fd_root(S, pos, 3L)
    V <- frmtmb:::jcs_block(S, pos, pos)
    err <- abs(tcrossprod(out$K) + out$Vrest - V) /
      sqrt(outer(diag(V), diag(V)))
    sprintf("scaled max |KK' + Vrest - V| %.2e, Vrest[b, b] %.6f",
            max(err), out$Vrest[4, 4])
  }, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("sd ratio %.0e: %s\n", ratio, r))
}
