# Lane gpdraw: does Matrix export an update() method for a Cholesky factor,
# so a factor's symbolic analysis can be reused with a new matrix?
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("Matrix", as.character(packageVersion("Matrix")), "\n")
cat("exported update:", "update" %in% getNamespaceExports("Matrix"), "\n")
A <- Matrix::Matrix(c(4, 1, 0, 1, 3, 1, 0, 1, 2), 3, 3, sparse = TRUE)
A <- Matrix::forceSymmetric(A)
ch <- Matrix::Cholesky(A, perm = TRUE, LDL = FALSE)
B <- A * 2
ch2 <- Matrix::update(ch, B)
x <- as.numeric(Matrix::solve(ch2, c(1, 2, 3), system = "A"))
cat("max err", max(abs(as.numeric(B %*% x) - c(1, 2, 3))), "\n")
