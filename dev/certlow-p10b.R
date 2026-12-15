# Lane certlow item 10: the profile log-likelihood of the complete
# graph's error model y ~ 0 + x along rho -> -8 with b = sum(y) / sum(x)
# (the kept direction's residual 0), against its value at the fit's
# certified point (rho 0.61). Plain R, no package.
set.seed(4)
K <- (matrix(1, 9, 9) - diag(9)) / 8
x <- stats::rnorm(9); y <- stats::rnorm(9)
prof <- function(rho, b) {
  A <- diag(9) - rho * K
  r <- A %*% (y - x * b)
  as.numeric(determinant(A)$modulus) - 4.5 * log(sum(r^2) / 9) - 4.5
}
best <- optimize(function(rho) {
  -optimize(function(b) -prof(rho, b), c(-10, 10))$objective
}, c(-7.99, 0.99), maximum = TRUE)
cat("best interior over a grid search:", best$maximum, best$objective, "\n")
b0 <- sum(y) / sum(x)
for (e in c(1e-1, 1e-3, 1e-6, 1e-9)) {
  cat(sprintf("rho = -8 + %g: profile %.4f\n", 8 * e, prof(-8 + 8 * e, b0)))
}
