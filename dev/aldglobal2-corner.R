# Lane aldglobal2, fix round: the profile toward the corner where every
# quantile goes to 0, on the review's skewed data (class, seed): along
# the diagonal from the search's best point, and its best over the slope
# D = qb - qa far out.
#   Rscript dev/aldglobal2-corner.R <class> <seed> <qa> <qb>
a <- commandArgs(TRUE)
cl <- a[1]; s <- as.integer(a[2]); qa <- as.numeric(a[3]); qb <- as.numeric(a[4])
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
wt <- new.env(parent = ns)
for (f in c("R/ald-fixed.R", "R/ald-qmodel.R")) sys.source(f, envir = wt)
n <- 200
set.seed(70000 + 100 * match(cl, c("gauss", "exp", "lnorm", "t3", "zout",
                                   "chisq")) + s)
d <- data.frame(x = rnorm(n), z = rnorm(n))
e <- switch(cl, gauss = rnorm(n), exp = rexp(n), lnorm = exp(rnorm(n)),
            t3 = rt(n, 3), zout = rnorm(n), chisq = rchisq(n, 3))
if (cl == "zout") d$z[n] <- 50
d$y <- 1 + 0.5 * d$x + e
st <- new.env()
st$X <- cbind(1, d$x); st$y <- d$y; st$w <- rep(1, n); st$W <- n
st$lam <- (d$z - min(d$z)) / diff(range(d$z)); st$n <- n
st$b0 <- c(0, 0); st$h0 <- NULL; st$evals <- 0L
for (t in c(0, 1, 2, 4, 8, 16, 32, 64)) {
  v <- wt$ald_qm_prof(st, qa - t, qb - t)
  cat(sprintf("diagonal t %2d: L %.8f\n", t, v$value %||% NA))
}
for (base in c(-20, -60)) {
  o <- optimize(function(D) wt$ald_qm_prof(st, base, base + D)$value,
                c(-15, 15), maximum = TRUE, tol = 1e-8)
  cat(sprintf("far qa %d: best over D %.8f at D %.4f\n", base, o$objective,
              o$maximum))
}
