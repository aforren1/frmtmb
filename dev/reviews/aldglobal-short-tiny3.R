# Short review of aldglobal fix round 1, item 5: tinyE seed 3. The first
# build called it global at -10.99509668; the final build is local at
# -11.04233741 ("higher toward quantile 1"). Does the profile rise
# toward p = 1 (no maximum), so the first verdict was the wrong one?
#   Rscript dev/reviews/aldglobal-short-tiny3.R
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
src <- readLines("dev/reviews/aldglobal-review-scale.R")
i0 <- grep("^mk <- function", src); i1 <- grep("^res <- NULL", src) - 1
eval(parse(text = src[i0:i1]))
m <- mk("tinyE", 3)
X <- cbind(1, m$d$x); y <- m$d$y; z <- m$d$z; w <- m$d$w
W <- sum(w)
cat("n", nrow(m$d), "\n")
prof_p <- function(p) {
  o <- stats::optimize(function(g) {
    W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w) - g * z, p) -
                                      log(W)) - g * sum(w * z) - W
  }, c(-6, 6), maximum = TRUE, tol = 1e-10)
  c(o$objective, o$maximum)
}
for (e in c(1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10)) {
  v <- prof_p(1 - e)
  cat(sprintf("p = 1 - %.0e: profile %.8f at g %.4f\n", e, v[1], v[2]))
}
cat("DONE\n")
