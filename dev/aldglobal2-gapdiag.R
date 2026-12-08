# Lane aldglobal2: the prototype's box bounds against the profile's
# maximum over the box (a 9 x 9 grid), design E seed 1.
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
source("dev/aldglobal2-qsearch.R")
d <- make_E(1)
lam <- (d$z - min(d$z)) / diff(range(d$z))
st <- qs_state(cbind(1, d$x), d$y, rep(1, 200), lam, c(1, 0.5))
best <- qs_prof(st, 0.011, 0.109)$value
box <- function(a1, a2, b1, b2) matrix(c(a1, a1, a2, a2, b1, b2, b2, b1), 4)
for (wd in c(0.1, 0.25, 0.5, 1, 2)) for (ctr in list(c(0, 0.1), c(1, 1),
                                                    c(-1, 1), c(1, -1),
                                                    c(-1.5, -1.5))) {
  V <- box(ctr[1] - wd / 2, ctr[1] + wd / 2, ctr[2] - wd / 2, ctr[2] + wd / 2)
  uu <- qs_box_ub(st, V, full = TRUE); u1 <- uu[1]
  u <- uu[length(uu)]
  g <- seq(-wd / 2, wd / 2, length.out = 9)
  tm <- max(outer(g, g, Vectorize(function(x, y) {
    qs_prof(st, ctr[1] + x, ctr[2] + y)$value
  })))
  cat(sprintf("w %.2f ctr (%5.2f,%5.2f) max-best %9.3f u1-max %8.3f sand-max %8.3f\n",
              wd, ctr[1], ctr[2], tm - best, u1 - tm, u - tm))
}
