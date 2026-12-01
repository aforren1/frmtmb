# Review of lane nlpole: the profile of binomial seed 5 (and bernoulli 2)
# of nlpole-review-binnear.R across the gap the hole run was refused in.
# Pure R: a profiled out by optimize() on a wide bracket, then polished.
gen <- function(fam, s) {
  set.seed(s)
  x <- runif(300, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p0 <- min(x[x > 2]) - 0.003
  set.seed(s + 900)
  n <- if (fam == "binomial") rep(20, length(x)) else rep(1, length(x))
  y <- rbinom(length(x), n, plogis(1 / (x - p0)))
  list(x = x, y = y, n = n, p0 = p0)
}
nll <- function(a, b, d) {
  e <- a / (d$x + b)
  -sum(lchoose(d$n, d$y) + d$y * plogis(e, log.p = TRUE) +
         (d$n - d$y) * plogis(-e, log.p = TRUE))
}
pro <- function(b, d) {
  o <- optimize(function(a) nll(a, b, d), c(-30, 30), tol = 1e-12)
  o2 <- list(value = Inf, par = o$minimum)
  c(ll = -min(o$objective, o2$value), a = o2$par)
}
for (cs in list(c("binomial", 5), c("bernoulli", 2))) {
  d <- gen(cs[1], as.integer(cs[2]))
  x1 <- min(d$x[d$x > 2])
  lo <- max(d$x[d$x < 2])
  wall <- -x1
  cat(sprintf("%s %s | row x1 %.7f y %d of %d | other wall %.6f\n", cs[1],
              cs[2], x1, d$y[d$x == x1], d$n[d$x == x1], -lo))
  bs <- c(wall + c(1e-9, 1e-7, 1e-5, 1e-4, 1e-3, 3e-3, 0.01, 0.015, 0.017,
                   0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5))
  for (b in bs) {
    p <- pro(b, d)
    cat(sprintf("   b %.9f (wall + %.1e) | profile ll %.6f a %.5g\n", b,
                b - wall, p[["ll"]], p[["a"]]))
  }
}
cat("DONE\n")
