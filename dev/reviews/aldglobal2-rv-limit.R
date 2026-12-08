# Reviewer of lane aldglobal2: the quantile model's profile far out, on
# data where the search hit its work cap. Independent of the package's
# LP code (quantreg rq.fit.br with one augmented row, the quantile and
# its complement apart, log p from plogis(log.p = TRUE)).
#   Rscript dev/reviews/aldglobal2-rv-limit.R <cases> [grid]
a <- commandArgs(TRUE)
cases <- strsplit(a[1], ",")[[1]]
lib_arg <- "base"
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")

gen <- function(nm) {
  n <- 200
  if (grepl("^E", nm)) return(make_E(as.integer(sub("^E", "", nm))))
  sd0 <- as.integer(sub("^[a-z]+", "", nm))
  kind <- sub("[0-9]+$", "", nm)
  set.seed(switch(kind, exp = 31, lever = 39, skewq = 44, expk = 100,
                  lnk = 200) + if (is.na(sd0)) 0 else sd0)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  if (kind == "exp") d$y <- 0.5 * d$x + rexp(n)
  if (kind == "expk") d$y <- 0.5 * d$x + rexp(n)
  if (kind == "lnk") d$y <- 0.5 * d$x + exp(rnorm(n))
  if (kind == "lever") { d$z <- c(rnorm(n - 1), 50); d$y <- 1 + 0.5 * d$x + rnorm(n) }
  if (kind == "skewq") d$y <- 1 + 0.5 * d$x + rexp(n) * exp(d$z)
  d
}
Smin <- function(y, X, p, q) {
  cc <- colSums((p - q) * X)
  M <- 1e6 * (1 + sum(abs(y)))
  b <- suppressWarnings(quantreg::rq.fit.br(rbind(X, cc), c(y, M),
                                            tau = 0.5)$coefficients)
  r <- y - drop(X %*% b)
  sum(p * pmax(r, 0) + q * pmax(-r, 0))
}
prof <- function(d, X, ab) {
  e <- ab[1] + ab[2] * d$z
  n <- nrow(d)
  S <- Smin(d$y, X, plogis(e), plogis(-e))
  sum(plogis(e, log.p = TRUE) + plogis(-e, log.p = TRUE)) - n * log(S / n) - n
}
for (nm in cases) {
  d <- gen(nm)
  X <- cbind(1, d$x)
  out <- character()
  for (b in c(-0.5, 0, 0.5)) for (aa in c(-5, -10, -20, -40, -80, 5, 10, 20, 40, 80)) {
    out <- c(out, sprintf("(%g,%g) %.6f", aa, b, prof(d, X, c(aa, b))))
  }
  cat("LIMIT", nm, "|", paste(out, collapse = " | "), "\n")
  # an exponential fit at the limit p -> 0: y - min over the LP's location
  ga <- seq(-8, 8, by = 0.1)
  gb <- seq(-4, 4, by = 0.1)
  G <- expand.grid(a = ga, b = gb)
  v <- apply(G, 1, function(ab) prof(d, X, ab))
  k <- which.max(v)
  o <- optim(unlist(G[k, ]), function(ab) prof(d, X, ab), method = "Nelder-Mead",
             control = list(fnscale = -1, reltol = 1e-14, maxit = 4000))
  cat(sprintf("GRIDMAX %s | grid max %.10f at (%.2f, %.2f) | NM %.10f at (%.4f, %.4f)\n",
              nm, v[k], G$a[k], G$b[k], o$value, o$par[1], o$par[2]))
}
cat("DONE\n")
