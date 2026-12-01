# Review of lane quadanchor: an exact reference written independently of
# the lane's (dev/quadanchor-probe.R exact_ll()).
#   Rscript quadanchor-review-exactB.R fits <rds...>   exact at each fit
#   Rscript quadanchor-review-exact.R profile <case> <rds-with-start>
# Exact: per group, log of the integral over u of
#   dnorm(u, 0, sd_g) * prod_j SN(y_j | mu_j + u, sigma, alpha)
# by stats::integrate() split at each row's TRUE wall, where z_j = 0,
# u = y_j - mu_j + omega * delta * sqrt(2 / pi) (the lane splits at
# y_j - mu_j, 1.3 sigma away at a large alpha), and again with extra
# breakpoints at the wall plus 1, 4, 16, 64 boundary-layer widths
# omega / alpha (method B). alpha = Inf is the half-normal limit.
a <- commandArgs(TRUE)
mode <- a[1]
lsn <- function(y, m, sig, al) {
  if (is.infinite(al)) {
    dl <- sign(al)
  } else dl <- al / sqrt(1 + al^2)
  om <- sig / sqrt(1 - 2 * dl^2 / pi)
  xi <- m - om * dl * sqrt(2 / pi)
  z <- (y - xi) / om
  lp <- if (is.infinite(al)) ifelse(sign(al) * z > 0, 0, -Inf) else
    stats::pnorm(al * z, log.p = TRUE)
  log(2) - log(om) + stats::dnorm(z, log = TRUE) + lp
}
group_ll <- function(yg, mg, sig, al, sdg, method = "A") {
  lf <- function(u) {
    l <- stats::dnorm(u, 0, sdg, log = TRUE)
    for (j in seq_along(yg)) l <- l + lsn(yg[j], mg[j] + u, sig, al)
    l
  }
  dl <- if (is.infinite(al)) sign(al) else al / sqrt(1 + al^2)
  om <- sig / sqrt(1 - 2 * dl^2 / pi)
  walls <- yg - mg + om * dl * sqrt(2 / pi)
  lo <- -14 * sdg - 10 * sig
  hi <- 14 * sdg + 10 * sig
  grid <- seq(lo, hi, length.out = 8001)
  lg <- lf(grid)
  mx <- max(lg[is.finite(lg)])
  br <- walls
  if (method == "B" && is.finite(al) && abs(al) > 1) {
    bl <- om / abs(al)
    br <- c(br, outer(walls, -sign(al) * bl * c(1, 4, 16, 64), "+"))
  }
  br <- sort(unique(c(lo, hi, br[br > lo & br < hi],
                      grid[which.max(lg)])))
  s <- 0
  for (w in seq_len(length(br) - 1L)) {
    r <- stats::integrate(function(u) exp(lf(u) - mx), br[w], br[w + 1L],
                          rel.tol = 1e-11, abs.tol = 0,
                          subdivisions = 5000L, stop.on.error = FALSE)
    s <- s + r$value
  }
  mx + log(s)
}
exact <- function(par, d, method = "A", alpha = NULL) {
  b <- par[names(par) == "beta"]
  bd <- par[names(par) == "betad"]
  sdg <- exp(par[names(par) == "theta"][1])
  mu <- b[1] + b[2] * d$x
  sig <- exp(bd[1])
  al <- if (is.null(alpha)) bd[2] else alpha
  tot <- 0
  for (g in levels(d$g)) {
    i <- which(d$g == g)
    tot <- tot + group_ll(d$y[i], mu[i], sig, al, sdg, method)
  }
  tot
}
if (mode == "fits") {
  for (f in a[-1]) {
    x <- readRDS(f)
    for (r in x$res) {
      d <- x$data
      d$y <- d$y * (1 + 2e-15 * r$k)
      eA <- NA_real_
      eB <- exact(r$par, d, "B")
      # exact gradient in the optimizer's coordinates, central, method B, step 1e-3
      g <- vapply(seq_along(r$par), function(i) {
        h <- 1e-3 * max(1, abs(r$par[[i]]))
        p1 <- r$par; p1[i] <- p1[i] + h
        p2 <- r$par; p2[i] <- p2[i] - h
        (exact(p1, d, "B") - exact(p2, d, "B")) / (2 * h)
      }, 0)
      cat(sprintf(paste0("EXACT %s %s k %d ll %.8f exactA %.8f exactB %.8f",
                         " diff %.6f alpha %.6g code %d nwarn %d",
                         " grad %s\n"),
                  basename(f), x$case, r$k, r$ll, eA, eB, r$ll - eA,
                  r$par[[length(r$par) - 1L]], r$code, length(r$warn),
                  paste(format(g, digits = 3), collapse = ",")))
    }
  }
} else if (mode == "profile") {
  x <- readRDS(a[3])
  d <- x$data
  # start: the fit with the highest reported logLik
  best <- x$res[[which.max(vapply(x$res, function(r) r$ll, 0))]]
  p0 <- best$par
  ia <- length(p0) - 1L
  free <- setdiff(seq_along(p0), ia)
  for (al in c(20, 50, 100, 200, 500, 1e3, 3e3, 1e4, 1e5, Inf)) {
    f <- function(q) {
      p <- p0
      p[free] <- q
      -exact(p, d, "A", alpha = al)
    }
    o <- stats::optim(p0[free], f, method = "Nelder-Mead",
                      control = list(reltol = 1e-12, maxit = 2000))
    o2 <- stats::optim(o$par, f, method = "BFGS",
                       control = list(reltol = 1e-14, ndeps = rep(1e-5, 4)))
    if (o2$value < o$value) o <- o2
    p0[free] <- o$par
    cat(sprintf("PROFILE %s alpha %g ll %.8f par %s\n", x$case, al, -o$value,
                paste(format(o$par, digits = 6), collapse = ",")))
  }
}
cat("END\n")
