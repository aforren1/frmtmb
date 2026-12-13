# Reviewer of lane nestq: shared pieces. The data and the alpha = 0 start
# are those of dev/nestq-dstarts-nest.R (rewritten here, same draws). The
# integral my_nll() is the reviewer's own code: nested stats::integrate on
# a log scale with a shift, rel.tol 1e-10. lim_nll() is the alpha -> +Inf
# limit in closed form in the inner effect (half-normal: the inner
# integral is a truncated Gaussian), integrate() over the outer effect.
sim <- function(seed) {
  set.seed(seed)
  ng <- 12; nt <- 8; n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$y <- 0.2 + 0.5 * d$x + rnorm(ng, 0, 0.7)[d$ga] +
    rnorm(nlevels(ab), 0, 0.6)[ab] + RTMBdist::rskewnorm2(n, 0, 1, 5)
  d
}
fo <- frmtmb::bf(y ~ x + (1 | ga / gb))
start0 <- function(d) {
  st <- unclass(frmtmb::par_template(fo, data = d, family = frmtmb::skew_normal()))
  for (cp in names(st)) {
    nm <- names(st[[cp]])
    if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
  }
  st
}
# log density of the skew normal with mean mu, sd sigma, shape alpha
ldsn <- function(y, mu, sigma, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  om <- sigma / sqrt(1 - 2 * dl^2 / pi)
  xi <- mu - om * dl * sqrt(2 / pi)
  z <- (y - xi) / om
  log(2 / om) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE)
}
# no shift: a grid's maximum misses the near-step at alpha 1e6 and the
# shifted integrand then overflows; these integrands neither underflow nor
# overflow unshifted (a few rows per cell)
log_int <- function(lf, lo = -10, hi = 10, tol = 1e-10) {
  v <- tryCatch(stats::integrate(function(u) exp(lf(u)), lo, hi,
                                 subdivisions = 2000L, rel.tol = tol)$value,
                error = function(e) {
                  # roundoff at a near-step edge: a looser tolerance, and
                  # the estimate whatever its error flag
                  stats::integrate(function(u) exp(lf(u)), lo, hi,
                                   subdivisions = 5000L, rel.tol = tol * 100,
                                   stop.on.error = FALSE)$value
                })
  log(v)
}
# p: intercept, slope, log sigma, alpha, log sd(ga), log sd(ga:gb)
my_nll <- function(p, d, tol = 1e-10) {
  eta <- p[[1]] + p[[2]] * d$x
  sg <- exp(p[[3]]); al <- p[[4]]; s1 <- exp(p[[5]]); s2 <- exp(p[[6]])
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    inner_log <- function(u, r) {
      yr <- d$y[r]; er <- eta[r]
      log_int(function(t) {
        mu <- outer(er + s1 * u, s2 * t, `+`)
        colSums(ldsn(matrix(yr, length(yr), length(t)), mu, sg, al)) +
          dnorm(t, log = TRUE)
      }, tol = tol)
    }
    lf <- function(u) {
      vapply(u, function(uu) {
        s <- dnorm(uu, log = TRUE)
        for (r in cells) s <- s + inner_log(uu, r)
        s
      }, 0)
    }
    tot <- tot - log_int(lf, tol = tol)
  }
  tot
}
# the alpha -> +Inf limit; p5: intercept, slope, log sigma, log sd(ga),
# log sd(ga:gb)
lim_nll <- function(p5, d) {
  eta <- p5[[1]] + p5[[2]] * d$x
  sg <- exp(p5[[3]]); s1 <- exp(p5[[4]]); s2 <- exp(p5[[5]])
  om <- sg / sqrt(1 - 2 / pi)
  cc <- sqrt(2 / pi)
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    lf <- function(u) {
      s <- dnorm(u, log = TRUE)
      for (r in cells) {
        a <- d$y[r] - eta[r] + om * cc
        n <- length(r)
        b <- outer(a, s1 * u, `-`)          # n x length(u)
        A <- n * s2^2 / om^2 + 1
        B <- s2 * colSums(b) / om^2
        m <- B / A
        Tt <- apply(b, 2, min) / s2
        s <- s + n * log(2 / om) - (n + 1) / 2 * log(2 * pi) +
          0.5 * B^2 / A - 0.5 * colSums(b^2) / om^2 + 0.5 * log(2 * pi / A) +
          pnorm(sqrt(A) * (Tt - m), log.p = TRUE)
      }
      s
    }
    tot <- tot - log_int(lf, lo = -12, hi = 12, tol = 1e-12)
  }
  tot
}
f10 <- function(x) formatC(as.numeric(x), digits = 10, format = "f")
fit_w <- function(d, start, quadrature = TRUE, fam = frmtmb::skew_normal(),
                  form = fo) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  fit <- withCallingHandlers(
    frmtmb::frm(form, data = d, family = fam, quadrature = quadrature,
                start = start),
    warning = function(c) {
      w <<- c(w, paste0("[", class(c)[1], "] ",
                        substr(gsub("\\s+", " ", conditionMessage(c)), 1, 400)))
      invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = fit, warn = w, sec = proc.time()[[3]] - t0)
}
