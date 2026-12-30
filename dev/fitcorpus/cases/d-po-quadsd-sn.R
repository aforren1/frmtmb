# skew_normal y ~ xs + (1 | g) under one-block quadrature, started at the
# stall of alpha: the group sd stops near zero, and quad_sd_up_escape()
# restarts from the larger sd the upward probe finds.
case <- list(
  id = "d-po-quadsd-sn",
  kind = "DEFECT",
  source = paste(
    "MEDIUM filed in round R2 (lane r2cases): 'A one-block quadrature",
    "skew_normal fit from a stalled alpha start stops 0.11 short with no",
    "warning'. Built as",
    "path quad_sd_up_escape (round R2, lane r2cases part 2): its design",
    "case, dev/quadseam2-snref.R at commit 739c0166 (item 4861), seed 6:",
    "n 200, 20 groups, the start `bad` (log sd(y), 2 sign(m3) + 0.5 m3);",
    "before the path the quadrature fit stayed with the sd at exp(-20.4)",
    "where the Laplace fit left it through sd_up_escape()"),
  mechanism = "random-effect sd near 0",
  family_group = "skew",
  extension = "core",
  re = "intercept (quadrature)",
  method = "ML",
  packages = character(0),
  seed = 6L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    xs <- -abs(stats::rnorm(n)) * 3
    y <- xs + (abs(stats::rnorm(n)) - sqrt(2 / pi)) * 1.5 +
      stats::rnorm(n, 0, 0.3)
    data.frame(y = y, xs = xs, g = factor(rep(1:20, length.out = n)))
  },
  fit = function(d, ...) {
    m3 <- mean((d$y - mean(d$y))^3) / stats::sd(d$y)^3
    frm(bf(y ~ xs + (1 | g), sigma ~ 1, alpha ~ 1), family = skew_normal(),
        data = d, quadrature = TRUE,
        start = list(betad = c(log(stats::sd(d$y)), 2 * sign(m3) + 0.5 * m3)),
        ...)
  },
  ref = list(
    nstart = 12L,
    # The marginal by the trapezoid rule in the standardized effect, 401
    # points on +-9 (within 1e-10 of 4001 points), from ten starts.
    indep = function(d) {
      u <- seq(-9, 9, length.out = 401)
      lu <- stats::dnorm(u, log = TRUE) + log(u[2] - u[1])
      g <- as.integer(d$g)
      nll <- function(p) {
        dl <- p[4] / sqrt(1 + p[4]^2)
        om <- exp(p[3]) / sqrt(1 - 2 / pi * dl^2)
        r <- d$y - p[1] - p[2] * d$xs + om * dl * sqrt(2 / pi)
        z <- outer(r, exp(p[5]) * u, `-`) / om
        L <- rowsum(log(2 / om) + stats::dnorm(z, log = TRUE) +
                      stats::pnorm(p[4] * z, log.p = TRUE), g)
        L <- L + rep(lu, each = nrow(L))
        m <- apply(L, 1, max)
        v <- -sum(m + log(rowSums(exp(L - m))))
        if (is.finite(v)) v else 1e10
      }
      set.seed(1)
      e <- d$y - d$xs
      runs <- lapply(1:10, function(i) {
        st <- c(mean(e), 1, log(stats::sd(e)), 0, -1) +
          c(0.3, 0.1, 0.4, 4, 2) * stats::rnorm(5)
        o <- stats::nlminb(st, nll)
        stats::nlminb(o$par, nll)
      })
      o <- runs[[which.min(vapply(runs, `[[`, 0, "objective"))]]
      se <- sqrt(diag(solve(numDeriv::hessian(nll, o$par))))
      names(se) <- c("beta:(Intercept)", "beta:xs",
                     "betad:sigma_(Intercept)", "betad:alpha_(Intercept)",
                     "theta:theta_1")
      list(nll = o$objective, se = se,
           how = "the marginal by the trapezoid rule, ten starts")
    }
  )
)
