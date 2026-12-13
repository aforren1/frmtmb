# asym_laplace() with an estimated quantile and a binding lower bound on
# sigma.
case <- list(
  id = "n-ald-sigma-bound",
  kind = "NOREPRO",
  # does not reproduce on 0.88.0: kept to show the run, not counted as a
  # DEFECT
  repro_note = "the fit is at the bounded maximum by the exact route (helper a check)",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.85.0 release', 'From lane",
    "aldglobal': LOW. asym_laplace() with a bound on sigma and an estimated",
    "quantile or a scale model stays local. Construction:",
    "dev/aldglobal-bound.R (c5198119), seed 8411, 'sigma box [s0+0.3, 3],",
    "quantile estimated'."),
  mechanism = "quantile",
  family_group = "quantile",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 8411L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    d <- data.frame(x = rnorm(n))
    d$y <- 0.5 + 0.8 * d$x + rexp(n) - 1 + 0.3 * rnorm(n)
    d
  },
  fit = function(d, ...) {
    s0 <- -2.1059
    frm(bf(y ~ x, quantile ~ 1, sigma ~ 1), family = asym_laplace(),
        data = d, prior = set_prior("", class = "Intercept", dpar = "sigma",
                                    lb = s0 + 0.3, ub = 3), ...)
  },
  ref = list(
    # asym_laplace() fits report no Hessian SEs by design (a kinked
    # objective), so this case scores the value only
    se_scored = FALSE,
    # The bounded maximum, exactly: for a quantile p the best coefficients
    # minimize the check loss S(p) (quantreg's quantile process, linear in
    # p between its breakpoints), and the best log sigma is log(S / n)
    # clamped into the box, so the profile in p is n log(p (1 - p)) - n
    # log(sigma) - S / sigma, maximized on each segment of the process.
    # It is asym_laplace()'s density (brms's) with no constant.
    indep = function(d) {
      lb <- exp(-2.1059 + 0.3)
      ub <- exp(3)
      n <- nrow(d)
      pr <- suppressWarnings(quantreg::rq(y ~ x, tau = -1, data = d))
      taus <- pr$sol[1, ]
      B <- pr$sol[-(1:3), , drop = FALSE]
      X <- cbind(1, d$x)
      top <- -Inf
      for (j in seq_len(ncol(B))) {
        lo <- max(taus[j], 1e-9)
        hi <- min(if (j < ncol(B)) taus[j + 1] else 1 - 1e-9, 1 - 1e-9)
        if (hi <= lo) next
        rr <- d$y - drop(X %*% B[, j])
        prof <- function(p) {
          S <- sum(rr * (p - (rr < 0)))
          s <- min(max(S / n, lb), ub)
          n * (log(p) + log1p(-p) - log(s)) - S / s
        }
        top <- max(top, optimize(prof, c(lo, hi), maximum = TRUE,
                                 tol = 1e-12)$objective)
      }
      list(nll = -top, how = "quantreg process, sigma clamped to its box")
    }
  )
)
