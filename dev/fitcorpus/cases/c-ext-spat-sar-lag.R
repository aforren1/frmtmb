# Simultaneous autoregressive lag model over a row-standardized lattice.
case <- list(
  id = "c-ext-spat-sar-lag",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/man/sar.Rd example: set.seed(2), 6 x 6 rook",
    "lattice, W row-standardized, rho 0.5, bf(y ~ x + sar(W, type = 'lag'))"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "sar lag (residual)",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 2L,
  data = function(seed) {
    set.seed(seed)
    grid <- expand.grid(r = 1:6, c = 1:6)
    n <- nrow(grid)
    A <- outer(seq_len(n), seq_len(n), function(i, j) {
      as.numeric(abs(grid$r[i] - grid$r[j]) +
                   abs(grid$c[i] - grid$c[j]) == 1)
    })
    W <- A / rowSums(A)
    d <- data.frame(x = rnorm(n))
    d$y <- as.vector(solve(diag(n) - 0.5 * W, 1 + 0.5 * d$x + rnorm(n)))
    attr(d, "W") <- W
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + sar(W, type = "lag")),
                             family = gaussian(), data = d,
                             data2 = list(W = attr(d, "W")), ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y"),
  ref = list(
    # The SAR lag likelihood in plain R (?sar: A y - X b ~ N(0, sigma^2 I),
    # A = I - rho W): log|A| + sum log dnorm(A y - X b, 0, sigma), rho on
    # (1 / min eigenvalue, 1 / max eigenvalue) of W. The same density,
    # no constant. SEs of b from the inverse Hessian over (b, rho, sigma).
    indep = function(d) {
      W <- attr(d, "W")
      ev <- Re(eigen(W, only.values = TRUE)$values)
      lo <- 1 / min(ev); hi <- 1 / max(ev)
      X <- cbind(1, d$x)
      y <- d$y
      n <- nrow(d)
      nll <- function(p) {
        rho <- lo + (hi - lo) * stats::plogis(p[3])
        A <- diag(n) - rho * W
        e <- as.vector(A %*% y - X %*% p[1:2])
        -(as.numeric(determinant(A)$modulus) +
            sum(stats::dnorm(e, 0, exp(p[4]), log = TRUE)))
      }
      best <- NULL
      for (st in list(c(0, 0, 0, 0), c(1, 0.5, 1, 0), c(1, 0.5, -1, 0.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))[1:2]
      list(nll = best$objective,
           se = c("beta:(Intercept)" = se[1], "beta:x" = se[2]),
           how = "hand-written SAR lag likelihood, plain R, 3 starts")
    }
  )
)
