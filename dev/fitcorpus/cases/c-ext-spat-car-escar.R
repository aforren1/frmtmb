# Proper CAR field (escar), gaussian, ML.
case <- list(
  id = "c-ext-spat-car-escar",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/vignettes/spatial.Rmd, first chunk:",
    "set.seed(4), 5 x 5 rook lattice, 8 rows per location,",
    "car(W, gr = loc, type = 'escar')"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "car escar",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    grid <- expand.grid(r = 1:5, c = 1:5)
    nloc <- nrow(grid)
    W <- matrix(0, nloc, nloc)
    for (i in seq_len(nloc)) for (j in seq_len(nloc)) {
      if (abs(grid$r[i] - grid$r[j]) + abs(grid$c[i] - grid$c[j]) == 1) {
        W[i, j] <- 1
      }
    }
    dimnames(W) <- list(paste0("L", 1:nloc), paste0("L", 1:nloc))
    phi <- 0.7 * as.numeric(scale(grid$r + grid$c)) + 0.7 * rnorm(nloc)
    d <- data.frame(loc = factor(rep(rownames(W), each = 8),
                                 levels = rownames(W)))
    d$y <- 1 + phi[as.integer(d$loc)] + rnorm(nrow(d), 0, 0.5)
    attr(d, "W") <- W
    d
  },
  fit = function(d, ...) frm(bf(y ~ car(W, gr = loc, type = "escar")),
                             family = gaussian(), data = d,
                             data2 = list(W = attr(d, "W")), ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y"),
  ref = list(
    # The exact gaussian marginal written in plain R: y ~ N(X b,
    # sigma^2 I + Z s^2 (D - rho W)^-1 Z'), Z the location incidence.
    # frmtmb writes Q = tau (D - rho W) with rho on (0, 1); the scale
    # family {s^2 (D - rho W)^-1} is the same set of covariances, so the
    # maximum is the same number (an exact gaussian, no constant). The
    # SE of b is the inverse Hessian's, invariant to how the variance
    # parameters are written.
    indep = function(d) {
      W <- attr(d, "W")
      Dg <- diag(rowSums(W))
      Z <- stats::model.matrix(~ 0 + loc, d)
      X <- matrix(1, nrow(d), 1)
      y <- d$y
      nll <- function(p) {
        b <- p[1]; s2 <- exp(2 * p[2]); rho <- stats::plogis(p[3])
        sg2 <- exp(2 * p[4])
        V <- sg2 * diag(nrow(d)) + s2 * Z %*% solve(Dg - rho * W) %*% t(Z)
        R <- chol(V)
        r <- backsolve(R, y - X %*% b, transpose = TRUE)
        0.5 * nrow(d) * log(2 * pi) + sum(log(diag(R))) + 0.5 * sum(r^2)
      }
      best <- NULL
      for (st in list(c(mean(y), 0, 0, log(0.5)), c(mean(y), -1, 2, 0),
                      c(mean(y), 0.5, -2, -1), c(mean(y), -0.5, 4, -0.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      list(nll = best$objective,
           se = c("beta:(Intercept)" = sqrt(solve(H)[1, 1])),
           how = "hand-written exact gaussian marginal, plain R, 4 starts")
    }
  )
)
