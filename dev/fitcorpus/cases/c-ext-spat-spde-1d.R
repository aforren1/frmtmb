# Matern SPDE field over a regular 1-D mesh, gaussian with a covariate.
case <- list(
  id = "c-ext-spat-spde-1d",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/man/frmtmb-spde.Rd example: 10-node 1-D",
    "mesh, h 0.5, set.seed(5), 5 rows per node,",
    "bf(y ~ x + spde(fem, gr = node))"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "spde matern",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 5L,
  data = function(seed) {
    nn <- 10
    h <- 0.5
    C0 <- diag(rep(h, nn))
    C0[1, 1] <- C0[nn, nn] <- h / 2
    G <- matrix(0, nn, nn)
    for (i in seq_len(nn - 1)) {
      G[i, i] <- G[i, i] + 1 / h
      G[i + 1, i + 1] <- G[i + 1, i + 1] + 1 / h
      G[i, i + 1] <- G[i + 1, i] <- -1 / h
    }
    fem <- list(c0 = C0, g1 = G, g2 = G %*% solve(C0) %*% G)
    set.seed(seed)
    d <- data.frame(node = rep(seq_len(nn), each = 5), x = rnorm(5 * nn))
    d$y <- 0.3 + 0.4 * d$x + sin(d$node / 2) + rnorm(nrow(d), 0, 0.3)
    attr(d, "fem") <- fem
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + spde(fem, gr = node)),
                             family = gaussian(), data = d,
                             data2 = list(fem = attr(d, "fem")), ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y"),
  ref = list(
    # The exact gaussian marginal in plain R: field precision
    # Q = tau^2 (kappa^4 C0 + 2 kappa^2 G1 + G2) (the ?spde formula),
    # y ~ N(X b, sigma^2 I + Z Q^-1 Z'). An exact gaussian, so the same
    # number at the maximum whatever the parameterization of tau, kappa.
    indep = function(d) {
      fem <- attr(d, "fem")
      Z <- outer(d$node, seq_len(nrow(fem$c0)), `==`) * 1
      X <- cbind(1, d$x)
      y <- d$y
      n <- nrow(d)
      nll <- function(p) {
        b <- p[1:2]; tau <- exp(p[3]); kap <- exp(p[4]); sg2 <- exp(2 * p[5])
        Q <- tau^2 * (kap^4 * fem$c0 + 2 * kap^2 * fem$g1 + fem$g2)
        V <- sg2 * diag(n) + Z %*% solve(Q) %*% t(Z)
        R <- chol(V)
        r <- backsolve(R, y - X %*% b, transpose = TRUE)
        0.5 * n * log(2 * pi) + sum(log(diag(R))) + 0.5 * sum(r^2)
      }
      b0 <- unname(stats::coef(stats::lm(y ~ x, d)))
      best <- NULL
      for (st in list(c(b0, 0, 0, log(0.3)), c(b0, -1, -1, -1),
                      c(b0, 1, 1, -1), c(b0, 0, -2, 0), c(b0, -2, 1, -1.5))) {
        op <- tryCatch(stats::nlminb(st, nll, control = list(
          rel.tol = 1e-14, eval.max = 5000, iter.max = 5000)),
          error = function(e) NULL)
        if (!is.null(op) && (is.null(best) || op$objective < best$objective))
          best <- op
      }
      H <- numDeriv::hessian(nll, best$par)
      se <- sqrt(diag(solve(H)))[1:2]
      list(nll = best$objective,
           se = c("beta:(Intercept)" = se[1], "beta:x" = se[2]),
           how = "hand-written exact gaussian marginal, plain R, 5 starts")
    }
  )
)
