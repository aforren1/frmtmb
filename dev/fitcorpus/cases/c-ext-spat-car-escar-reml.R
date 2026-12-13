# Proper CAR field (escar), gaussian, REML.
case <- list(
  id = "c-ext-spat-car-escar-reml",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.spatial/vignettes/spatial.Rmd, first chunk:",
    "5 x 5 rook lattice, 8 rows per location, car(W, gr = loc, type =",
    "'escar'), REML = TRUE; varied: seed 2 for the vignette's 4 (at seed 4",
    "REML takes rho to its limit, logit 18.96, and warns that its SE is",
    "lost; seeds 1, 2, 6 are interior)"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "car escar",
  method = "REML",
  packages = "frmtmb.spatial",
  seed = 2L,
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
                             data2 = list(W = attr(d, "W")), REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "y"),
  ref = list(
    # The exact restricted likelihood in plain R, with V = sigma^2 I +
    # Z s^2 (D - rho W)^-1 Z' (the escar case's model):
    #   0.5 [n log 2 pi + log|V| + log|X'V^-1 X| + r'V^-1 r]
    #   - (p / 2) log 2 pi,  r = y - X b_GLS.
    # That is what frmtmb's REML is: b integrated out of the exact
    # gaussian with a flat prior (the Laplace step is exact here), whose
    # value is the ML criterion at b_GLS plus (p / 2) log 2 pi
    # - 0.5 log|X'V^-1 X|. No SEs: frmtmb's REML coefficient SEs carry
    # the variance parameters' uncertainty (TMB sdreport), which this
    # route does not write.
    indep = function(d) {
      W <- attr(d, "W")
      Dg <- diag(rowSums(W))
      Z <- stats::model.matrix(~ 0 + loc, d)
      X <- matrix(1, nrow(d), 1)
      y <- d$y
      n <- nrow(d)
      nll <- function(p) {
        s2 <- exp(2 * p[1]); rho <- stats::plogis(p[2]); sg2 <- exp(2 * p[3])
        V <- sg2 * diag(n) + s2 * Z %*% solve(Dg - rho * W) %*% t(Z)
        R <- chol(V)
        Xs <- backsolve(R, X, transpose = TRUE)
        ys <- backsolve(R, y, transpose = TRUE)
        XtVX <- crossprod(Xs)
        b <- solve(XtVX, crossprod(Xs, ys))
        r <- ys - Xs %*% b
        0.5 * n * log(2 * pi) + sum(log(diag(R))) +
          0.5 * as.numeric(determinant(XtVX)$modulus) + 0.5 * sum(r^2) -
          0.5 * ncol(X) * log(2 * pi)
      }
      best <- NULL
      for (st in list(c(0, 0, log(0.5)), c(-1, 2, 0), c(0.5, -2, -1),
                      c(-0.5, 4, -0.5))) {
        op <- stats::nlminb(st, nll, control = list(rel.tol = 1e-14,
                                                   eval.max = 5000,
                                                   iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      list(nll = best$objective,
           how = "hand-written exact restricted likelihood, plain R, 4 starts")
    }
  )
)
