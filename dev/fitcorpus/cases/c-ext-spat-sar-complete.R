# sar() lag model without an intercept on the complete graph, whose
# smallest eigenvalue repeats: the maximum exists (no intercept to trade
# with rho at the singular end), data drawn from the model.
case <- list(
  id = "c-ext-spat-sar-complete",
  kind = "CONTROL",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.89.0 release (2026-12-11)',",
    "'From the release review': LOW, R2 'sar_warn_repeated() warns on a",
    "sar() fit that has a maximum' (y ~ 0 + x + sar(K) on test-sar.R's",
    "complete graph). Here with data drawn from the model: 30 nodes, K",
    "row-standardized complete graph, rho 0.4, slope 1, sigma 1"),
  mechanism = "none",
  family_group = "spatial",
  extension = "frmtmb.spatial",
  re = "sar lag (residual)",
  method = "ML",
  packages = "frmtmb.spatial",
  seed = 9301L,
  data = function(seed) {
    set.seed(seed)
    n <- 30
    K <- (matrix(1, n, n) - diag(n)) / (n - 1)
    d <- data.frame(x = stats::rnorm(n, 1, 1))
    d$y <- as.vector(solve(diag(n) - 0.4 * K, d$x + stats::rnorm(n)))
    attr(d, "K") <- K
    d
  },
  fit = function(d, ...) frm(y ~ 0 + x + sar(K), family = gaussian(),
                             data = d, data2 = list(K = attr(d, "K")), ...),
  ref = list(
    # The SAR lag likelihood in plain R (?sar: A y - X b ~ N(0, sigma^2 I),
    # A = I - rho K): log|A| + sum log dnorm(A y - X b, 0, sigma), rho on
    # (1 / min eigenvalue, 1 / max eigenvalue) of K, as c-ext-spat-sar-lag.
    # The same density, no constant. SE of b from the inverse Hessian over
    # (b, rho, log sigma).
    indep = function(d) {
      K <- attr(d, "K")
      ev <- Re(eigen(K, only.values = TRUE)$values)
      lo <- 1 / min(ev); hi <- 1 / max(ev)
      y <- d$y; x <- d$x; n <- nrow(d)
      nll <- function(p) {
        rho <- lo + (hi - lo) * stats::plogis(p[2])
        A <- diag(n) - rho * K
        e <- as.vector(A %*% y - x * p[1])
        -(as.numeric(determinant(A)$modulus) +
            sum(stats::dnorm(e, 0, exp(p[3]), log = TRUE)))
      }
      best <- NULL
      for (r0 in c(-2, 0, 2)) {
        op <- stats::nlminb(c(1, r0, 0), nll,
                            control = list(rel.tol = 1e-14, eval.max = 5000,
                                           iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- stats::optimHess(best$par, nll)
      list(nll = best$objective,
           se = c("beta:x" = sqrt(diag(solve(H)))[1]),
           how = "sar lag likelihood in plain R (determinant, dnorm)")
    }
  )
)
