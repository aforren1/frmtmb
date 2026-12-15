# gaussian y on a raw polynomial of degree 7 in x on [1, 2] with a group
# intercept the data barely carry: nlminb stops at an sd near zero below a
# small interior maximum, and sd_up_escape() restarts from a larger sd.
case <- list(
  id = "c-po-sdup-poly7",
  kind = "CONTROL",
  source = paste(
    "path sd_up_escape (round R2, lane r2cases part 2): its design case,",
    "tests/testthat/test-se-reparam.R reparam_edge_fit(7, 4) 'an sd",
    "stopped near zero below a small interior maximum moves': nlminb",
    "stopped at an sd of 1.9e-6 at code 0, the maximum at 0.033 sigma,",
    "1.2e-3 higher"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(1:20, length.out = 300)))
    d$y <- sin(3 * d$x) + stats::rnorm(300, 0, 0.3)
    for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
    d
  },
  fit = function(d, ...) frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g),
                             data = d, ...),
  ref = list(
    # The profile of the log-likelihood in tau = sd / sigma: per group,
    # I - a J whitens the rows, and the residual of the QR of the whitened
    # design is the GLS residual; maximized in tau by optimize() (the
    # test's reference; a 256-bit computation gives the same maximum).
    # The interior maximum is near tau 0.033, so the search runs on
    # [0, 0.3] and the edge tau = 0 is compared. A grid in tau on [0, 5]
    # (step 0.002) brackets the global maximum, which optimize() then
    # polishes, so route B is global by construction (exhaustive below).
    indep = function(d) {
      X <- cbind(1, as.matrix(d[paste0("x", 1:7)]))
      gi <- split(seq_len(nrow(d)), d$g)
      n <- nrow(d)
      prof <- function(tau) {
        yt <- d$y
        Xt <- X
        ld <- 0
        for (ix in gi) {
          ng <- length(ix)
          a <- (1 - 1 / sqrt(1 + ng * tau^2)) / ng
          yt[ix] <- d$y[ix] - a * sum(d$y[ix])
          Xt[ix, ] <- X[ix, , drop = FALSE] -
            a * rep(colSums(X[ix, , drop = FALSE]), each = ng)
          ld <- ld + log(1 + ng * tau^2)
        }
        rss <- sum(qr.resid(qr(Xt, tol = 1e-12), yt)^2)
        -(n / 2) * log(2 * pi * rss / n) - n / 2 - ld / 2
      }
      grid <- seq(0, 5, by = 0.002)
      pv <- vapply(grid, prof, 0)
      j <- which.max(pv)
      top <- stats::optimize(prof, c(grid[max(j - 1L, 1L)],
                                     grid[min(j + 1L, length(grid))]),
                             maximum = TRUE, tol = 1e-10)
      list(nll = -max(top$objective, pv[j]),
           how = "exact GLS profile in sd / sigma, grid and polish")
    },
    # one start of route A reaching route B's global maximum is enough
    # (settle.R; the first references left it unsettled on "best reached
    # by one start" with route B 8.2e-9 away)
    exhaustive = TRUE,
    # Scored on value only. On a raw polynomial on [1, 2] the Hessian is
    # near singular (smallest eigenvalue ratio at unit diagonal below
    # 1e-15), and the two Hessian routes disagree on which high-order
    # terms are lost, so no route settles the SEs (reference.R: "SE A
    # vs B", "lost sets differ A vs B"). The value is settled.
    se_scored = FALSE
  )
)
