# asym_laplace() with both a quantile model and a scale model.
case <- list(
  id = "d-ald-qz-sigz",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.88.0 release', 'From lane",
    "aldglobal2': LOW. asym_laplace() with both `quantile ~ z` and `sigma ~",
    "z` stays local. Construction (the item names none): design E of",
    "dev/aldglobal2-common.R (make_E, seed 5000 + 5) with sigma ~ z added;",
    "of seeds 1 to 8, 6 are 2.6e-3 to 0.128 short of a 45-start",
    "alternating maximization, seed 5 the most (dev/dcorpus-a-aldjoint.R)."),
  mechanism = "quantile",
  family_group = "quantile",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 5005L,
  data = function(seed) {
    n <- 200
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n))
    d$y <- 1 + 0.5 * d$x + rnorm(n)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x, quantile ~ z, sigma ~ z),
                             family = asym_laplace(), data = d, ...),
  ref = list(
    # asym_laplace() fits report no Hessian SEs by design (a kinked
    # objective), so this case scores the value only
    se_scored = FALSE,
    # The alternating maximization of dev/aldglobal2-common.R (alt_max()),
    # written out: the location coefficients by a check-function fit at
    # the current per-row quantiles and scales (exact, a linear program),
    # then BFGS on the quantile and scale coefficients, to a fixed point;
    # 45 starts over the quantile's intercept and both slopes, each end
    # polished on the exact profile (below); 45 alternating starts alone
    # ended 8.0e-3 below route A. The objective is asym_laplace()'s
    # density (brms's), no constant. The package gives an asym_laplace()
    # fit no Hessian SEs by design (a kinked objective), so the two
    # reference Hessians disagree and the reference stays unsettled.
    indep = function(d) {
      y <- d$y
      X <- cbind(1, d$x)
      Z <- cbind(1, d$z)
      ald_ll <- function(mu, s, p) {
        r <- y - mu
        sum(log(p) + log1p(-p) - log(s) - r * (p - (r < 0)) / s)
      }
      rq_b <- function(w, p) {
        cc <- colSums(w * (2 * p - 1) * X)
        M <- 1e4 * (1 + max(abs(y)))
        suppressWarnings(quantreg::rq.wfit(rbind(X, cc), c(y, M),
                                           tau = 0.5, weights = c(w, 1),
                                           method = "br"))$coefficients
      }
      alt <- function(bs, bq) {
        cur <- -Inf
        for (it in 1:300) {
          b <- rq_b(1 / exp(drop(Z %*% bs)), plogis(drop(Z %*% bq)))
          f <- function(t) -ald_ll(drop(X %*% b), exp(drop(Z %*% t[1:2])),
                                   plogis(drop(Z %*% t[3:4])))
          o <- optim(c(bs, bq), f, method = "BFGS",
                     control = list(reltol = 1e-14, maxit = 2000))
          bs <- o$par[1:2]
          bq <- o$par[3:4]
          new <- -o$value
          if (abs(new - cur) < 1e-11) {
            cur <- new
            break
          }
          cur <- new
        }
        list(ll = cur, par = c(bs, bq))
      }
      # the profile in the quantile and scale coefficients, the location
      # coefficients exact at each point, by Nelder-Mead from each
      # alternating maximization's end and again from its own end
      prof <- function(t) {
        w <- 1 / exp(drop(Z %*% t[1:2]))
        p <- plogis(drop(Z %*% t[3:4]))
        b <- tryCatch(rq_b(w, p), error = function(e) NULL)
        if (is.null(b)) return(1e10)
        -ald_ll(drop(X %*% b), 1 / w, p)
      }
      best <- -Inf
      for (q0 in c(0.1, 0.3, 0.5, 0.7, 0.9)) for (ql in c(-1, 0, 1)) {
        for (sl in c(-1, 0, 1)) {
          v <- tryCatch(alt(c(0, sl), c(qlogis(q0), ql)),
                        error = function(e) NULL)
          if (is.null(v)) next
          t <- v$par
          val <- v$ll
          for (k in 1:4) {
            o <- optim(t, prof, control = list(maxit = 4000, reltol = 1e-14))
            if (-o$value <= val + 1e-12) break
            t <- o$par
            val <- -o$value
          }
          best <- max(best, val)
        }
      }
      list(nll = -best,
           how = "alternating maximization then the exact profile, 45 starts")
    }
  )
)
