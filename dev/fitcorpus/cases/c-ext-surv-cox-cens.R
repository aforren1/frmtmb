# cox(): M-spline baseline hazard with simplex weights, right censoring.
case <- list(
  id = "c-ext-surv-cox-cens",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.survival/man/cox.Rd example: set.seed(2), n 200,",
    "rexp times, 30 percent random censoring, bf(time | cens(out) ~ x)"),
  mechanism = "none",
  family_group = "survival",
  extension = "frmtmb.survival",
  re = "none",
  method = "ML",
  packages = "frmtmb.survival",
  seed = 2L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    dd <- data.frame(x = rnorm(n))
    dd$time <- rexp(n, exp(-0.5 + 0.7 * dd$x))
    dd$out <- rbinom(n, 1, 0.3)
    dd
  },
  fit = function(d, ...) frm(bf(time | cens(out) ~ x), family = cox(),
                             data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "time"),
  ref = list(
    # The baseline weights are w = u^2 / sum(u^2) of a linear map u of
    # sbhaz_raw (core mo_simplex()), so every sign pattern of u is another
    # preimage of the same simplex: up to 2^5 isolated maxima of one value,
    # whose sbhaz_raw SEs differ. Where a weight is near 0 two sheets lie
    # 0.18 apart (measured at this seed: a +-0.5 box reached the other
    # one), so a box of +-0.05 around the fit keeps the starts on the
    # fit's sheet. The value is the same on every sheet, and the
    # independent route checks it in a softmax chart.
    box = function(keys, p_fit) {
      i <- grep("^sbhaz_raw:", keys)
      stats::setNames(lapply(i, function(j) p_fit[j] + c(-0.05, 0.05)),
                      keys[i])
    },
    # The likelihood written from scratch, as test-cox.R's 'matches a
    # hand-rolled M-spline PH likelihood' writes it: baseline hazard =
    # M-spline basis (splines2, df 5, degree 3, intercept) times softmax
    # weights, cumulative baseline = the I-spline basis times the same
    # weights; an event row adds log h + log S, a censored row log S.
    # Knots as cox() places them (brms 2.24.0's rule): one interior knot
    # at the median event time, boundary range(time) widened by 1/50 of
    # the range on each side (floored at 0). Same function, no constant.
    indep = function(d) {
      ev <- 1 - d$out
      y <- d$time
      rg <- range(y)
      wd <- rg[2] - rg[1]
      bk <- c(max(rg[1] - wd / 50, 0), rg[2] + wd / 50)
      ik <- unname(stats::median(y[ev == 1]))
      # plain numeric matrices: a splines2 object fails RTMB dispatch
      bas <- function(f) {
        m <- f(y, knots = ik, degree = 3, intercept = TRUE,
               Boundary.knots = bk)
        matrix(as.numeric(m), nrow(m))
      }
      Zb <- bas(splines2::mSpline)
      Zc <- bas(splines2::iSpline)
      X <- cbind(1, d$x)
      nll <- function(p) {
        "c" <- RTMB::ADoverload("c")
        e <- exp(c(0, p$s))
        s <- e / sum(e)
        eta <- as.vector(X %*% p$b)
        bh <- as.vector(Zb %*% s)
        cb <- as.vector(Zc %*% s)
        -sum(ev * (log(bh) + eta) - cb * exp(eta))
      }
      obj <- RTMB::MakeADFun(nll, list(b = c(0, 0), s = rep(0, 4)),
                             silent = TRUE)
      best <- NULL
      for (st in list(obj$par, obj$par + 0.5, obj$par - 0.5)) {
        op <- stats::nlminb(st, obj$fn, obj$gr,
                            control = list(rel.tol = 1e-14, eval.max = 5000,
                                           iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- stats::optimHess(best$par, obj$fn, obj$gr)
      se <- unname(sqrt(diag(solve(H))))[1:2]
      list(nll = best$objective,
           se = c("beta:(Intercept)" = se[1], "beta:x" = se[2]),
           how = "hand-written M-spline PH likelihood (RTMB, splines2 bases)")
    }
  )
)
