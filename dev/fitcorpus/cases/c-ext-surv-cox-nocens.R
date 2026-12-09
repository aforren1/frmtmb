# cox() with no censoring and two covariates.
case <- list(
  id = "c-ext-surv-cox-nocens",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.survival/man/cox_baseline.Rd example (set.seed(1),",
    "n 200, bf(time ~ x)), varied: a second covariate z"),
  mechanism = "none",
  family_group = "survival",
  extension = "frmtmb.survival",
  re = "none",
  method = "ML",
  packages = "frmtmb.survival",
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    dd <- data.frame(x = rnorm(200))
    dd$time <- rexp(200, exp(-0.5 + 0.7 * dd$x))
    # z drawn after the times, so x and time are the example's
    dd$z <- rnorm(200)
    dd
  },
  fit = function(d, ...) frm(bf(time ~ x + z), family = cox(), data = d,
                             ...),
  ulp = function(d, k) fc_ulp_response(d, k, "time"),
  ref = list(
    # The baseline weights are w = u^2 / sum(u^2) of a linear map u of
    # sbhaz_raw (core mo_simplex()), so every sign pattern of u is another
    # preimage of the same simplex: up to 2^5 isolated maxima of one value,
    # whose sbhaz_raw SEs differ. A box of +-0.5 around the fit keeps the
    # starts on the fit's sheet; the value is the same on every sheet.
    box = function(keys, p_fit) {
      i <- grep("^sbhaz_raw:", keys)
      stats::setNames(lapply(i, function(j) p_fit[j] + c(-0.5, 0.5)),
                      keys[i])
    },
    # The hand-written likelihood of c-ext-surv-cox-cens with every row
    # an event; knots as cox() places them (interior knot at the median
    # time, boundary range widened by 1/50 each side, floored at 0).
    indep = function(d) {
      y <- d$time
      rg <- range(y)
      wd <- rg[2] - rg[1]
      bk <- c(max(rg[1] - wd / 50, 0), rg[2] + wd / 50)
      ik <- unname(stats::median(y))
      # plain numeric matrices: a splines2 object fails RTMB dispatch
      bas <- function(f) {
        m <- f(y, knots = ik, degree = 3, intercept = TRUE,
               Boundary.knots = bk)
        matrix(as.numeric(m), nrow(m))
      }
      Zb <- bas(splines2::mSpline)
      Zc <- bas(splines2::iSpline)
      X <- cbind(1, d$x, d$z)
      nll <- function(p) {
        "c" <- RTMB::ADoverload("c")
        e <- exp(c(0, p$s))
        s <- e / sum(e)
        eta <- as.vector(X %*% p$b)
        bh <- as.vector(Zb %*% s)
        cb <- as.vector(Zc %*% s)
        -sum(log(bh) + eta - cb * exp(eta))
      }
      obj <- RTMB::MakeADFun(nll, list(b = c(0, 0, 0), s = rep(0, 4)),
                             silent = TRUE)
      best <- NULL
      for (st in list(obj$par, obj$par + 0.5, obj$par - 0.5)) {
        op <- stats::nlminb(st, obj$fn, obj$gr,
                            control = list(rel.tol = 1e-14, eval.max = 5000,
                                           iter.max = 5000))
        if (is.null(best) || op$objective < best$objective) best <- op
      }
      H <- stats::optimHess(best$par, obj$fn, obj$gr)
      se <- unname(sqrt(diag(solve(H))))[1:3]
      list(nll = best$objective,
           se = c("beta:(Intercept)" = se[1], "beta:x" = se[2],
                  "beta:z" = se[3]),
           how = "hand-written M-spline PH likelihood (RTMB, splines2 bases)")
    }
  )
)
