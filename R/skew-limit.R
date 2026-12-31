# The half-normal limit of a skew-normal fit. As alpha goes to +Inf or
# -Inf the skew normal becomes a half normal with a hard end, and the
# log-likelihood goes to a finite value that can be above an interior
# maximum. No start of the start check gets there: on a quadrature fit the
# rule is anchored at the estimate and misreads a near-step density, and
# on a fit with no latent effect the starts stop at the interior maximum.
# The limit model is maximized here instead and compared with the fit. Its
# marginal likelihood by quadrature has a closed form in the innermost
# effect. With no latent effect it is a convex problem for each scale
# model (skew_limit_half()).

#' The skew normal's `post$fit_check`: says that the log-likelihood in
#' the half-normal limit is above the fit's, where the maximum of the
#' limit model (skew_limit_fit()) is higher by more than
#' `cert_starts_tol`. Such a fit is at most at a local maximum: on 12
#' groups of 8 rows with `(1 | ga/gb)` the fit stopped at alpha 7.99,
#' 4.2e-3 below the limit, with code 0, and all 16 starts agreed with it.
#'
#' A fit with no latent effect says so in a message: the interior maximum
#' is what a skew-normal regression reports by convention, and on small
#' data a third of such fits are below the limit.
#'
#' @noRd
skew_limit_check <- function(fit, resp) {
  lm <- skew_limit_model(fit, resp)
  if (is.null(lm)) return(invisible(NULL))
  hi <- skew_limit_fit(lm, fit)
  gain <- fit$opt$objective - hi$value
  # a nested rule that did not settle carries its own error, by which it
  # can read the fit too low
  err <- fit[["quad_nested"]][["rule_error"]] %||% NA_real_
  if (!isTRUE(gain > cert_starts_tol + max(err, 0, na.rm = TRUE))) {
    return(invisible(NULL))
  }
  cert_say(
    "skew_normal: the log-likelihood is higher by ",
    format(signif(gain, 3)), " than at the estimate (alpha = ",
    format(lm$alpha, digits = 4), ") as alpha goes to ",
    if (hi$side > 0) "+Inf" else "-Inf", ", where the skew normal ",
    "becomes a half normal. The estimate is at most a local maximum, and ",
    "the limit has no finite alpha to report. A prior on alpha keeps it ",
    "finite", cert = "skew_limit", pars = lm$alpha_name,
    kind = if (!is.null(lm$design)) "message")
  invisible(NULL)
}

#' What the half-normal limit of `fit` is computed from, or NULL where
#' its likelihood has no closed form here or the fit cannot go there: a
#' fit by maximum likelihood with no prior and no box, of one response,
#' with an identity-link mean, one alpha for every row, and no term that
#' reads the distribution function (`cens()`, `trunc()`) or a latent
#' response. By quadrature, random intercepts are in the mean only and on
#' every row. Without quadrature the fit has no latent effect, and
#' `design` is what skew_limit_design() gives.
#'
#' `cell` is each row's level of its innermost block, numbered over all
#' blocks, `outer` each cell's level of the outer block (NULL without
#' one).
#'
#' @noRd
skew_limit_model <- function(fit, resp) {
  frame <- fit$frame
  bd <- if (is.environment(fit$cache)) fit$cache$bounds
  plain <- !isTRUE(fit$quadrature)
  if ((plain && length(fit$obj$env$random)) || isTRUE(fit$REML) ||
        length(fit$spec$responses) != 1L || length(fit$resolved_prior) ||
        any(is.finite(c(bd$lower, bd$upper))) ||
        !is.finite(fit$opt$objective)) {
    return(NULL)
  }
  av <- frame[["aterm_values"]][[resp]]
  if (length(intersect(names(Filter(length, av)),
                       c("cens", "trunc_lb", "trunc_ub"))) ||
        length(frame[["mi_map"]][[resp]])) {
    return(NULL)
  }
  lps <- frame[["linpreds"]][linpred_key(resp, c("mu", "sigma", "alpha"))]
  if (any(vapply(lps, is.null, NA)) ||
        !identical(lps[[1L]][["link"]][["name"]], "identity") ||
        any(vapply(lps, function(lp) !is.null(lp[["nl_body"]]), NA)) ||
        !is.null(lps[[2L]][["Z"]]) || !is.null(lps[[3L]][["Z"]])) {
    return(NULL)
  }
  la <- lps[[3L]]
  nm <- tryCatch(lp_outer_names(fit, la), error = keep_missing(NULL))
  if (length(nm) != 1L || !is.null(la[["offset"]]) ||
        !identical(as.numeric(la[["X"]]), rep(1, NROW(la[["X"]])))) {
    return(NULL)
  }
  out <- list(frame = frame, resp = resp, lps = lps, av = av,
              alpha = la[["link"]]$linkinv(
                unname(fit$estimates[[la[["par"]]]][la[["idx"]]])),
              alpha_name = nm,
              # a log, softplus or squareplus alpha is positive
              sides = if (identical(la[["link"]][["name"]], "identity")) {
                c(1, -1)
              } else 1)
  if (plain) {
    out$design <- skew_limit_design(out, fit$estimates)
    return(if (!is.null(out$design)) out)
  }
  blocks <- frame[["re_blocks"]]
  Z <- lps[[1L]][["Z"]]
  ok <- vapply(blocks, function(bk) {
    bk[["dim"]] == 1L && bk[["covstruct"]] %in% c("us", "diag", "homdiag")
  }, NA)
  if (is.null(Z) || !length(ok) || !all(ok) || !all(Z@x == 1)) return(NULL)
  lev <- lapply(blocks, quad_block_levels, frame = frame)
  nested <- !is.null(fit[["quad_nested"]])
  if (nested) {
    plan <- quad_nest_plan(frame, 2L)
    out$cell <- plan$row_inner
    out$outer <- plan$inner_outer
    out$cell_block <- rep(1L, plan$inner[["n_levels"]])
    out$blocks <- list(plan$inner, plan$outer)
    # a row of no outer level has that effect at zero, which its cell's
    # integral over the outer effect would not read
    if (any(plan$row_inner == 0L) ||
          any(Matrix::rowSums(Z[, plan$outer[["c_idx"]], drop = FALSE]) == 0)) {
      return(NULL)
    }
  } else {
    off <- cumsum(c(0L, vapply(blocks, `[[`, 1L, "n_levels")))
    m <- vapply(seq_along(blocks), function(b) {
      ifelse(lev[[b]] > 0L, lev[[b]] + off[b], 0L)
    }, numeric(frame[["n_obs"]]))
    out$cell <- rowSums(matrix(m, frame[["n_obs"]]))
    out$cell_block <- rep(seq_along(blocks), diff(off))
    out$blocks <- blocks
    # a row of no block has the half normal's end as a hard bound on the
    # fixed effects, where the limit is not smooth
    if (any(out$cell == 0L)) return(NULL)
  }
  # the levels no row reads integrate to 1
  used <- sort(unique(out$cell))
  out$cell <- match(out$cell, used)
  out$cell_block <- out$cell_block[used]
  if (nested) out$outer <- match(out$outer[used], unique(out$outer[used]))
  if (nested) out$rule <- skew_limit_rule()
  out$sd <- lapply(out$blocks, function(bk) {
    pr <- imp_block_prior(bk, imp_prior_scales(list(blocks = list(bk)),
                                               fit$estimates[["theta"]])[[1L]])
    function(theta) {
      sqrt(-0.5 / pr(theta[bk[["theta_idx"]]])[["diag"]][[1L]])
    }
  })
  out
}

#' The highest log-likelihood of the half-normal limit over the fit's
#' other parameters, both ways: `list(value, side, par)`, `value` the
#' negative log-likelihood. The runs begin at the fit, whose mean and
#' standard deviation the limit model shares, and at the fit with each
#' group standard deviation raised to a quarter of sigma: at a group
#' standard deviation near 0 the limit's end is a wall in the fixed
#' effects.
#'
#' @noRd
skew_limit_fit <- function(lm, fit) {
  if (!is.null(lm$design)) return(skew_limit_plain(lm, fit))
  p <- fit$opt$par
  om <- outer_par_map(fit)
  free <- which(om$names != lm$alpha_name)
  u <- rep_len(fit$par_units %||% 1, length(p))[free]
  sg <- tryCatch(stats::median(skew_limit_rows(lm, fit$estimates)$sigma),
                 error = keep_missing(NA_real_))
  p1 <- p[free]
  th <- which(om$comp[free] == "theta")
  p1[th] <- pmax(p1[th], log(sg / 4))
  starts <- unique(list(p[free], p1))
  best <- list(value = Inf, side = 1, par = NULL)
  # the end is the smallest of a cell's rows, so the limit has kinks in
  # the fixed effects where two rows tie, and nlminb stops on one: 4.8e-4
  # short on a gap of 4.2e-3, up to 4.7e-3 short on 16 designs with
  # `(1 | g)`. Simplex runs step off it (0 on the 16). A run that
  # ends well below or above the fit decides nothing by its last digits,
  # and most end well below; one that ends where an earlier run did, and
  # no higher, would only repeat its simplex runs, which are most of the
  # cost
  ref <- fit$opt$objective
  run <- function(q, fn, done) {
    o <- stats::nlminb(q, fn, control = list(rel.tol = 1e-4))
    if (o$objective > ref + 1) return(o)
    o <- stats::nlminb(o$par, fn)
    if (o$objective >= done$value && max(abs(o$par * u - done$par)) < 0.05) {
      return(o)
    }
    for (i in 1:5) {
      if (abs(o$objective - ref) > 0.1) break
      s <- stats::optim(o$par, fn, method = "Nelder-Mead",
                        control = list(reltol = 1e-10, maxit = 500))
      o2 <- stats::nlminb(s$par, fn)
      gained <- o2$objective < o$objective - 1e-4
      if (o2$objective < o$objective) o <- o2
      if (!gained) break
    }
    o
  }
  for (side in lm$sides) {
    done <- list(value = Inf, par = Inf)
    fn <- function(q) {
      full <- replace(p, free, q * u)
      v <- tryCatch(
        se_quiet(skew_limit_nll(lm, outer_into_template(
          fit$estimates, full, lm$frame), side)),
        error = function(e) NA_real_)
      if (is.finite(v)) v else 1e100
    }
    for (st in starts) {
      o <- tryCatch(run(st / u, fn, done), error = function(e) NULL)
      if (is.null(o) || o$objective >= done$value) next
      done <- list(value = o$objective, side = side, par = o$par * u)
      if (done$value < best$value) best <- done
    }
  }
  best
}

#' The limit model of a fit with no latent effect, on the rows of positive
#' weight: the mean's design `X` with its response `y` (less an offset),
#' the weights `w`, and the log scale up to a constant, `log_h + R gamma`,
#' with `gamma` at the fit. NULL where the mean is not linear in its
#' coefficients, or the scale has no constant free to move (`sigma = 1`,
#' `se()`, a scale model on another link than the log).
#'
#' @noRd
skew_limit_design <- function(lm, pars) {
  linear <- vapply(lm$lps[1:2], function(lp) {
    is.null(lp[["constant"]]) &&
      !any(lengths(unclass(lp)[c("mo", "mi", "me")]))
  }, NA)
  y <- as.numeric(lm$frame[["y"]][[lm$resp]])
  X <- as.matrix(lm$lps[[1L]][["X"]])
  sg <- lm$lps[[2L]]
  S <- as.matrix(sg[["X"]])
  n <- length(y)
  if (!all(linear) || !is.null(lm$av[["se"]]) || nrow(X) != n ||
        nrow(S) != n || !ncol(S)) {
    return(NULL)
  }
  w <- rep_len(as.numeric(lm$av[["weights"]] %||% 1), n)
  on <- w > 0
  off <- function(lp) rep_len(as.numeric(lp[["offset"]] %||% 0), n)[on]
  out <- list(X = X[on, , drop = FALSE], y = y[on] - off(lm$lps[[1L]]),
              w = w[on], log_h = off(sg))
  S <- S[on, , drop = FALSE]
  if (ncol(S) == 1L && all(S == S[1L]) && S[1L] != 0 &&
        is.null(sg[["offset"]])) {
    return(out)
  }
  # the coefficients of the constant in the scale's columns: one of them
  # gives way to it, and the constant is profiled out
  a <- qr.coef(qr(S), rep(1, nrow(S)))
  if (!identical(sg[["link"]][["name"]], "log") || anyNA(a) ||
        max(abs(S %*% a - 1)) > 1e-8) {
    return(NULL)
  }
  j <- which.max(abs(a))
  b <- unname(pars[[sg[["par"]]]][sg[["idx"]]])
  out$R <- S[, -j, drop = FALSE]
  out$gamma <- (b - a * b[j] / a[j])[-j]
  if (!ncol(out$R)) out$R <- NULL
  out
}

#' skew_limit_fit() of a fit with no latent effect: the maximum over the
#' mean and the scale's constant is skew_limit_half()'s, and a scale model
#' is searched from the fit.
#'
#' @noRd
skew_limit_plain <- function(lm, fit) {
  d <- lm$design
  best <- list(value = Inf, side = 1, par = NULL)
  for (side in lm$sides) {
    half <- function(g, stop_at = Inf) {
      skew_limit_half(d$X, d$y, d$log_h + if (is.null(d$R)) 0 else
        as.vector(d$R %*% g), d$w, side, stop_at)
    }
    v <- if (is.null(d$R)) {
      half(NULL, fit$opt$objective)$value
    } else {
      # nlminb() asks for the gradient at the point it has just read
      last <- new.env(parent = emptyenv())
      at <- function(g) {
        if (!identical(g, last$g)) {
          last$g <- g
          last$v <- half(g)
        }
        last$v
      }
      tryCatch(stats::nlminb(
        d$gamma, function(g) min(at(g)$value, 1e100),
        function(g) as.vector(crossprod(d$R, at(g)$dlog_h)),
        control = list(rel.tol = 1e-6))$objective,
        error = keep_missing(Inf))
    }
    if (v < best$value) best <- list(value = v, side = side, par = NULL)
  }
  best
}

#' The smallest negative log-likelihood of a half normal with its end at
#' `X b` over `b` and `t`, the row scale `omega = exp(log_h) / t`:
#' `list(value, dlog_h)`, the second its derivative by `log_h`.
#'
#' With `v = -t b` a row's standardized distance to its end,
#' `r = side (t y + X v) exp(-log_h) + sqrt(2 / pi)`, is linear in
#' `(v, t)`, and the likelihood is `-log t + r^2 / 2` a row with
#' `r >= 0`: a convex problem, so a stop is the maximum. The mean is the
#' end plus `side omega sqrt(2 / pi)`, which is why the constant is in `r`
#' and a mean without an intercept is read exactly. A logarithmic barrier
#' of size `mu` on each `r` leaves the value at most `mu` a row too high,
#' so a problem whose value cannot fall to `stop_at` ends early.
#'
#' @noRd
skew_limit_half <- function(X, y, log_h, w, side, stop_at = Inf) {
  n <- length(y)
  fail <- list(value = Inf, dlog_h = rep(0, n))
  q <- qr(cbind(X, y) * exp(-log_h))
  k <- q$rank
  # the mean passes through every row
  if (k <= ncol(X) || n <= k || !all(is.finite(log_h))) return(fail)
  Q <- qr.Q(q)
  # t in the units of the last column, positive
  size <- qr.R(q)[k, k]
  Q[, k] <- Q[, k] * sign(size) * side
  W <- sum(w)
  base <- W * (0.5 * log(2 * pi) - log(2) + log(abs(size))) + sum(w * log_h)
  cc <- sqrt(2 / pi)
  # no entry of Q is above 1, so every row starts inside its end
  u <- c(rep(0, k - 1L), cc / 2)
  r <- as.vector(Q %*% u) + cc
  nll <- function(u, r) -W * log(u[k]) + 0.5 * sum(w * r^2)
  mu <- 1
  repeat {
    for (i in 1:50) {
      g <- as.vector(crossprod(Q, w * r - mu / r))
      g[k] <- g[k] - W / u[k]
      H <- crossprod(Q * sqrt(w + mu / r^2))
      H[k, k] <- H[k, k] + W / u[k]^2
      step <- -chol2inv(chol(H)) %*% g
      dec <- -sum(g * step)
      if (dec < 1e-3 * mu) break
      dr <- as.vector(Q %*% step)
      len <- 0.95 / max(0.95, -dr / r, -step[k] / u[k])
      f0 <- nll(u, r) - mu * sum(log(r))
      while (len > 1e-10) {
        u1 <- u + len * as.vector(step)
        r1 <- r + len * dr
        if (nll(u1, r1) - mu * sum(log(r1)) <= f0 - 0.1 * len * dec) break
        len <- len / 2
      }
      if (len <= 1e-10) break
      u <- u1
      r <- r1
    }
    value <- nll(u, r) + base
    if (mu * n < 1e-5 || value - 2 * mu * n > stop_at) break
    mu <- mu / 20
  }
  list(value = value, dlog_h = w - (w * r - mu / r) * (r - cc))
}

#' The mean and the standard deviation of every row at the fixed effects
#' of `pars`, on doubles.
#'
#' @noRd
skew_limit_rows <- function(lm, pars) {
  n <- lm$frame[["n_obs"]]
  y <- lm$frame[["y"]][[lm$resp]]
  eta <- lapply(lm$lps[1:2], function(lp) {
    as.numeric(lp_eta_fixed(lp, pars, n, list(), lm$frame[["y"]]))
  })
  sigma <- rep_len(resid_sd(lm$lps[[2L]][["link"]]$linkinv(eta[[2L]]),
                            lm$av), n)
  list(y = as.numeric(y), mu = eta[[1L]], sigma = sigma)
}

#' The negative log-likelihood of the half-normal limit at `pars` (its
#' alpha is not read), alpha going to `side * Inf`.
#'
#' With `omega = sigma / sqrt(1 - 2 / pi)` a row's density there is
#' `2 / omega phi((a - v) / omega)` for `v <= a`, `a = side (y - mu) +
#' omega sqrt(2 / pi)` and `v` the row's effect (times `side`). Over a
#' cell's rows that is a Gaussian in `v` cut at the smallest `a`, so the
#' integral against `N(0, sd^2)` is a normal probability. The outer effect
#' shifts every `a` of its cells, and its integral is one-dimensional in a
#' log-concave function (skew_limit_outer()).
#'
#' @noRd
skew_limit_nll <- function(lm, pars, side) {
  r <- skew_limit_rows(lm, pars)
  cell <- lm$cell
  nc <- length(lm$cell_block)
  om <- r$sigma / sqrt(1 - 2 / pi)
  a <- side * (r$y - r$mu) + om * sqrt(2 / pi)
  wt <- rep_len(as.numeric(lm$av[["weights"]] %||% 1), length(a))
  sum_c <- function(x) as.vector(rowsum(x, cell, reorder = TRUE))
  # a row of weight 0 has no density, so no end either
  a_end <- ifelse(wt > 0, a, Inf)
  end <- as.vector(tapply(a_end, cell, min))
  w <- wt / om^2
  s0 <- sum_c(w)
  s1 <- sum_c(w * a)
  s2 <- sum_c(w * a^2)
  c0 <- sum_c(wt * (log(2 / om) - 0.5 * log(2 * pi)))
  sds <- vapply(lm$sd, function(f) f(pars[["theta"]]), 0)
  tau <- sds[lm$cell_block]
  prec <- s0 * tau^2 + 1
  # the log of each cell's integral with its rows shifted by `v`, a
  # column of cells by shifts
  cell_at <- function(v) {
    b1 <- s1 - v * s0
    b2 <- s2 - 2 * v * s1 + v^2 * s0
    m <- tau * b1 / prec
    c0 - 0.5 * log(prec) + 0.5 * tau * b1 * m - 0.5 * b2 +
      stats::pnorm(sqrt(prec) * ((end - v) / tau - m), log.p = TRUE)
  }
  if (is.null(lm$outer)) return(-sum(cell_at(matrix(0, nc, 1L))))
  no <- max(lm$outer)
  -sum(skew_limit_outer(function(u) {
    unname(rowsum(cell_at(sds[[2L]] * u[lm$outer, , drop = FALSE]),
                  lm$outer, reorder = TRUE)) + stats::dnorm(u, log = TRUE)
  }, no, lm$rule))
}

#' `log(int exp(f(u)) du)` for `n` integrals at once, `f` a function of a
#' matrix with a row per integral, log-concave along each. The peak and
#' the two points where the integrand has fallen to `exp(-drop)` of it by
#' repeated grids, then `rule` (skew_limit_rule()) between those points.
#' Its nodes crowd at the upper end, where the ends of the half normals
#' are: with an inner standard deviation near 0 the integrand is cut off
#' there within a small part of the interval, and a rule spread over the
#' interval read the limit 5e-3 too high.
#'
#' @noRd
skew_limit_outer <- function(f, n, rule, reach = 40, drop = 30) {
  row <- seq_len(n)
  grid <- function(a, b, k) a + outer(b - a, seq(0, 1, length.out = k))
  lo <- rep(-reach, n)
  hi <- rep(reach, n)
  for (i in 1:6) {
    u <- grid(lo, hi, 17L)
    j <- max.col(f(u), ties.method = "first")
    lo <- u[cbind(row, pmax(j - 1L, 1L))]
    hi <- u[cbind(row, pmin(j + 1L, 17L))]
  }
  at <- (lo + hi) / 2
  top <- as.vector(f(matrix(at, n, 1L)))
  # the first grid point outside, going out from the peak
  edge <- function(out) {
    inn <- at
    for (i in 1:5) {
      u <- grid(inn, out, 17L)
      j <- pmax(rowSums(f(u) > top - drop), 1L)
      inn <- u[cbind(row, j)]
      out <- u[cbind(row, pmin(j + 1L, 17L))]
    }
    out
  }
  lo <- edge(rep(-reach, n))
  hi <- edge(rep(reach, n))
  len <- hi - lo
  v <- f(lo + outer(len, rule$x)) + rep(rule$lw, each = n)
  m <- v[cbind(row, max.col(v, ties.method = "first"))]
  m + log(rowSums(exp(v - m))) + log(len)
}

#' Gauss-Legendre nodes on (0, 1) and the logs of their weights, on
#' panels that halve toward 1: the rule of skew_limit_outer(), whose
#' integrand can fall off within the last 1e-4 of the interval.
#'
#' @noRd
skew_limit_rule <- function(k = 8L) {
  i <- seq_len(k - 1L)
  J <- matrix(0, k, k)
  J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(J, symmetric = TRUE)
  cut <- c(0:6 / 8, 1 - 2^-(3:14), 1)
  w <- diff(cut)
  mid <- cut[-1L] - w / 2
  list(x = as.vector(outer(e$values / 2, w) + rep(mid, each = k)),
       lw = log(as.vector(outer(e$vectors[1L, ]^2, w))))
}
