#' Where the descent of a fit with an exact gp() begins.
#'
#' A gaussian response integrates the field out in closed form, so the marginal
#' of the model is cheap on numbers and on a small tape. The fit reads it to
#' choose a start and nothing more: `fit$obj` stays the z tape, every reader and
#' the maximum stay the tape's. From `d / 4` or a start read at unit sd a
#' descent can end at a long field that took the wiggle into sigma, 417 nats
#' short with conv 0 on `2 sin(3x) + x`, n 80, noise 1e-3.
#' Everything the marginal does not cover gets
#' gp_start_scan_units().
#'
#' @name gp-start
#' @noRd
NULL

# Above this many distinct rows of the random design, the marginal's dense
# solve costs more than the descent it would save.
gp_marginal_max_rows <- 1000L

gp_marginal_blocks <- c("gp", "us", "diag", "cs", "homdiag", "smooth", "hsgp")

#' The one predictor of mu, with sigma a constant, when the marginal of the
#' model is a multivariate normal; otherwise `NULL`.
#'
#' @noRd
gp_marginal_gate <- function(frame) {
  spec <- frame[["spec"]]
  if (length(spec$responses) != 1L) return(NULL)
  resp <- spec$responses[[1L]]
  fam <- resp$family
  if (!identical(fam[["family"]], "gaussian")) return(NULL)
  ar <- gp_marginal_ar(frame)
  if (length(resp$nlpars) || isFALSE(ar) ||
        length(frame[["me"]]$terms) || length(frame[["extra_names"]])) {
    return(NULL)
  }
  fixed <- length(frame[["betad_fixed_idx"]]) > 0L
  if (length(setdiff(names(frame[["map"]]), if (fixed) "betad"))) return(NULL)
  tpl <- frame[["par_template"]]
  if (!all(names(tpl) %in% c("beta", "betad", "b", "theta",
                             if (!is.null(ar)) "thetaac"))) {
    return(NULL)
  }
  aterms <- frame[["aterm_values"]][[1L]]
  if (!all(names(aterms) %in% c("se", "se_sigma", "weights"))) return(NULL)
  # the AR transform below mixes rows, so a row's own se or weight would
  # no longer sit on its own diagonal entry
  if (!is.null(ar) && length(aterms)) return(NULL)
  ok <- vapply(frame[["re_blocks"]], function(bk) {
    bk[["covstruct"]] %in% gp_marginal_blocks
  }, NA)
  if (!all(ok)) return(NULL)
  lps <- frame[["linpreds"]]
  mu <- Filter(function(l) identical(l[["dpar"]], "mu"), lps)
  sg <- Filter(function(l) identical(l[["dpar"]], "sigma"), lps)
  if (length(mu) != 1L || length(lps) != length(mu) + length(sg)) return(NULL)
  mu <- mu[[1L]]
  if (!is.null(mu[["constant"]]) || !identical(mu[["par"]], "beta")) {
    return(NULL)
  }
  if (!isTRUE(all.equal(mu[["link"]]$linkfun(c(2, 3)), c(2, 3)))) return(NULL)
  p <- length(mu[["idx"]])
  if (p != NCOL(mu[["X"]]) || p != length(tpl[["beta"]])) return(NULL)
  has_sigma <- FALSE
  sigc <- NULL
  if (length(sg) && !fixed) {
    sg <- sg[[1L]]
    if (NCOL(sg[["X"]]) != 1L || length(tpl[["betad"]]) != 1L ||
          !is.null(sg[["constant"]]) || any(sg[["offset"]] != 0)) {
      return(NULL)
    }
    has_sigma <- TRUE
  } else if (length(sg)) {
    # a constant sigma is a known noise. Read as none, the marginal at
    # sigma = 0.3 stood 1.6e12 from the objective, and its maximum was
    # the start and the convergence proof
    sigc <- as.numeric(sg[[1L]][["constant"]])
    if (!is.null(aterms[["se"]]) && !isTRUE(aterms[["se_sigma"]])) {
      sigc <- NULL
    } else if (!length(sigc) || !all(is.finite(sigc) & sigc > 0)) {
      return(NULL)
    }
  }
  # the AR marginal reads a free sigma only
  if (!is.null(ar) && !has_sigma) return(NULL)
  list(mu = mu, has_sigma = has_sigma, aterms = aterms, sigc = sigc)
}

#' The response's residual term when the marginal reads it exactly: brms's
#' `cov = FALSE` pure AR, `ar(p = )`. `NULL` for no residual term, `FALSE` for
#' one it does not read.
#'
#' That form shifts each row's mean by `sum_k ar_k (y - mu)` at lag `k` in its
#' group, zero before the group's first row, so `A (y - mu)` is white noise
#' with `A` unit lower triangular in time order: `det(A) = 1`, and `A (y - X
#' beta)` is normal with covariance `A V A' + sigma^2 I`. Left to the working
#' response, the field took a step `ar()` reaches as a unit root and stopped
#' 25.9 nats short at conv 0.
#'
#' @noRd
gp_marginal_ar <- function(frame) {
  acs <- frame[["autocor"]] %||% list()
  if (!length(acs)) return(NULL)
  if (length(acs) != 1L) return(FALSE)
  ac <- acs[[1L]]
  if (autocor_is_seam(ac) || !autocor_is_cond(ac) ||
        !identical(ac[["struct"]], "ar") || !identical(ac[["q"]], 0L) ||
        length(ac[["lag_idx"]]) != ac[["p"]]) {
    return(FALSE)
  }
  ac
}

#' The model's marginal over the distinct rows of the random design.
#'
#' Rows with one row of `Z`, one `se` and one weight are sufficient through
#' their mean and a within sum of squares, so the matrix to factor has the size
#' of the positions and not of the rows: 1000 rows on 500 positions factor 500.
#'
#' `V(theta, noise)` is the marginal covariance of the means, on numbers or on
#' the tape; `noise` is sigma^2 plus the row's `se^2` handled inside.
#'
#' @noRd
gp_marginal_setup <- function(frame, max_rows = gp_marginal_max_rows) {
  g <- gp_marginal_gate(frame)
  if (is.null(g)) return(NULL)
  mu <- g$mu
  y <- as.numeric(frame[["y"]][[1L]]) - as.numeric(mu[["offset"]] %||% 0)
  X <- as.matrix(mu[["X"]])
  Z <- mu[["Z"]]
  n <- length(y)
  if (!all(is.finite(y)) || NROW(X) != n || NROW(Z) != n) return(NULL)
  se2 <- g$aterms[["se"]]
  se2 <- if (is.null(se2)) rep(0, n) else as.numeric(se2)^2
  w <- g$aterms[["weights"]]
  w <- if (is.null(w)) rep(1, n) else as.numeric(w)
  # se() alone replaces sigma, and se(sigma = TRUE) adds it (resid_sd()):
  # the gate keeps sigc only for the second
  if (!is.null(g$sigc)) se2 <- se2 + rep_len(g$sigc, n)^2 / w
  gp_marginal_data(y, X, Z, frame[["re_blocks"]], se2, w, g$has_sigma,
                   mu[["idx"]], frame, max_rows)
}

#' The marginal's sufficient statistics and blocks from `y`, `X`, `Z`.
#'
#' @noRd
gp_marginal_data <- function(y, X, Z, re_blocks, se2, w, has_sigma, idx, frame,
                             max_rows = gp_marginal_max_rows) {
  n <- length(y)
  # gp_marginal_gate() has refused every residual term the marginal does not
  # read; a working response's frame has none
  ar <- gp_marginal_ar(frame)
  if (isFALSE(ar)) ar <- NULL
  # a fixed vector, not a draw, so a fit leaves the RNG alone; two rows of Z
  # read one number only when they are the same row
  if (all(se2 == se2[1L]) && all(w == w[1L])) {
    h <- as.vector(Z %*% cos(seq_len(ncol(Z))))
    J <- match(h, unique(h))
  } else {
    J <- seq_len(n)
  }
  u <- max(J)
  if (u > max_rows) return(NULL)
  ard <- if (!is.null(ar)) gp_ar_data(ar, J, u, y, X)
  if (!is.null(ar) && is.null(ard)) return(NULL)
  first <- match(seq_len(u), J)
  nj <- tabulate(J, u)
  ybar <- rowsum(y, J, reorder = TRUE)[, 1L] / nj
  Xbar <- if (ncol(X)) rowsum(X, J, reorder = TRUE) / nj else matrix(0, u, 0L)
  yw <- y - ybar[J]
  Xw <- X - Xbar[J, , drop = FALSE]
  Zu <- Z[first, , drop = FALSE]
  blocks <- lapply(re_blocks, function(bk) {
    Zb <- Zu[, bk[["c_idx"]], drop = FALSE]
    if (length(bk[["theta_idx"]]) == 1L &&
          (bk[["dim"]] == 1L || identical(bk[["covstruct"]], "smooth"))) {
      return(list(kind = "scale", idx = bk[["theta_idx"]],
                  ZZ = as.matrix(Matrix::tcrossprod(Zb))))
    }
    if (identical(bk[["covstruct"]], "gp")) {
      # a row reads one position, times a by-variable: an index, not a product
      nz <- Matrix::summary(methods::as(Zb, "TsparseMatrix"))
      if (nrow(nz) == u && all(tabulate(nz$i, u) == 1L)) {
        o <- order(nz$i)
        return(list(kind = "gp", bk = bk, pos = nz$j[o],
                    mm = tcrossprod(nz$x[o])))
      }
    }
    list(kind = "general", bk = bk, Zb = as.matrix(Zb))
  })
  list(y = ybar, X = Xbar, n = n, u = u, nj = nj, w = w[first],
       se2 = se2[first], ywyw = sum(yw^2), Xwyw = crossprod(Xw, yw),
       XwXw = crossprod(Xw), logn = sum(log(nj)), blocks = blocks,
       has_sigma = has_sigma, idx = idx, frame = frame,
       ar = ard)
}

#' What the AR marginal needs, on numbers. The field lives on the `u`
#' distinct rows of the random design (`J` maps rows to them); the AR term
#' mixes rows, so it is carried by its lags: for lag `k`, the row `k` earlier
#' in the group, or `n + 1` where there is none. `D` is `(y, X)` by row.
#'
#' Where every row is its own position the marginal works on the rows
#' (`direct`). Where rows repeat positions, a panel, it works on the
#' positions: `P' A' A P`, `P' A' A D` and `D' A' A D` are quadratic in the AR
#' coefficients, so their pieces `(L_j P)' (L_k P)` and the like, over lags
#' `j, k` with lag 0 the row itself, are summed once here and combined at each
#' coefficient in `u x u`. Factoring the rows cost 180 s on 1000 rows of 40
#' positions, where the working start took 0.4 s.
#'
#' @noRd
gp_ar_data <- function(ar, J, u, y, X) {
  n <- length(J)
  D <- cbind(y, X)
  out <- list(p = ar[["p"]], idx = ar[["theta_idx"]], lag = ar[["lag_idx"]],
              J = J, D = D, direct = u == n && identical(J, seq_len(n)))
  if (out$direct) return(out)
  rows <- c(list(seq_len(n)), ar[["lag_idx"]])
  Dpad <- rbind(D, 0)
  Pj <- lapply(rows, function(r) {
    ok <- which(r <= n)
    Matrix::sparseMatrix(i = ok, j = J[r[ok]], x = 1, dims = c(n, u))
  })
  Dj <- lapply(rows, function(r) Dpad[r, , drop = FALSE])
  k1 <- seq_along(rows)
  pair <- function(f) lapply(k1, function(j) lapply(k1, function(k) f(j, k)))
  out$PP <- pair(function(j, k) as.matrix(Matrix::crossprod(Pj[[j]], Pj[[k]])))
  out$PD <- pair(function(j, k) as.matrix(Matrix::crossprod(Pj[[j]], Dj[[k]])))
  out$DD <- pair(function(j, k) crossprod(Dj[[j]], Dj[[k]]))
  out
}

#' `A M` for the AR term's `A = I - sum_k ar_k L_k` and a matrix `M` of rows.
#'
#' @noRd
gp_ar_left <- function(M, a, phi) {
  out <- M
  pad <- rbind(M, 0)
  for (k in seq_len(a$p)) out <- out - phi[k] * pad[a$lag[[k]], , drop = FALSE]
  out
}

#' The AR marginal's pieces at one set of AR coefficients. On rows, `A D`. On
#' positions, the factor `R` of `G = P' A' A P` (positive definite: `A P` has
#' full column rank), `K = R'^-1 P' A' A D`, `A D`'s part in the span of `A P`,
#' and `Wd = D' A' A D - K' K`, its part outside, `NULL` where `G` does not
#' factor (far past a unit root).
#'
#' @noRd
gp_ar_proj <- function(s, phi) {
  a <- s$ar
  if (a$direct) return(list(AD = gp_ar_left(a$D, a, phi), phi = phi))
  w <- c(1, -phi)
  comb <- function(L) {
    out <- 0
    for (j in seq_along(w)) for (k in seq_along(w)) {
      out <- out + w[j] * w[k] * L[[j]][[k]]
    }
    out
  }
  G <- comb(a$PP)
  R <- tryCatch(chol(0.5 * (G + t(G))), error = function(e) NULL)
  if (is.null(R)) return(gp_ar_proj_qr(s, phi))
  K <- backsolve(R, comb(a$PD), transpose = TRUE)
  Wd <- comb(a$DD) - crossprod(K)
  list(R = R, K = K, Wd = 0.5 * (Wd + t(Wd)))
}

#' gp_ar_proj() by a QR of `A P` on the rows, where `G` squares a condition
#' number past what a Cholesky factor takes: past a unit root the columns of
#' `A` shrink like `ar^-T` over a series of length `T`.
#'
#' @noRd
gp_ar_proj_qr <- function(s, phi) {
  a <- s$ar
  n <- length(a$J)
  P <- matrix(0, n, s$u)
  P[cbind(seq_len(n), a$J)] <- 1
  AD <- gp_ar_left(a$D, a, phi)
  # no tolerance for rank, which a relative one would misread there; and R's
  # columns must stay in the order of V's
  q <- qr(gp_ar_left(P, a, phi), tol = 0)
  if (q$rank < s$u || !identical(q$pivot, seq_len(s$u))) return(NULL)
  list(K = qr.qty(q, AD)[seq_len(s$u), , drop = FALSE],
       Wd = crossprod(qr.resid(q, AD)), R = qr.R(q))
}

#' The quadratic forms and log determinant of `A (D c)` under the covariance
#' `A P V P' A' + r I`: `Psi` with `c' Psi c` the quadratic form for any
#' coefficients `c` of `D`'s columns. With `W = A P L`, `L L' = V`, and `M = r
#' I + R V R'`: `Psi = Wd / r + K' M^-1 K` and `log det = (n - u) log r + log
#' det M`, so only `u x u` is factored. On rows, `M = A V A' + r I` itself.
#'
#' @noRd
gp_ar_core <- function(s, V, r, pr) {
  if (is.null(pr)) return(NULL)
  a <- s$ar
  if (a$direct) {
    M <- t(gp_ar_left(t(gp_ar_left(V, a, pr$phi)), a, pr$phi))
    K <- pr$AD
  } else {
    M <- pr$R %*% V %*% t(pr$R)
    K <- pr$K
  }
  M <- 0.5 * (M + t(M))
  diag(M) <- diag(M) + r
  Rm <- tryCatch(chol(M), error = function(e) NULL)
  if (is.null(Rm)) return(NULL)
  Psi <- crossprod(backsolve(Rm, K, transpose = TRUE))
  n <- length(a$J)
  ldet <- 2 * sum(log(diag(Rm)))
  if (!a$direct) {
    Psi <- Psi + pr$Wd / r
    ldet <- ldet + (n - s$u) * log(r)
  }
  list(Psi = Psi, ldet = ldet, n = n)
}

#' The AR marginal at one cell, with `beta` by generalized least squares and
#' the common scale in closed form, as gp_marginal_cell().
#'
#' @noRd
gp_ar_cell <- function(s, theta, lr, pr) {
  co <- gp_ar_core(s, gp_marginal_cov(s, theta), exp(lr), pr)
  if (is.null(co)) return(list(value = Inf))
  Psi <- co$Psi
  p <- ncol(Psi) - 1L
  if (p) {
    beta <- tryCatch(solve(Psi[-1L, -1L, drop = FALSE], Psi[-1L, 1L]),
                     error = function(e) NULL)
    if (is.null(beta) || !all(is.finite(beta))) return(list(value = Inf))
  } else beta <- numeric(0)
  cvec <- c(1, -beta)
  s2 <- sum(cvec * (Psi %*% cvec)) / co$n
  if (!isTRUE(s2 > 0)) return(list(value = Inf))
  list(value = 0.5 * (co$n * log(2 * pi * s2) + co$ldet + co$n),
       beta = drop(beta), s = sqrt(s2))
}

#' The AR marginal's negative log density at a full point, on numbers, with
#' the same constant as the fit's objective.
#'
#' @noRd
gp_ar_nll <- function(s, p) {
  sig2 <- exp(2 * as.numeric(p$betad))
  co <- gp_ar_core(s, gp_marginal_cov(s, p$theta), sig2,
                   gp_ar_proj(s, p$thetaac[s$ar$idx]))
  if (is.null(co)) return(Inf)
  cvec <- c(1, -as.numeric(p$beta))
  quad <- sum(cvec * (co$Psi %*% cvec))
  0.5 * (co$n * log(2 * pi) + co$ldet + quad)
}

#' A descent on the AR marginal from one cell, on numbers: the free length
#' scales and sds relative to the first exact gp()'s, the noise ratio and the
#' AR coefficients, with `beta` and the common scale in closed form.
#'
#' @noRd
gp_ar_descend <- function(s, cc) {
  frame <- s$frame
  blocks <- frame[["re_blocks"]]
  sds <- unlist(lapply(blocks, function(bk) {
    si <- cs_entry(bk[["covstruct"]])[["sd_idx"]]
    bk[["theta_idx"]][if (is.function(si)) si(bk) else si]
  }))
  i0 <- blocks[[which(vapply(blocks, function(b) {
    identical(b[["covstruct"]], "gp")
  }, NA))[1L]]][["theta_idx"]][1L]
  th0 <- gp_marginal_theta(frame, 0, cc$rho)
  free <- setdiff(seq_along(th0), c(i0, gp_flat_scales(blocks)))
  np <- length(cc$phi)
  f <- function(q) {
    th <- th0
    th[free] <- q[seq_along(free)]
    phi <- q[length(free) + 1L + seq_len(np)]
    v <- gp_ar_cell(s, th, q[length(free) + 1L], gp_ar_proj(s, phi))$value
    if (is.finite(v)) v else 1e300
  }
  q0 <- c(th0[free], cc$lr, cc$phi)
  o <- tryCatch(suppressWarnings(stats::nlminb(
    q0, f, control = list(iter.max = 300L, eval.max = 600L, rel.tol = 1e-12))),
    error = function(e) NULL)
  if (is.null(o) || !is.finite(o$objective) || o$objective >= 1e300) {
    return(NULL)
  }
  th <- th0
  th[free] <- o$par[seq_along(free)]
  lr <- o$par[length(free) + 1L]
  phi <- o$par[length(free) + 1L + seq_len(np)]
  cv <- gp_ar_cell(s, th, lr, gp_ar_proj(s, phi))
  if (!is.finite(cv$value)) return(NULL)
  th[sds] <- th[sds] + log(cv$s)
  tac <- frame[["par_template"]][["thetaac"]]
  tac[s$ar$idx] <- phi
  list(value = cv$value, beta = as.numeric(cv$beta), theta = th,
       betad = array(log(cv$s) + lr / 2), thetaac = as.numeric(tac))
}

#' The positions in `theta` of the exact gp() length scales no two
#' positions differ along: a level of `gp(x, by = g, scale = FALSE)` seen
#' at one `x`, or a coordinate constant over a level's rows. The likelihood
#' does not read them, and a descent whose gradient is by differences
#' carries them off on rounding, to 1.7e25 where measured.
#'
#' @noRd
gp_flat_scales <- function(blocks) {
  unlist(lapply(blocks, function(bk) {
    if (!identical(bk[["covstruct"]], "gp")) return(NULL)
    flat <- vapply(bk[["aux_D2"]], function(D) !any(D > 0), NA)
    if (isTRUE(bk[["gp_iso"]])) flat <- all(flat)
    bk[["theta_idx"]][-1L][flat]
  }))
}

#' The field and random-effect part of the marginal covariance of the means.
#'
#' An approximate gp() reads its basis's sds from hsgp_sds(), which the
#' tape takes: its `vcov()` reads numbers only, and its error on the tape
#' threw the whole marginal away, so `y ~ g + gp(x, by = g) + gp(x2, k =
#' 10)` and `y ~ gp(x) + gp(x2, k = 10)` started from the working
#' response, which leaves the approximate field out, and stopped up to
#' 14.07 and 29.84 nats short at code 0.
#'
#' @noRd
gp_marginal_cov <- function(s, theta) {
  "[<-" <- RTMB::ADoverload("[<-")
  V <- 0
  for (b in s$blocks) {
    if (identical(b$kind, "scale")) {
      V <- V + exp(2 * theta[b$idx]) * b$ZZ
    } else if (identical(b$kind, "gp")) {
      C <- cs_entry("gp")$vcov(theta[b$bk[["theta_idx"]]], b$bk)
      V <- V + C[b$pos, b$pos, drop = FALSE] * b$mm
    } else if (identical(b$bk[["covstruct"]], "hsgp")) {
      bk <- b$bk
      sd <- hsgp_sds(theta[bk[["theta_idx"]]], bk[["aux_omega"]],
                     bk[["gp_iso"]], gp_cov_of(bk))
      Zs <- b$Zb %*% RTMB::diag(sd, length(sd))
      V <- V + Zs %*% t(Zs)
    } else {
      bk <- b$bk
      C <- cs_entry(bk[["covstruct"]])$vcov(theta[bk[["theta_idx"]]], bk)
      C <- RTMB::matrix(C, bk[["dim"]], bk[["dim"]])
      for (l in seq_len(bk[["n_levels"]])) {
        ii <- (l - 1L) * bk[["dim"]] + seq_len(bk[["dim"]])
        Zl <- b$Zb[, ii, drop = FALSE]
        V <- V + Zl %*% C %*% t(Zl)
      }
    }
  }
  V
}

#' The marginal's negative log density, on the tape. Same constant as the fit's
#' objective, so the two read one number at one point on a gaussian response.
#' With an AR term, on numbers only (gp_ar_nll()).
#'
#' @noRd
gp_marginal_nll <- function(s) {
  function(p) {
    "[<-" <- RTMB::ADoverload("[<-")
    if (!is.null(s$ar)) return(gp_ar_nll(s, p))
    sig2 <- if (s$has_sigma) exp(2 * p$betad) else 0
    noise <- (sig2 / s$w + s$se2) / s$nj
    e <- if (ncol(s$X)) s$y - as.vector(s$X %*% p$beta) else s$y
    V <- gp_marginal_cov(s, p$theta) + RTMB::diag(noise, s$u)
    out <- -sum(RTMB::dmvnorm(e, 0, V, log = TRUE))
    if (s$n > s$u) {
      within <- s$ywyw
      if (ncol(s$X)) {
        within <- within - 2 * sum(p$beta * s$Xwyw) +
          sum(p$beta * as.vector(s$XwXw %*% p$beta))
      }
      den <- sig2 / s$w[1L] + s$se2[1L]
      out <- out + 0.5 * within / den +
        0.5 * (s$n - s$u) * log(2 * pi * den) + 0.5 * s$logn
    }
    out
  }
}

#' One cell of the coarse scan on numbers: beta by generalized least squares, and
#' with `sigma` free and no `se()` a common scale of the whole covariance read in
#' closed form, so the grid has only the length scales and the noise ratio.
#'
#' `theta` holds the sds on the scale `1` when `lr` is given. With a known noise
#' `noise` is sigma^2 and the scale `s` is the caller's. Returns the value and the
#' point.
#'
#' @noRd
gp_marginal_cell <- function(s, theta, lr, s0 = NULL) {
  if (!is.null(s$ar)) return(gp_ar_cell(s, theta, lr, s$pr))
  r <- exp(lr)
  known <- !is.null(s0)
  Cb <- gp_marginal_cov(s, theta)
  y <- s$y
  X <- s$X
  den <- if (!known) r / s$w else
    (if (s$has_sigma) r * s0^2 else 0) / s$w + s$se2
  V <- (if (known) s0^2 * Cb else Cb)
  diag(V) <- diag(V) + den / s$nj
  R <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(R)) return(list(value = Inf))
  wy <- backsolve(R, y, transpose = TRUE)
  p <- ncol(X)
  wX <- if (p) backsolve(R, X, transpose = TRUE) else matrix(0, s$u, 0L)
  den1 <- den[1L]
  has_within <- s$n > s$u
  XtX <- crossprod(wX) + (if (has_within) s$XwXw / den1 else 0)
  Xty <- crossprod(wX, wy) + (if (has_within) s$Xwyw / den1 else 0)
  beta <- if (p) tryCatch(solve(XtX, Xty), error = function(e) NULL) else numeric(0)
  if (is.null(beta) || !all(is.finite(beta))) return(list(value = Inf))
  we <- if (p) wy - wX %*% beta else wy
  within <- if (has_within) {
    s$ywyw - (if (p) 2 * sum(beta * s$Xwyw) - sum(beta * (s$XwXw %*% beta)) else 0)
  } else 0
  q <- sum(we^2) + within / (if (has_within) den1 else 1)
  ldet <- 2 * sum(log(diag(R)))
  if (has_within) ldet <- ldet + (s$n - s$u) * log(den1) + s$logn
  if (known) {
    v <- 0.5 * (s$n * log(2 * pi) + ldet + q)
    return(list(value = v, beta = drop(beta), s = s0))
  }
  s2 <- q / s$n
  if (!isTRUE(s2 > 0)) return(list(value = Inf))
  v <- 0.5 * (s$n * log(2 * pi * s2) + ldet + s$n)
  list(value = v, beta = drop(beta), s = sqrt(s2))
}

#' A theta with each exact gp()'s sd at `lsd`, each other block's sds one step
#' below it, and every length scale where `rho` says.
#'
#' @noRd
gp_marginal_theta <- function(frame, lsd, rho = NULL) {
  th <- frame[["par_template"]][["theta"]]
  for (i in seq_along(frame[["re_blocks"]])) {
    bk <- frame[["re_blocks"]][[i]]
    if (identical(bk[["covstruct"]], "gp")) {
      th[bk[["theta_idx"]][1L]] <- lsd
      r <- rho[[as.character(i)]]
      th[bk[["theta_idx"]][-1L]] <- if (is.null(r)) gp_start(bk)[-1L] else log(r)
    } else {
      si <- cs_entry(bk[["covstruct"]])[["sd_idx"]]
      si <- if (is.function(si)) si(bk) else si
      if (length(si)) th[bk[["theta_idx"]][si]] <- lsd - 1
    }
  }
  th
}

#' The marginal's maximum from a coarse grid: local maxima from the best cell of
#' `distinct` different length scales (six for the warm start, 1 of 744 rows
#' short, and four for the working start, where six lose on low-count Poisson and
#' binomial) and from the best `keep` cells overall, the
#' best kept. The best cells overall usually share a basin, and on fresh curves
#' that alone stopped up to 40 nats short. The grid
#' sweeps one block's length scale at a time with the others at the best so far,
#' and then every block's at once, whose best cell is descended from as well
#' (gp_marginal_joint()). A list `value`, `beta`, `betad`, `theta`, or `NULL`
#' where the marginal does not apply or a step fails.
#'
#' @noRd
gp_marginal_max <- function(frame, keep = 3L, distinct = 6L) {
  s <- tryCatch(gp_marginal_setup(frame), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  tryCatch(gp_marginal_opt(s, keep, distinct), error = function(e) NULL)
}

gp_marginal_opt <- function(s, keep = 3L, distinct = 4L,
                            lrs = log(10^c(1, -1, -3, -6, -9))) {
  frame <- s$frame
  blocks <- frame[["re_blocks"]]
  gpi <- which(vapply(blocks, function(b) {
    identical(b[["covstruct"]], "gp")
  }, NA))
  has_se <- any(s$se2 > 0)
  res <- if (ncol(s$X)) {
    s$y - s$X %*% qr.solve(s$X * sqrt(s$nj), s$y * sqrt(s$nj))
  } else s$y
  sy <- sqrt(sum(s$nj * res^2) / s$n)
  if (!isTRUE(sy > 0)) sy <- 1
  scales <- if (has_se) sy * c(0.3, 1, 3) else list(NULL)
  # an AR coefficient near the truth and one at a unit root, which takes a
  # step as a persistent residual, are separate maxima on a step-shaped field
  phis <- if (is.null(s$ar)) list(NULL) else {
    lapply(c(0, 0.5, 0.9, 1), function(a) c(a, numeric(s$ar$p - 1L)))
  }
  # one factor of the AR term's design per coefficient, for every cell
  prs <- lapply(phis, function(ph) if (!is.null(s$ar)) gp_ar_proj(s, ph))
  rho <- list()
  cells <- list()
  for (i in gpi) {
    d <- sqrt(max(Reduce(`+`, blocks[[i]][["aux_D2"]])))
    if (!isTRUE(d > 0)) next
    best <- list(value = Inf)
    for (r in d / 2^(0:10)) {
      rho2 <- rho
      rho2[[as.character(i)]] <- r
      for (ip in seq_along(phis)) {
        ph <- phis[[ip]]
        s$pr <- prs[[ip]]
        for (s0 in scales) {
          for (lr in lrs) {
            lsd <- if (is.null(s0)) 0 else log(s0)
            th <- gp_marginal_theta(frame, lsd, rho2)
            cv <- gp_marginal_cell(s, th, lr, s0)
            if (!is.finite(cv$value)) next
            cells[[length(cells) + 1L]] <- list(value = cv$value, rho = rho2,
                                                lr = lr, beta = cv$beta,
                                                s = cv$s, phi = ph)
            if (cv$value < best$value) best <- list(value = cv$value, r = r)
          }
        }
      }
    }
    if (is.finite(best$value)) rho[[as.character(i)]] <- best$r
  }
  if (!length(cells)) return(NULL)
  vals <- vapply(cells, `[[`, 0, "value")
  rk <- vapply(cells, function(cc) {
    paste(signif(unlist(cc$rho), 6), collapse = "_")
  }, "")
  o0 <- order(vals)
  o0 <- o0[!duplicated(rk[o0])]
  ord <- unique(c(o0[seq_len(min(distinct, length(o0)))],
                  order(vals)[seq_len(min(keep, length(vals)))]))
  if (!is.null(s$ar)) {
    # and the best cell at each AR coefficient
    pk <- vapply(cells, function(cc) paste(cc$phi, collapse = "_"), "")
    o1 <- order(vals)
    ord <- unique(c(ord, o1[!duplicated(pk[o1])]))
  }
  nll <- gp_marginal_nll(s)
  old <- RTMB::TapeConfig()
  on.exit(RTMB::TapeConfig(old), add = TRUE)
  RTMB::TapeConfig(matmul = "atomic")
  # from a cell of the grid, or on from an earlier descent (`from`)
  descend <- function(cc, iter = 300L, from = NULL) {
    if (!is.null(s$ar)) return(gp_ar_descend(s, cc))
    p <- if (is.null(from)) {
      list(theta = gp_marginal_theta(frame, log(cc$s), cc$rho))
    } else {
      from["theta"]
    }
    if (ncol(s$X)) p$beta <- (from %||% cc)$beta
    if (s$has_sigma) p$betad <- from$betad %||% (log(cc$s) + cc$lr / 2)
    ob <- RTMB::MakeADFun(nll, p, silent = TRUE)
    # beta in y's units, as everything else here, so the descent does not
    # depend on them
    sc <- ifelse(names(ob$par) == "beta", 1 / sy, 1)
    ctl <- list(iter.max = iter, eval.max = iter + 100L)
    # this descent's own NaN steps are its business: a warning from it
    # would name nothing the caller wrote
    o <- tryCatch(suppressWarnings(stats::nlminb(ob$par, ob$fn, ob$gr,
                                                 scale = sc, control = ctl)),
                  error = function(e) NULL)
    if (is.null(o) || !is.finite(o$objective)) return(NULL)
    pl <- ob$env$parList(o$par)
    list(value = o$objective, beta = as.numeric(pl$beta),
         betad = pl$betad, theta = as.numeric(pl$theta))
  }
  # the AR descent already reads beta and the scale in closed form
  polish <- s$has_sigma && !has_se && is.null(s$ar)
  full_beta <- function(b) {
    bt <- numeric(length(frame[["par_template"]][["beta"]]))
    bt[s$idx] <- b
    bt
  }
  out <- NULL
  found <- list()
  for (k in ord) {
    cand <- descend(cells[[k]])
    if (is.null(cand)) next
    if (all(is.finite(cand$theta))) found[[length(found) + 1L]] <- cand
    if (is.null(out) || cand$value < out$value) out <- cand
  }
  if (is.null(out)) return(NULL)
  alts <- gp_marginal_alts(found, out, blocks[gpi])
  if (polish) out <- gp_marginal_polish(s, out)
  out$alts <- alts
  out$joint <- gp_marginal_joint_max(s, gpi, phis, prs, scales, lrs,
                                     descend, out, polish, full_beta)
  out$beta <- full_beta(out$beta)
  out
}

#' The marginal's maxima from the joint sweeps (gp_marginal_joint()):
#' for each sweep, the best maximum its cells descend to, where it is
#' higher than `out`, the maximum of the sweep of one block at a time, as
#' a list of points (`value`, `beta`, `betad`, `theta`, with the full
#' `beta`), best first; an empty list where neither is. Each is a second
#' start for the fit, never the first: the maximum of the marginal is not
#' the end of the descent that starts there. On `gp(x, x2, by = g, iso =
#' FALSE)` the start at a lower maximum descended to -120.85, past the
#' joint sweep's higher one, where a descent stopped at -145.45 with no
#' warning. For the same reason the sweeps' maxima are not ranked against
#' each other: kept alone, the higher maximum of the second sweep descended
#' to -98.61 where the first's reached -73.98.
#'
#' @noRd
gp_marginal_joint_max <- function(s, gpi, phis, prs, scales, lrs, descend,
                                  out, polish, full_beta) {
  tol <- 1e-8 * max(1, abs(out$value))
  found <- list()
  for (cells in gp_marginal_joint(s, gpi, phis, prs, scales, lrs)) {
    best <- NULL
    from <- vector("list", length(cells))
    # most cells of a long list go to a maximum that loses, and a few steps
    # tell which: only the best go on (an AR term's descent has no steps to
    # cap)
    if (length(cells) > gp_joint_finish && is.null(s$ar)) {
      part <- lapply(cells, descend, iter = gp_cross_iter)
      v <- vapply(part, function(o) o$value %||% Inf, 0)
      top <- order(v)[seq_len(gp_joint_finish)]
      top <- top[is.finite(v[top])]
      cells <- cells[top]
      from <- part[top]
    }
    for (i in seq_along(cells)) {
      cand <- descend(cells[[i]], from = from[[i]])
      if (is.null(cand) || !all(is.finite(cand$theta))) next
      if (is.null(best) || cand$value < best$value) best <- cand
    }
    if (is.null(best)) next
    if (polish) best <- gp_marginal_polish(s, best)
    if (!isTRUE(best$value < out$value - tol)) next
    if (any(vapply(found, function(f) {
      isTRUE(all.equal(f$theta, best$theta, tolerance = 1e-6))
    }, NA))) {
      next
    }
    best$beta <- full_beta(best$beta)
    found <- c(found, list(best))
  }
  found[order(vapply(found, `[[`, 0, "value"))]
}

#' The best cells of a sweep that moves every exact gp()'s length scales
#' at once, each at the same share `2^-k` of its own largest distance, and
#' of a sweep of one unit at a time from its best step, as cells of
#' gp_marginal_opt()'s grid: `steps`, the best cell of each of the
#' `gp_joint_steps` best steps `k`, best first (for two or more blocks),
#' `units`, the second sweep's best cell where it is not one of those, and
#' `cross`, the best of a crossed set (gp_marginal_cross()). An empty list where the model has fewer than two exact length
#' scales.
#'
#' The sweep of one block at a time holds the blocks not yet swept at a
#' quarter of their largest distance. Blocks that share the noise, as the
#' levels of `gp(x, by = g)` do, then read the first block's length scale
#' against noise that the long fields of the others inflate, and the grid
#' finds a long field for every block. On `y ~ g + gp(x, by = g)` with a
#' rough curve (`sin(7 x)`, n 80, noise 0.02) the descent from there
#' stopped 70.75 nats short at code 0 with no warning, and 14 of 40 rows of
#' that grid stopped short.
#'
#' The first sweep moves every length scale together, so it does not
#' reach a field that is rough along one coordinate and smooth along
#' another (`gp(x, x2, by = g, iso = FALSE)`), nor two terms of different
#' roughness (`gp(x2) + gp(x, by = g)`): those stopped up to 25.9 and 9.9
#' nats short at code 0 with no warning. The second sweep starts from the
#' first's best step and moves one unit over the same shares with the
#' others held, each unit once: every length scale of one written term
#' (the levels of a by-term together), then, for a term of several
#' levels, every length scale of one level. A length scale of an `iso =
#' FALSE` block is its own unit, at its own coordinate's largest distance.
#'
#' @noRd
gp_marginal_joint <- function(s, gpi, phis, prs, scales, lrs) {
  frame <- s$frame
  blocks <- frame[["re_blocks"]]
  # per block, its largest distance, and the largest distance along each
  # of its length scales
  d <- vapply(gpi, function(i) {
    sqrt(max(Reduce(`+`, blocks[[i]][["aux_D2"]])))
  }, 0)
  dd <- lapply(gpi, function(i) {
    bk <- blocks[[i]]
    if (length(bk[["theta_idx"]]) > 2L) {
      vapply(bk[["aux_D2"]], function(D) sqrt(max(D)), 0)
    } else sqrt(max(Reduce(`+`, bk[["aux_D2"]])))
  })
  ok <- is.finite(d) & d > 0 &
    vapply(dd, function(v) all(is.finite(v) & v > 0), NA)
  gpi <- gpi[ok]
  d <- d[ok]
  dd <- dd[ok]
  if (sum(lengths(dd)) < 2L) return(list())
  # the best cell with block b's length scales at R[[b]]
  cell_at <- function(R) {
    rho <- stats::setNames(R, as.character(gpi))
    cell <- NULL
    for (ip in seq_along(phis)) {
      s$pr <- prs[[ip]]
      for (s0 in scales) {
        lsd <- if (is.null(s0)) 0 else log(s0)
        th <- gp_marginal_theta(frame, lsd, rho)
        for (lr in lrs) {
          cv <- gp_marginal_cell(s, th, lr, s0)
          if (!is.finite(cv$value)) next
          if (is.null(cell) || cv$value < cell$value) {
            cell <- list(value = cv$value, rho = rho, lr = lr,
                         beta = cv$beta, s = cv$s, phi = phis[[ip]])
          }
        }
      }
    }
    cell
  }
  best <- list()
  for (k in 0:10) {
    cell <- cell_at(Map(function(a, b) rep(a / 2^k, length(b)), d, dd))
    if (!is.null(cell)) best[[length(best) + 1L]] <- cell
  }
  if (!length(best)) return(list())
  v <- vapply(best, `[[`, 0, "value")
  # one block's steps are the cells its own sweep already read
  steps <- if (length(gpi) > 1L) {
    best[order(v)][seq_len(min(gp_joint_steps, length(v)))]
  }
  cur <- best[[which.min(v)]]
  R <- unname(cur$rho)
  terms <- vapply(gpi, function(i) {
    blocks[[i]][["gp_brms"]][["term"]] %||% as.character(i)
  }, "")
  units <- list()
  for (tm in unique(terms)) {
    bb <- which(terms == tm)
    for (j in seq_along(dd[[bb[1L]]])) units <- c(units, list(list(bb, j)))
  }
  for (tm in unique(terms)) {
    bb <- which(terms == tm)
    if (length(bb) < 2L) next
    for (b in bb) {
      for (j in seq_along(dd[[b]])) units <- c(units, list(list(b, j)))
    }
  }
  for (u in units) {
    for (k in 0:10) {
      R2 <- R
      for (b in u[[1L]]) R2[[b]][u[[2L]]] <- dd[[b]][u[[2L]]] / 2^k
      cell <- cell_at(R2)
      if (!is.null(cell) && cell$value < cur$value) {
        cur <- cell
        R <- R2
      }
    }
  }
  units <- if (!any(vapply(steps, function(cc) {
    identical(cc$rho, cur$rho)
  }, NA))) list(cur)
  Filter(length, list(steps = steps, units = units,
                      cross = gp_marginal_cross(cell_at, dd)))
}

#' The best cells of a crossed set of length scales, one coordinate for
#' each: shares `2^-k` of the largest distances `dd`, `k` from 0 to
#' `gp_cross_range` at the points of a Halton sequence. `cell_at(R)` is
#' gp_marginal_joint()'s best cell at the length scales `R`. The cells
#' kept differ from each other by more than `gp_cross_apart` in some `k`,
#' because the best ones overall share a basin.
#'
#' A sweep that moves one length scale at a time misses a maximum that no
#' single move leads to: a short scale in one level of `gp(x, by = g)`
#' pays only with a small noise, which the other fields allow only at
#' scales of their own. `y ~ gp(x2) + gp(x, by = g)` on a step stopped
#' 6.02 nats short so, and none of the start check's 16 starts found it.
#'
#' @noRd
gp_marginal_cross <- function(cell_at, dd) {
  K <- gp_cross_range * halton_points(gp_cross_cells, sum(lengths(dd)))
  cells <- apply(K, 1L, function(k) {
    cell_at(utils::relist(unlist(dd) / 2^k, dd))
  }, simplify = FALSE)
  v <- vapply(cells, function(cc) cc$value %||% Inf, 0)
  kept <- integer(0)
  for (i in order(v)) {
    if (length(kept) >= gp_cross_keep || !is.finite(v[i])) break
    if (all(vapply(kept, function(j) {
      max(abs(K[i, ] - K[j, ])) > gp_cross_apart
    }, NA))) {
      kept <- c(kept, i)
    }
  }
  cells[kept]
}

# The crossed set, chosen on simulated curves and read on
# new ones: 20 of 555 gaussian fits with two or more exact length scales ended
# higher, by up to 14.0 nats, and none lower, for 16 to 19 percent more time.
# Half the descents lost two of the first 15 (3.3 and 1.2 nats). Finishing
# all 16 descents took 157 s of a 400-row marginal where finishing 4 took
# 101 s, and gained 0.05 nats on one row.
gp_cross_cells <- 64L
gp_cross_range <- 7
gp_cross_apart <- 1.5
gp_cross_keep <- 16L
gp_cross_iter <- 10L

# How many of a longer list of cells are descended from to the end
gp_joint_finish <- 4L

# How many steps of the joint sweep, best first, are descended from
# (gp_marginal_joint()). Over 660 fits with two or more exact blocks, 1, 3
# and all 11 steps left 78, 62 and 38 fits silently short (worst 83.2,
# 25.9 and 14.1 nats) at 1.27, 1.37 and 1.87 times the time of the fit,
# and no fit ended lower with any
gp_joint_steps <- 3L

#' The marginal's other local maxima, best first: those whose length scales
#' differ from the maximum's, and from each other's, by more than a factor
#' `1.1` in some exact gp(). Each is a `theta`.
#'
#' @noRd
gp_marginal_alts <- function(found, out, gp_blocks) {
  li <- unlist(lapply(gp_blocks, function(bk) bk[["theta_idx"]][-1L]))
  if (!length(li) || length(found) < 2L) return(list())
  found <- found[order(vapply(found, `[[`, 0, "value"))]
  kept <- list(out$theta)
  alts <- list()
  for (cand in found) {
    far <- vapply(kept, function(th) {
      max(abs(cand$theta[li] - th[li])) > log(1.1)
    }, NA)
    if (!all(far)) next
    kept[[length(kept) + 1L]] <- cand$theta
    alts[[length(alts) + 1L]] <- cand$theta
  }
  alts
}

#' A last descent with `beta` and the common scale read in closed form at each
#' step. On a trend the field also explains, `exp(0.8 x)`, the intercept and the sd
#' move along a long ridge, 38784 against 371, which a descent that carries them
#' stops on: 0.67 nats short with no second point there.
#'
#' @noRd
gp_marginal_polish <- function(s, out) {
  blocks <- s$frame[["re_blocks"]]
  sds <- unlist(lapply(blocks, function(bk) {
    si <- cs_entry(bk[["covstruct"]])[["sd_idx"]]
    bk[["theta_idx"]][if (is.function(si)) si(bk) else si]
  }))
  i0 <- blocks[[which(vapply(blocks, function(b) {
    identical(b[["covstruct"]], "gp")
  }, NA))[1L]]][["theta_idx"]][1L]
  shift <- out$theta[i0]
  th0 <- out$theta
  th0[sds] <- th0[sds] - shift
  free <- setdiff(seq_along(th0), c(i0, gp_flat_scales(blocks)))
  f <- function(q) {
    th <- th0
    th[free] <- q[seq_along(free)]
    gp_marginal_cell(s, th, q[length(q)])$value
  }
  q0 <- c(th0[free], 2 * (out$betad - shift))
  ctl <- list(iter.max = 60L, eval.max = 150L, rel.tol = 1e-12)
  o <- tryCatch(stats::nlminb(q0, f, control = ctl),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o$objective)) return(out)
  # along that ridge the value rounds at 1e-3, and a gradient by differences reads
  # the rounding: nlminb stopped 0.2 nats short where a simplex reaches the maximum
  if (o$convergence != 0L || grepl("X-conv", o$message, fixed = TRUE)) {
    nm <- tryCatch(stats::optim(o$par, f, method = "Nelder-Mead",
                                control = list(maxit = 400L, reltol = 1e-14)),
                   error = function(e) NULL)
    if (!is.null(nm) && is.finite(nm$value) && nm$value < o$objective) {
      o$par <- nm$par
      o$objective <- nm$value
    }
  }
  if (o$objective >= out$value) return(out)
  th <- th0
  th[free] <- o$par[seq_along(free)]
  cv <- gp_marginal_cell(s, th, o$par[length(o$par)])
  th[sds] <- th[sds] + log(cv$s)
  list(value = cv$value, beta = cv$beta, theta = th,
       betad = array(log(cv$s) + o$par[length(o$par)] / 2))
}

#' The outer gradient of a fit whose objective is the marginal of an exact
#' gp(), from the marginal's own tape, or `NULL`. The z tape's gradient runs an
#' inner solve over a dense Hessian each time: at 500 positions the outer
#' Hessian's differences took 11.3 s of a 25 s fit, and the marginal's tape
#' 0.87 s. The fit's own maximum
#' likelihood only, with no prior: anything else is another objective. The two
#' must read one value at `at`, or the z tape keeps the job.
#'
#' The marginal's gradient rounds with the condition of its covariance `V`,
#' where the z tape's does not, so `V` must be well conditioned too: its bound
#' `(trace of the field part + largest noise) / smallest noise` at most
#' `gp_marginal_kappa_max`.
#'
#' Not beside an approximate gp(), which the marginal holds for the start
#' only: there its gradient moved a standard error by 9.1e-5 relative
#' (`y ~ gp(x) + gp(x2, k = 10)`, n 80), and on another fit the
#' differences of the outer Hessian stopped on a non-finite step.
#'
#' @noRd
gp_marginal_outer_gr <- function(fit, at) {
  fr <- fit$frame
  bt <- vapply(fr[["re_blocks"]] %||% list(), function(bk) {
    as.character(bk[["covstruct"]] %||% "")[1L]
  }, "")
  if (!any(bt == "gp") || any(bt == "hsgp")) {
    return(NULL)
  }
  if (isTRUE(fit$REML) || isTRUE(fit$quadrature) || !is.null(fit$importance) ||
        !is.null(fit$beta_whiten) || isTRUE(fit$control$profile) ||
        NROW(fit$prior) > 0L) {
    return(NULL)
  }
  pn <- names(at)
  if (!length(pn) || !all(pn %in% c("beta", "betad", "theta"))) return(NULL)
  s <- tryCatch(gp_marginal_setup(fr, max_rows = Inf),
                error = function(e) NULL)
  if (is.null(s) || s$has_sigma != ("betad" %in% pn)) return(NULL)
  sig2 <- if (s$has_sigma) exp(2 * at[[which(pn == "betad")]]) else 0
  noise <- (sig2 / s$w + s$se2) / s$nj
  th <- unname(at[pn == "theta"])
  vf <- tryCatch(diag(as.matrix(gp_marginal_cov(s, th))),
                 error = function(e) NA_real_)
  kap <- (sum(vf) + max(noise)) / min(noise)
  if (!isTRUE(kap <= gp_marginal_kappa_max)) return(NULL)
  nll <- gp_marginal_nll(s)
  idx <- s$idx
  f <- function(p) {
    if (!is.null(p$beta)) p$beta <- p$beta[idx]
    nll(p)
  }
  pl <- lapply(c(beta = "beta", betad = "betad", theta = "theta"),
               function(k) unname(at[pn == k]))
  pl <- pl[lengths(pl) > 0L]
  old <- RTMB::TapeConfig()
  ob <- tryCatch({
    RTMB::TapeConfig(matmul = "atomic")
    RTMB::MakeADFun(f, pl, silent = TRUE)
  }, error = function(e) NULL, finally = RTMB::TapeConfig(old))
  if (is.null(ob) || !identical(names(ob$par), pn)) return(NULL)
  v <- tryCatch(ob$fn(at), error = function(e) NA_real_)
  v0 <- tryCatch(fit$obj$fn(at), error = function(e) NA_real_)
  if (!isTRUE(abs(v - v0) <= gp_marginal_value_tol * max(1, abs(v0)))) {
    return(NULL)
  }
  function(q) ob$gr(q)
}

# How far apart, relative to the value, the marginal and the z tape may read at
# one point before the z tape keeps the outer Hessian. The inner problem is
# gaussian and linear, so they differ by the inner solve's rounding only.
gp_marginal_value_tol <- 1e-9

# The largest bound on the condition of the marginal's covariance at which it
# gives the outer Hessian. Against the z tape on 377 fits of measured
# sets, the standard errors moved at most 8.7e-8 below 1e6, 5.6e-4 below 1e9,
# and beyond 1e9 by up to 1.0, with 5 sets of NaN standard errors changed; at
# noise 1e-3 the marginal's were 35 percent off an exact 200-bit Hessian and
# the z tape's 3e-5.
gp_marginal_kappa_max <- 1e6

#' The value and length scale a link-scale response reads for each exact gp() a
#' response's mean holds, for what the marginal's gate refuses: another family, a
#' non-identity link, `sigma ~`, `ar()`, `mi()`, `me()`, `mo()`, several responses.
#' Only the blocks' `theta` is taken. A start from where the objective reads unit
#' sd stopped up to 203 nats short on those, conv 0 and silent; 0.78.0 stopped short
#' on the same rows, and on `mi()`, `me()` and `mo()` it did not.
#'
#' A block in a parameter that a nonlinear body of the mean reads gets the same
#' start, from gp_body_start(): with no start for it, `a + b * z` with
#' `a ~ gp(x)` stopped 100 to 114 nats short, conv 0 and silent.
#'
#' `tpl` is the template the descent starts from, which places the body's other
#' coefficients. `body = FALSE` leaves those blocks out, as a caller's `start`
#' does: from a far start the body read a field of sd 1e-11 and stopped 26 and
#' 125 nats below 0.79.1.
#'
#' `mu = FALSE` leaves out the blocks of the mean, whose start does not
#' depend on `tpl`.
#'
#' @return `list(idx, theta, alts, joint, body)`: the positions in the
#'   template's `theta`, their values, the full `theta` vectors at each
#'   other local maximum the working marginal reached (gp_marginal_alts()),
#'   the same at the joint sweep's maximum where it is higher
#'   (gp_marginal_joint_max()), and which of the positions the body start
#'   set, or `NULL`.
#' @noRd
gp_start_working <- function(frame, tpl = frame[["par_template"]],
                             body = TRUE, mu = TRUE) {
  blocks <- Filter(function(bk) identical(bk[["covstruct"]], "gp"),
                   frame[["re_blocks"]] %||% list())
  keys <- vapply(blocks, gp_block_lp, "", frame = frame)
  idx <- integer(0)
  theta <- numeric(0)
  alts <- list()
  joint <- list()
  from_body <- integer(0)
  for (key in setdiff(unique(keys), "")) {
    lp <- frame[["linpreds"]][[key]]
    if (!is.null(lp[["nl_body"]]) || !is.null(lp[["constant"]])) next
    rb <- blocks[keys == key]
    at <- 0L
    from <- integer(0)
    for (i in seq_along(rb)) {
      ti <- rb[[i]][["theta_idx"]]
      rb[[i]][["theta_idx"]] <- at + seq_along(ti)
      at <- at + length(ti)
      from <- c(from, ti)
    }
    fr <- list(re_blocks = rb, par_template = list(theta = numeric(at), beta = 0))
    if (!identical(lp[["dpar"]], "mu")) {
      if (!body) next
      m <- tryCatch(gp_body_start(frame, key, tpl, rb, fr),
                    error = function(e) NULL)
      if (is.null(m) || !all(is.finite(m$theta))) next
      alts <- lapply(alts, function(th) c(th, m$theta))
      joint <- lapply(joint, function(th) c(th, m$theta))
      idx <- c(idx, from)
      theta <- c(theta, m$theta)
      from_body <- c(from_body, from)
      next
    }
    if (!mu) next
    yw <- gp_working_y(frame, lp)
    if (is.null(yw)) next
    off <- as.numeric(lp[["offset"]] %||% 0)
    yw <- yw - off
    ok <- is.finite(yw)
    if (sum(ok) < 3L || NROW(lp[["Z"]]) != length(yw)) next
    n <- sum(ok)
    m <- tryCatch(gp_marginal_opt(
      gp_marginal_data(yw[ok], matrix(1, n, 1L), lp[["Z"]][ok, , drop = FALSE],
                       rb, rep(0, n), rep(1, n), TRUE, 1L, fr)),
      error = function(e) NULL)
    if (is.null(m) || !all(is.finite(m$theta))) next
    # another predictor's alternatives sit beside this one's maximum
    at <- length(theta) + seq_along(from)
    alts <- c(lapply(alts, function(th) c(th, m$theta)),
              lapply(m$alts, function(a) {
                th <- c(theta, m$theta)
                th[at] <- a
                th
              }))
    joint <- c(lapply(joint, function(th) c(th, m$theta)),
               lapply(m$joint, function(jm) {
                 th <- c(theta, m$theta)
                 th[at] <- jm$theta
                 th
               }))
    idx <- c(idx, from)
    theta <- c(theta, m$theta)
  }
  if (length(idx)) list(idx = idx, theta = theta, alts = alts, joint = joint,
                        body = from_body)
}

#' The marginal's maximum for the blocks `rb` of a parameter `a` that a
#' nonlinear body of the mean reads, or `NULL`: gp_marginal_opt() on the body
#' linearized at the template, one Gauss-Newton step. With `y_w` the mean's
#' working response and `eta0` the body at the template with every field at 0,
#' `y_w - eta0 + J_a a0 + sum(J_k b_k0)` is linear in `a`'s coefficients, in
#' each other coefficient `b_k` the body reads and in the field, with the
#' field's rows scaled by `J_a`; the derivatives are central differences. On
#' `a + b * z` that is the linear spelling's marginal, so the body starts where
#' `y ~ z + gp(x)` does: a start from `y` alone read 0.44 nats short on one of
#' 24 rows. With the second descent from
#' 0.79.1's start beside it (gp_second_descent()), a second step from the
#' first step's coefficients never read higher on 48 rows of `exp(a)`,
#' `a * exp(b * z)` and the logistic body, and read up to 44 nats lower on 4;
#' one step alone, with no second descent, is worse than 0.79.1 on 6 of 96
#' rows. Rows where the body barely reads
#' `a` (`|J_a|` under 1e-3 of its largest) are left out, and a coefficient the
#' design cannot tell from the others keeps its start.
#'
#' @noRd
gp_body_start <- function(frame, key, tpl, rb, fr) {
  lp <- frame[["linpreds"]][[key]]
  rn <- lp[["resp"]]
  nl <- frame[["spec"]]$responses[[rn]]$nlpars %||% character(0)
  body <- frame[["linpreds"]][[linpred_key(rn, "mu")]]
  if (!lp[["dpar"]] %in% nl || is.null(body) || is.null(body[["nl_body"]]) ||
        !identical(body[["dpar"]], "mu") ||
        NROW(lp[["Z"]]) != NROW(lp[["X"]])) {
    return(NULL)
  }
  ym <- gp_working_y(frame, body)
  if (is.null(ym)) return(NULL)
  off <- as.numeric(lp[["offset"]] %||% 0)
  # the body with every row of `a` shifted by h
  ev <- function(t, h = 0) {
    f2 <- frame
    f2[["linpreds"]][[key]][["offset"]] <- off + h
    e <- tryCatch(suppressWarnings(nl_body_at(f2, body, t)),
                  error = function(e) NULL)
    if (length(e) == length(ym)) as.numeric(e)
  }
  own <- lp[["idx"]]
  bc <- nl_body_coefs(frame, body)$coefs
  others <- do.call(rbind, lapply(names(bc), function(par) {
    pos <- bc[[par]]
    if (identical(par, lp[["par"]])) pos <- setdiff(pos, own)
    if (length(pos)) data.frame(par = par, pos = pos, stringsAsFactors = FALSE)
  }))
  Xa <- as.matrix(lp[["X"]])
  ba <- tpl[[lp[["par"]]]][own]
  a0 <- off + if (length(ba)) as.numeric(Xa %*% ba) else 0
  h <- 1e-4 * max(1, abs(a0))
  e0 <- ev(tpl)
  e1 <- ev(tpl, h)
  e2 <- ev(tpl, -h)
  if (is.null(e0) || is.null(e1) || is.null(e2)) return(NULL)
  Ja <- (e1 - e2) / (2 * h)
  yt <- ym - e0 + Ja * (a0 - off)
  Xt <- if (ncol(Xa)) Ja * Xa else matrix(0, length(Ja), 0L)
  for (k in seq_len(NROW(others))) {
    par <- others$par[k]
    v <- tpl[[par]][others$pos[k]]
    hk <- 1e-4 * max(1, abs(v))
    tp <- tm <- tpl
    tp[[par]][others$pos[k]] <- v + hk
    tm[[par]][others$pos[k]] <- v - hk
    ep <- ev(tp)
    em <- ev(tm)
    if (is.null(ep) || is.null(em)) next
    Jk <- (ep - em) / (2 * hk)
    if (!all(is.finite(Jk))) next
    yt <- yt + Jk * v
    Xt <- cbind(Xt, Jk)
  }
  ok <- is.finite(yt) & is.finite(Ja) & apply(is.finite(Xt), 1L, all)
  if (sum(ok) < 3L) return(NULL)
  ok <- ok & abs(Ja) > 1e-3 * max(abs(Ja[ok]))
  n <- sum(ok)
  if (n < 3L) return(NULL)
  # a column the rows cannot tell from the others, `a + b` with two
  # intercepts, keeps its start
  q <- qr(Xt[ok, , drop = FALSE])
  keep <- sort(q$pivot[seq_len(q$rank)])
  Zt <- Matrix::Diagonal(x = Ja[ok]) %*% lp[["Z"]][ok, , drop = FALSE]
  f2 <- fr
  f2[["par_template"]][["beta"]] <- numeric(length(keep))
  m <- tryCatch(gp_marginal_opt(
    gp_marginal_data(yt[ok], Xt[ok, keep, drop = FALSE], Zt, rb, rep(0, n),
                     rep(1, n), TRUE, seq_along(keep), f2)),
    error = function(e) NULL)
  if (is.null(m) || !all(is.finite(m$theta))) return(NULL)
  m
}

#' The linear predictor a block's coefficients enter, by name, or `""`.
#'
#' @noRd
gp_block_lp <- function(bk, frame) {
  for (key in names(frame[["linpreds"]])) {
    Z <- frame[["linpreds"]][[key]][["Z"]]
    if (NCOL(Z) < max(bk[["c_idx"]]) || !NROW(Z)) next
    if (Matrix::nnzero(Z[, bk[["c_idx"]], drop = FALSE])) return(key)
  }
  ""
}

#' The response on the scale of its mean's link, clamped at the family's edge, or
#' `NULL` for a family with no such reading (ordinal, categorical, a mixture).
#'
#' @noRd
gp_working_y <- function(frame, lp) {
  key <- as.character(lp[["resp"]])
  y <- frame[["y"]][[key]]
  if (is.null(y) || !is.numeric(y) || !is.null(dim(y))) return(NULL)
  y <- as.numeric(y)
  fam <- tolower(frame[["spec"]]$responses[[key]]$family[["family"]] %||% "")
  link <- lp[["link"]]$linkfun
  if (fam %in% c("lognormal", "shifted_lognormal")) {
    return(gp_finite(log(y)))
  }
  m <- if (fam %in% c("poisson", "negbinomial", "negbinomial2", "geometric")) {
    y + 0.5
  } else if (fam == "binomial") {
    tr <- frame[["aterm_values"]][[key]][["trials"]]
    if (is.null(tr)) return(NULL)
    (y + 0.5) / (as.numeric(tr) + 1)
  } else if (fam == "bernoulli") {
    0.25 + 0.5 * y
  } else if (fam %in% c("gaussian", "student", "skew_normal", "exgaussian",
                        "asym_laplace", "huber", "gen_extreme_value", "gamma",
                        "weibull", "frechet", "exponential", "inverse.gaussian",
                        "beta",
                        "quantile_elf")) {
    y
  } else {
    return(NULL)
  }
  gp_finite(suppressWarnings(link(m)))
}

#' A link's value with what fell off its domain at the nearest value it read. A
#' missing response stays missing.
#'
#' @noRd
gp_finite <- function(v) {
  ok <- is.finite(v)
  if (!any(ok)) return(NULL)
  v[!ok & !is.na(v) & v < 0] <- min(v[ok])
  v[!ok & !is.na(v) & v > 0] <- max(v[ok])
  v[is.nan(v)] <- min(v[ok])
  v
}

#' The outer start with each exact gp() at the marginal's maximum where the
#' marginal applies, at the working response's value and length scale where it
#' does not, and for what neither reaches at the best of a few length scales read
#' from the objective. `start` replaces what it names. A `theta` there turns all
#' of this off, and a `beta` or `betad` replaces only that component: the same
#' spelling with `start = list(beta = 5)` stopped 52 nats short when it threw the
#' warm start away.
#'
#' `to_beta` carries a natural `beta` to the coordinates the tape holds it in.
#' `body = FALSE` turns off the start of a block in a nonlinear body
#' (gp_body_start()), for a caller's own `start`. A restart from a saddle is
#' not the caller's, and keeps it. `relin` leaves the body's second reading
#' at the fit's optimum (gp_body_relin()) to gp_second_descent(); the fit
#' asks it only on the user's own cold start.
#'
#' Beside an approximate gp() the marginal's maximum is the first start and
#' the working response's start, with its own second starts and readings,
#' follows it: the marginal sweeps no approximate field's length scale, and
#' from its maximum `y ~ gp(x) + gp(x2, k = 5)` ended with that field off,
#' 5.27 below the fit the working start reaches.
#'
#' @noRd
gp_start_scan <- function(obj, template, frame, start, to_beta = identity,
                          body = TRUE, relin = body) {
  bks <- Filter(function(bk) identical(bk[["covstruct"]], "gp"),
                frame[["re_blocks"]] %||% list())
  if (!is.null(start[["theta"]])) return(obj)
  if (!length(bks)) {
    if (relin && any(vapply(frame[["re_blocks"]] %||% list(), function(bk) {
      identical(bk[["covstruct"]], "hsgp")
    }, NA))) {
      obj$env$.frmtmb_gp_relin <- list(
        start = function(obj, par) gp_hsgp_relin(obj, frame, par),
        regular = function(obj, o, tol) gp_relin_regular(obj, frame, o, tol))
    }
    return(obj)
  }
  val <- function(tpl) {
    p <- outer_from_template(tpl, obj, frame)
    if (is.null(p)) return(NA_real_)
    v <- tryCatch(obj$fn(p), error = function(e) NA_real_)
    if (isTRUE(is.finite(v))) v else NA_real_
  }
  m <- gp_marginal_max(frame)
  at_point <- function(m) {
    tpl <- template
    if (is.null(start[["beta"]])) tpl[["beta"]] <- to_beta(m$beta)
    tpl[["theta"]][] <- m$theta
    tpl[["theta"]][] <- gp_hsgp_ridge_back(frame, tpl[["theta"]])
    if (!is.null(m$betad) && is.null(start[["betad"]])) {
      tpl[["betad"]][] <- m$betad
    }
    if (!is.null(m$thetaac) && is.null(start[["thetaac"]])) {
      tpl[["thetaac"]][] <- m$thetaac
    }
    v <- val(tpl)
    # the AR marginal restates the objective's density by hand, so it is
    # used only where the objective reads its number at its own point
    if (!is.null(m$thetaac) && !gp_marginal_agrees(m, template, val, to_beta)) {
      v <- NA_real_
    }
    if (is.na(v)) NULL else outer_from_template(tpl, obj, frame)
  }
  # the marginal's start, where the working start follows it
  marg <- NULL
  finish <- function(out, alt) {
    if (!is.null(marg)) {
      alt <- c(marg$alt, list(out$par), alt)
      out$par <- marg$par
    }
    if (length(alt)) out$env$.frmtmb_gp_alt <- alt
    out
  }
  if (!is.null(m)) {
    p <- at_point(m)
    if (!is.null(p)) {
      obj$par <- p
      # the proof check_convergence() reads: a stop at one of these values
      # is at a maximum the marginal found by another route
      obj$env$.frmtmb_gp_marginal <- m$value
      # the joint sweep's maximum is a second start, kept where its
      # descent ends higher (gp_marginal_joint_max())
      alt <- list()
      for (jm in m$joint) {
        pj <- at_point(jm)
        if (is.null(pj)) next
        alt <- c(alt, list(pj))
        obj$env$.frmtmb_gp_marginal <- c(obj$env$.frmtmb_gp_marginal,
                                         jm$value)
      }
      if (!any(vapply(frame[["re_blocks"]] %||% list(), function(bk) {
        identical(bk[["covstruct"]], "hsgp")
      }, NA))) {
        return(finish(obj, alt))
      }
      marg <- list(par = p, alt = alt)
    }
  }
  w <- tryCatch(gp_start_working(frame, template, body = body),
                error = function(e) NULL)
  covered <- integer(0)
  scanned <- template
  if (!is.null(w)) {
    tpl <- template
    tpl[["theta"]][w$idx] <- w$theta
    if (!is.na(val(tpl))) {
      template <- tpl
      covered <- w$idx
    }
  }
  out <- gp_start_scan_units(obj, template, frame, val, covered)
  rl_body <- relin && gp_body_relin_applies(frame, template, to_beta)
  rl_mean <- relin && gp_mean_relin_applies(frame, template, to_beta)
  rl_prof <- rl_mean && gp_profile_applies(frame)
  if (rl_body || rl_mean) {
    out$env$.frmtmb_gp_relin <- list(
      start = function(obj, par) {
        gp_relin_start(obj, frame, par, rl_body, rl_mean, rl_prof)
      },
      regular = function(obj, o, tol) gp_relin_regular(obj, frame, o, tol))
  }
  body <- intersect(covered, w[["body"]])
  if (!length(covered) ||
        (!length(w$alts) && !length(w$joint) && !length(body))) {
    return(finish(out, list()))
  }
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  alt <- list()
  if (length(w$alts)) {
    tpl <- template
    tpl[["theta"]][w$idx] <- w$alts[[1L]]
    if (!is.na(val(tpl))) {
      alt <- c(alt, list(outer_from_template(tpl, obj, frame)))
    }
  }
  # the joint sweep's maximum beside, never in place of, the next one
  for (jt in w$joint) {
    tpl <- template
    tpl[["theta"]][w$idx] <- jt
    if (!is.na(val(tpl))) {
      alt <- c(alt, list(outer_from_template(tpl, obj, frame)))
    }
  }
  if (length(body)) {
    keep <- setdiff(covered, body)
    scanned[["theta"]][keep] <- template[["theta"]][keep]
    p <- gp_start_scan_units(obj, scanned, frame, val, keep)$par
    if (length(p) == length(out$par) && all(is.finite(p))) {
      alt <- c(alt, list(p))
    }
  }
  finish(out, alt)
}

#' A second descent from the working marginal's next local maximum
#' (gp_start_scan()), where it has one, and the better optimum kept. The working
#' response is not the model, and its best maximum can start the descent in a
#' basin of the model's that is not the best: on bernoulli, binomial and
#' low-count Poisson rows the fit stopped 0.2 to 1.07 nats short at conv 0, and
#' the next maximum reached the best of 15 starts.
#'
#' @noRd
gp_second_descent <- function(obj, opt, control, bounds, par_units = NULL,
                              verbose = 0L, tally = NULL) {
  alt <- obj$env$.frmtmb_gp_alt
  relin <- obj$env$.frmtmb_gp_relin
  if (!length(alt) && is.null(relin)) return(opt)
  rm(list = intersect(c(".frmtmb_gp_alt", ".frmtmb_gp_relin"),
                      ls(obj$env, all.names = TRUE)),
     envir = obj$env)
  if (!all(is.finite(opt$par)) || !is.finite(opt$objective)) return(opt)
  saved <- obj_state_save(obj)
  best <- opt
  better <- function(o) {
    !is.null(o) && all(is.finite(o$par)) && is.finite(o$objective) &&
      best$objective - o$objective > 1e-10 * max(1, abs(best$objective))
  }
  descend <- function(p) {
    tryCatch(optimize_obj(obj, control, bounds, par_units, start_par = p,
                          tally = tally),
             error = function(e) NULL)
  }
  runs <- 0L
  for (p in alt) {
    o <- descend(p)
    runs <- runs + 1L
    if (better(o)) best <- o
  }
  # each new optimum moves the body's derivatives, so the linearization is
  # read again from it, a few times at most
  for (k in seq_len(if (is.null(relin)) 0L else gp_body_relin_rounds)) {
    p <- tryCatch(relin$start(obj, best$par), error = function(e) NULL)
    if (is.null(p)) break
    # the first descent's own NaN steps are muffled the same way
    # (fit_error_context()), and this one is never a caller's start
    o <- withCallingHandlers(descend(p), warning = function(w) {
      if (grepl("NA/NaN", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
    runs <- runs + 1L
    # a higher objective is not enough: off the gaussian the Laplace value
    # rises without a maximum where the inner Hessian is near singular or
    # the field is white noise, and a descent can end there
    tol <- control[["grad_tol"]] %||% 1e-3
    if (!better(o) || !isTRUE(tryCatch(relin$regular(obj, o, tol),
                                       error = function(e) FALSE))) {
      break
    }
    best <- o
  }
  obj_settle(obj, opt, best, saved)
  gain <- opt$objective - best$objective
  if (verbose) {
    vb_say("exact gp(): ", runs, " more start(s), gained ",
           format(gain, digits = 3), " in log-likelihood")
  }
  best$gp_second <- c(runs = runs, gain = gain)
  # every optimizer run is in the count, the lost one too: se_check_at_fit()
  # weighs the fit-time Hessian against it
  if (!is.null(tally)) {
    best$evals <- tally$evals
    if (!is.null(best$nonfinite_trials)) best$nonfinite_trials <- tally$n
  }
  best
}

#' Whether a fit gets a start from its body linearized at its own optimum
#' (gp_body_relin()): an exact gp() in a parameter of a nonlinear body, and
#' a `beta` that the tape holds in its natural coordinates, which the body
#' reads.
#'
#' @noRd
gp_body_relin_applies <- function(frame, template, to_beta = identity) {
  b0 <- template[["beta"]]
  if (length(b0)) {
    probe <- seq_along(b0) + 0.5
    if (!isTRUE(all.equal(to_beta(probe), probe, tolerance = 0))) {
      return(FALSE)
    }
  }
  for (bk in frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "gp")) next
    lp <- frame[["linpreds"]][[gp_block_lp(bk, frame)]]
    if (is.null(lp) || identical(lp[["dpar"]], "mu")) next
    nl <- frame[["spec"]]$responses[[lp[["resp"]]]]$nlpars %||% character(0)
    if (lp[["dpar"]] %in% nl) return(TRUE)
  }
  FALSE
}

#' A start for the exact gp() blocks of a nonlinear body's parameters, from
#' the body linearized at the fit's optimum `par` (gp_body_start() at its
#' coefficients), or `NULL` where it reads no other length scale.
#'
#' The body start linearizes at the template, where a multiplicative body
#' scales the field by a derivative that is not the fit's: `a * exp(b *
#' z)` with `a ~ gp(x)` reads `J_a = 1` at `b = 0`, and `b ~ gp(x)` reads
#' `J_b = 0` at `a = 0`, so no start at all. The descent still finds the
#' coefficients and stops at a long field, 36.5 and 5.24 nats short with
#' conv 0 and no warning.
#'
#' @noRd
gp_body_relin <- function(obj, frame, par) {
  pl <- obj$env$parList(par)
  # parList() and outer_from_template() must read one layout, or the
  # start would land elsewhere than the fit's coefficients
  p0 <- outer_from_template(pl, obj, frame)
  if (is.null(p0) || !isTRUE(all.equal(unname(p0), unname(par),
                                       tolerance = 1e-12))) {
    return(NULL)
  }
  w <- gp_start_working(frame, pl, body = TRUE, mu = FALSE)
  if (is.null(w) || !length(w$idx)) return(NULL)
  th <- as.numeric(pl[["theta"]])
  th[w$idx] <- w$theta
  li <- unlist(lapply(frame[["re_blocks"]], function(bk) {
    if (identical(bk[["covstruct"]], "gp") &&
          any(bk[["theta_idx"]] %in% w$idx)) bk[["theta_idx"]][-1L]
  }))
  if (!length(li) ||
        max(abs(th[li] - as.numeric(pl[["theta"]])[li])) <= log(1.1)) {
    return(NULL)
  }
  pl[["theta"]][] <- th
  p <- outer_from_template(pl, obj, frame)
  if (is.null(p) || !all(is.finite(p))) return(NULL)
  p
}

#' Whether a fit gets a start from its mean's working marginal read at its
#' own optimum (gp_mean_relin()): an exact gp() in a linear predictor that
#' is no nonlinear body's parameter, outside the marginal of the model
#' (gp_marginal_max(), which `gp_start_scan()` asks first), and a `beta`
#' the tape holds in its natural coordinates.
#'
#' @noRd
gp_mean_relin_applies <- function(frame, template, to_beta = identity) {
  b0 <- template[["beta"]]
  if (length(b0)) {
    probe <- seq_along(b0) + 0.5
    if (!isTRUE(all.equal(to_beta(probe), probe, tolerance = 0))) {
      return(FALSE)
    }
  }
  length(gp_mean_relin_keys(frame)) > 0L
}

#' The linear predictors whose exact gp() blocks gp_mean_relin() reads.
#'
#' @noRd
gp_mean_relin_keys <- function(frame) {
  keys <- character(0)
  for (bk in frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "gp")) next
    key <- gp_block_lp(bk, frame)
    lp <- frame[["linpreds"]][[key]]
    if (is.null(lp) || !is.null(lp[["nl_body"]]) ||
          !is.null(lp[["constant"]]) || !identical(lp[["par"]], "beta")) {
      next
    }
    nl <- frame[["spec"]]$responses[[lp[["resp"]]]]$nlpars %||% character(0)
    if (lp[["dpar"]] %in% nl) next
    keys <- c(keys, key)
  }
  unique(keys)
}

#' A fit-like list at the outer point `par`, the inner modes solved, for
#' the numeric readers of a fit (eval_dpars(), row_lpdf()) before the fit
#' exists, or `NULL` where parList() does not map back to `par`.
#'
#' @noRd
gp_relin_pfit <- function(obj, frame, par) {
  pl <- solved_par_list(obj, par)
  p0 <- outer_from_template(pl, obj, frame)
  if (is.null(p0) || !isTRUE(all.equal(unname(p0), unname(par),
                                       tolerance = 1e-12))) {
    return(NULL)
  }
  for (nm in intersect(names(frame[["par_template"]]), names(pl))) {
    names(pl[[nm]]) <- names(frame[["par_template"]][[nm]])
  }
  structure(list(frame = frame, spec = frame[["spec"]], estimates = pl,
                 cache = new.env(parent = emptyenv())),
            class = "frmtmb_fit")
}

#' Each row's log density at the fit (`pfit`) with linear predictor `key`
#' shifted by `k * h` for each `k`, times the row's case weight: a matrix,
#' one column per shift. The family's own density (row_lpdf()), so a family
#' needs no slot for its derivatives.
#'
#' @noRd
gp_row_ll_shift <- function(pfit, key, ks, h) {
  fr <- pfit$frame
  lp <- fr[["linpreds"]][[key]]
  r <- lp[["resp"]]
  fam <- pfit$spec$responses[[r]]$family
  y <- fr[["y"]][[r]]
  av <- fr[["aterm_values"]][[r]]
  ex <- fit_extras(pfit, r)
  w <- av[["weights"]] %||% 1
  off0 <- lp[["offset"]]
  if (!length(off0)) off0 <- 0
  vapply(ks, function(k) {
    f2 <- pfit
    f2$frame[["linpreds"]][[key]][["offset"]] <- off0 + k * h
    dp <- eval_dpars(f2)[[r]]
    w * as.numeric(row_lpdf(fam, y, y, dp, av, ex))
  }, numeric(NROW(lp[["X"]])))
}

#' The exact gp() blocks of a fit's linear predictors that are no body's,
#' read again at the fit's optimum `par`: the marginal of the field with
#' each row's log density replaced by its quadratic at the inner mode,
#' `y_w = u + g / w` with known noise `1 / w`, `g` and `w` the row's first
#' and negative second derivative in its predictor `u`. Where the density
#' is gaussian in `u`, as under `sigma ~ z`, this is the model's marginal
#' at the fit's other coefficients. Returns `list(idx, theta)` for the
#' blocks it read, or `NULL`.
#'
#' The start the working response gives (gp_start_working()) reads `y` on
#' the link's scale with unit noise. On low-count Poisson and with a
#' modeled sigma it stopped 1.59 and 1.45 short of a regular maximum at
#' code 0 (on 150 rows).
#'
#' @noRd
gp_mean_relin <- function(obj, frame, par) {
  pfit <- gp_relin_pfit(obj, frame, par)
  if (is.null(pfit)) return(NULL)
  est <- pfit$estimates
  cvec <- expand_b(frame, est[["b"]], est[["theta"]])
  idx <- integer(0)
  theta <- numeric(0)
  for (key in gp_mean_relin_keys(frame)) {
    lp <- frame[["linpreds"]][[key]]
    rb <- Filter(function(bk) {
      identical(bk[["covstruct"]], "gp") && gp_block_lp(bk, frame) == key
    }, frame[["re_blocks"]])
    h <- 1e-3
    l <- tryCatch(gp_row_ll_shift(pfit, key, c(-1, 0, 1), h),
                  error = function(e) NULL)
    if (is.null(l)) next
    g <- (l[, 3L] - l[, 1L]) / (2 * h)
    w <- -(l[, 3L] - 2 * l[, 2L] + l[, 1L]) / h^2
    X <- as.matrix(lp[["X"]])
    Z <- lp_Z(pfit, lp)
    u <- as.vector(X %*% est[["beta"]][lp[["idx"]]]) +
      as.vector(Z %*% cvec)
    gc <- unlist(lapply(rb, `[[`, "c_idx"))
    # the predictor's other blocks stay at their modes
    oc <- setdiff(seq_len(ncol(Z)), gc)
    yt <- u + g / w
    if (length(oc)) yt <- yt - as.vector(Z[, oc, drop = FALSE] %*% cvec[oc])
    ok <- is.finite(yt) & is.finite(w) & w > 0
    if (any(ok)) ok <- ok & w > 1e-8 * max(w[ok])
    # a row far out where its log density is almost linear (quantile_elf())
    # has almost no curvature, and its quadratic promises a gain of
    # g^2 / (2 w) that the density does not have: one such row put the
    # start at a field sd of 2000 for a response of range 3, and the
    # descent from it took 95 percent of a 141 s fit. A row is read where
    # its working response is within about 5.5 of its own noise sds of `u`
    ok <- ok & g^2 < 30 * w
    n <- sum(ok)
    if (n < 3L) next
    at <- 0L
    from <- integer(0)
    for (i in seq_along(rb)) {
      ti <- rb[[i]][["theta_idx"]]
      rb[[i]][["theta_idx"]] <- at + seq_along(ti)
      at <- at + length(ti)
      from <- c(from, ti)
    }
    q <- qr(X[ok, , drop = FALSE])
    keep <- sort(q$pivot[seq_len(q$rank)])
    fr <- list(re_blocks = rb,
               par_template = list(theta = numeric(at),
                                   beta = numeric(length(keep))))
    # the noise is known, so the ratio of noise to field has no grid
    m <- tryCatch(gp_marginal_opt(
      gp_marginal_data(yt[ok], X[ok, keep, drop = FALSE],
                       Z[ok, , drop = FALSE], rb, 1 / w[ok],
                       rep(1, n), FALSE, seq_along(keep), fr),
      lrs = 0),
      error = function(e) NULL)
    if (is.null(m) || !all(is.finite(m$theta))) next
    idx <- c(idx, from)
    theta <- c(theta, m$theta)
  }
  if (length(idx)) list(idx = idx, theta = theta)
}

#' A start for the exact gp() blocks from the readings at the fit's
#' optimum `par`, of the nonlinear body (gp_body_relin()) and of the other
#' linear predictors (gp_mean_relin()), or `NULL` where neither reads
#' another length scale. With `prof`, where neither does, the profile of
#' the length scales (gp_profile_relin()).
#'
#' @noRd
gp_relin_start <- function(obj, frame, par, body, mean, prof = FALSE) {
  p <- if (body) gp_body_relin(obj, frame, par)
  if (!mean) return(p)
  base <- p %||% par
  q <- gp_mean_relin_par(obj, frame, base)
  # the mean's reading holds the other predictors where the fit put them;
  # the profile moves them with the length scales
  if (is.null(q) && is.null(p) && prof) q <- gp_profile_relin(obj, frame, par)
  q %||% p
}

#' The outer point gp_mean_relin() reads at `base`, or `NULL` where it reads
#' no length scale more than a factor 1.1 from the one there.
#'
#' @noRd
gp_mean_relin_par <- function(obj, frame, base) {
  m <- gp_mean_relin(obj, frame, base)
  if (is.null(m)) return(NULL)
  pl <- obj$env$parList(base)
  th0 <- as.numeric(pl[["theta"]])
  th <- th0
  th[m$idx] <- m$theta
  li <- unlist(lapply(frame[["re_blocks"]], function(bk) {
    if (identical(bk[["covstruct"]], "gp") &&
          any(bk[["theta_idx"]] %in% m$idx)) bk[["theta_idx"]][-1L]
  }))
  if (!length(li) || max(abs(th[li] - th0[li])) <= log(1.1)) return(NULL)
  pl[["theta"]][] <- th
  q <- outer_from_template(pl, obj, frame)
  if (is.null(q) || !all(is.finite(q))) return(NULL)
  q
}

#' Whether a fit gets the profile start (gp_profile_relin()): an exact gp()
#' that gp_mean_relin() reads, beside a linear predictor of another
#' parameter whose design varies over the rows, as `sigma ~ z` beside `y ~
#' gp(x)`. The mean's reading holds such a predictor's coefficients, and a
#' higher maximum can move them with the field.
#'
#' @noRd
gp_profile_applies <- function(frame) {
  keys <- gp_mean_relin_keys(frame)
  if (!length(keys)) return(FALSE)
  for (key in setdiff(names(frame[["linpreds"]]), keys)) {
    lp <- frame[["linpreds"]][[key]]
    if (!is.null(lp[["constant"]])) next
    X <- lp[["X"]]
    if (NCOL(X) && NROW(X) > 1L &&
          any(apply(as.matrix(X), 2L, function(v) {
            any(v != v[1L], na.rm = TRUE)
          }))) {
      return(TRUE)
    }
  }
  # or a random effect in such a predictor
  any(vapply(frame[["re_blocks"]] %||% list(), function(bk) {
    !gp_block_lp(bk, frame) %in% c(keys, "")
  }, NA))
}

#' A start from the profile of the exact gp() length scales at the fit's
#' optimum `par`: every length scale of the blocks gp_mean_relin() reads is
#' stepped by `gp_profile_step` from the fit's, and held at each step while
#' every other outer value is optimized, warm from the step before. Down,
#' the steps run to `gp_relin_ls_min` of the median nearest-neighbor gap
#' (below it gp_relin_regular() refuses a descent's end); up, at most
#' `gp_profile_up` steps. Each direction stops at its first point above
#' the fit; the better of the two is the start, else `NULL`. It does not
#' stop where its steps fall far below the fit: a capped step reads below
#' its profile, and on `bf(y ~ gp(x), sigma ~ z)` at low noise a step
#' 22.07 below the fit came before one 19.41 above it. The descent
#' that follows frees the length scales. The first step of each direction
#' runs its optimization to convergence; the later ones at most
#' `gp_profile_iter` iterations, as they only have to show a point above
#' the fit. Run to convergence at every step the ladder cost 4.2 times the
#' fit where capped at 5 it cost 1.0 and found the same 7 rows of the
#' gsigma grid; capped at the first step too, it missed `sigma ~ s(z, k =
#' 5)` on the row of `sigma ~ z` it reaches, where the first step up read
#' 32.11 after 5 iterations and 35.35 after 14, above the fit's 34.41.
#'
#' Under `sigma ~ z` the likelihood can have two maxima that differ in the
#' length scale and in sigma's coefficients together: a start for the field
#' alone, at the fit's sigma, reads the fit's own length scale back. On
#' gsigma `step` n 40 seed 1 the fit stopped 1.45 short at code 0, sigma's
#' z coefficient -0.77 against -2.13 at the higher maximum; the profile at
#' 1.5 times the length scale read 35.35 against the fit's 34.41, and the
#' descent from there reached 35.861222. On the 150 rows of that grid the
#' higher maxima sat from 1.5 times above the fit's length scale to 1/8
#' below it.
#'
#' @noRd
gp_profile_relin <- function(obj, frame, par) {
  pl <- obj$env$parList(par)
  p0 <- outer_from_template(pl, obj, frame)
  if (is.null(p0) || !isTRUE(all.equal(unname(p0), unname(par),
                                       tolerance = 1e-12))) {
    return(NULL)
  }
  keys <- gp_mean_relin_keys(frame)
  bks <- Filter(function(bk) {
    # a field at one position has no length scale to step
    identical(bk[["covstruct"]], "gp") && gp_block_lp(bk, frame) %in% keys &&
      any(vapply(bk[["aux_D2"]], function(D) any(D > 0), NA))
  }, frame[["re_blocks"]] %||% list())
  li <- unlist(lapply(bks, function(bk) bk[["theta_idx"]][-1L]))
  if (!length(li)) return(NULL)
  # the lowest step: no block's length scales below its floor
  room <- min(vapply(bks, function(bk) {
    D <- sqrt(Reduce(`+`, bk[["aux_D2"]]))
    D[D <= 0] <- Inf
    nn <- stats::median(apply(D, 1L, min))
    th <- as.numeric(pl[["theta"]])[bk[["theta_idx"]][-1L]]
    if (!is.finite(nn)) return(0)
    min(th) - log(gp_relin_ls_min * nn)
  }, 0))
  # the length scales' places in the outer vector
  pl2 <- pl
  pl2[["theta"]][li] <- pl2[["theta"]][li] + 1
  p2 <- outer_from_template(pl2, obj, frame)
  if (is.null(p2)) return(NULL)
  at <- which(p2 != p0)
  if (length(at) != length(li) || length(at) >= length(par)) return(NULL)
  f0 <- tryCatch(obj$fn(par), error = function(e) NA_real_)
  if (!isTRUE(is.finite(f0))) return(NULL)
  best <- list(value = f0, par = NULL)
  tol <- 1e-10 * max(1, abs(f0))
  st <- log(gp_profile_step)
  n_down <- max(0L, floor(room / st))
  # TMB starts each inner solve at the modes of the lowest point it has
  # seen, which stays the fit's while the steps read above it, and the
  # gradient solves again from there. The modes of the evaluation before
  # are nearer, and the gradient's solve is then done where it starts
  env <- obj$env
  rs <- env$random.start
  on.exit(env$random.start <- rs, add = TRUE)
  env$random.start <- expression(last.par[random])
  modes <- env$last.par
  for (dir in c(1, -1)) {
    p <- par
    for (k in seq_len(if (dir > 0) gp_profile_up else n_down)) {
      p[at] <- p[at] + dir * st
      fn <- function(q) {
        pp <- p
        pp[-at] <- q
        v <- tryCatch(obj$fn(pp), error = function(e) NaN)
        if (is.finite(v)) return(v)
        # a failed solve leaves its last iterate, which is no start
        env$last.par <- modes
        NaN
      }
      gr <- function(q) {
        pp <- p
        pp[-at] <- q
        g <- tryCatch(obj$gr(pp), error = function(e) NULL)
        if (!is.null(g)) return(as.numeric(g)[-at])
        env$last.par <- modes
        rep(NaN, length(q))
      }
      it <- if (k == 1L) 150L else gp_profile_iter
      ctl <- list(iter.max = it, eval.max = 2L * it)
      o <- tryCatch(suppressWarnings(stats::nlminb(p[-at], fn, gr,
                                                   control = ctl)),
                    error = function(e) NULL)
      if (is.null(o) || !isTRUE(is.finite(o$objective))) break
      p[-at] <- o$par
      if (f0 - o$objective > tol) {
        if (o$objective < best$value) best <- list(value = o$objective, par = p)
        break
      }
    }
  }
  best$par
}

#' A start for the approximate gp() blocks of a fit with no exact one: the
#' best of a grid of length scales and sds read from the objective at the
#' fit's optimum `par`, with every other coefficient where the fit put it,
#' or `NULL`. The length scales run from the positions' span down to half
#' the basis's spacing, and only those more than a factor 1.1 from the
#' fit's are read.
#'
#' The sds read are the fit's own times 0.3, 1 and 3, and the predictor's
#' unit times 0.1 and 1. The Hilbert-space field gets no start of its own:
#' `a * exp(b * z)` with
#' `b ~ gp(x, k = 20)` stopped 1.18 below a theta start, and `pow_a` with
#' `a ~ gp(x, k = 12)` at a length scale of 3e-5 where every basis
#' function weighs the same, 0.94 below a regular maximum, each at code 0
#' with no warning.
#'
#' @noRd
gp_hsgp_relin <- function(obj, frame, par) {
  pl <- obj$env$parList(par)
  p0 <- outer_from_template(pl, obj, frame)
  if (is.null(p0) || !isTRUE(all.equal(unname(p0), unname(par),
                                       tolerance = 1e-12))) {
    return(NULL)
  }
  th0 <- as.numeric(pl[["theta"]])
  units <- tryCatch(predictor_units(frame), error = function(e) numeric(0))
  best <- list(value = Inf, par = NULL)
  for (bk in frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "hsgp")) next
    key <- gp_block_lp(bk, frame)
    u <- if (key %in% names(units)) units[[key]] else 1
    span <- bk[["gp_span"]] %||% 1
    sp <- min(bk[["gp_spacing"]] %||% (span / 10))
    rs <- span * 2^-(0:10)
    rs <- rs[rs >= sp / 2]
    li <- bk[["theta_idx"]][-1L]
    # the fit's own sd beside the predictor's unit: a field in an exponent's
    # coefficient reads sd 0.05, where the unit is 1
    sds <- c(exp(th0[bk[["theta_idx"]][1L]]) * c(0.3, 1, 3), u * c(0.1, 1))
    for (r in rs) {
      if (max(abs(log(r) - th0[li])) <= log(1.1)) next
      for (s in sds) {
        th <- th0
        th[bk[["theta_idx"]][1L]] <- log(s)
        th[li] <- log(r)
        pl[["theta"]][] <- th
        p <- outer_from_template(pl, obj, frame)
        if (is.null(p)) next
        v <- tryCatch(obj$fn(p), error = function(e) NA_real_)
        if (isTRUE(is.finite(v)) && v < best$value) {
          best <- list(value = v, par = p)
        }
      }
    }
  }
  best$par
}

#' Whether a relinearized descent `o` ended at a regular maximum: code 0,
#' its gradient within `tol`, an inner Hessian whose smallest eigenvalue
#' is not near 0, and each length scale between half the median distance
#' from a position to its nearest neighbour (`gp_relin_ls_min`) and ten
#' times the positions' range. Off the gaussian the objective can rise
#' where it is not a maximum. On logistic `a ~ gp(x)` the descent ended at
#' a student() spike (inner eigenvalue 1.97e-7, gradient 1.2e13, code 1),
#' and on bernoulli at a white-noise field, code 0 and no warning; importance
#' sampling read both below the first descent's point. The white-noise field
#' is log-concave, so only its length scale tells it apart, and it is a
#' stationary point at 0.67 of the smallest gap too, or 52 times it beside
#' one near tie, so the bound is read from the median gap, which one close
#' pair does not move.
#'
#' @noRd
gp_relin_regular <- function(obj, frame, o, tol) {
  if (!identical(as.integer(o$convergence), 0L)) return(FALSE)
  g <- obj$gr(o$par)
  if (!all(is.finite(g)) || max(abs(g)) > tol) return(FALSE)
  pl <- obj$env$parList(o$par)
  th <- as.numeric(pl[["theta"]])
  for (bk in frame[["re_blocks"]] %||% list()) {
    if (identical(bk[["covstruct"]], "hsgp")) {
      if (gp_basis_white(bk, th[bk[["theta_idx"]]]) ||
            any(th[bk[["theta_idx"]][-1L]] >
                  log(10 * (bk[["gp_span"]] %||% 1)))) {
        return(FALSE)
      }
      next
    }
    if (!identical(bk[["covstruct"]], "gp")) next
    D <- sqrt(Reduce(`+`, bk[["aux_D2"]]))
    if (NROW(D) < 2L || !any(D > 0)) next
    # a repeated position is no neighbour of its own
    D[D <= 0] <- Inf
    nn <- stats::median(apply(D, 1L, min))
    ls <- exp(th[bk[["theta_idx"]][-1L]])
    if (!all(is.finite(ls)) || any(ls < gp_relin_ls_min * nn) ||
          any(ls > 10 * max(D[is.finite(D)]))) {
      return(FALSE)
    }
  }
  gp_inner_pd(obj, o$par, gp_relin_inner_ev_min)
}

#' Whether every eigenvalue of the inner Hessian at outer point `par`
#' exceeds `cut`, by a sparse Cholesky factor of `H - cut I`, which exists
#' exactly then; `TRUE` for a fit with no random effects. A dense
#' eigendecomposition took 12.75 s and 122 MB beside 4000 random effects.
#'
#' @noRd
gp_inner_pd <- function(obj, par, cut) {
  env <- obj$env
  q <- length(env$random)
  if (!q) return(TRUE)
  obj$fn(par)
  H <- env$spHess(env$last.par, random = TRUE)
  A <- Matrix::forceSymmetric(methods::as(H, "CsparseMatrix")) -
    Matrix::Diagonal(q, cut)
  gp_chol_pd(A)
}

#' Whether a sparse symmetric matrix is positive definite, by its sparse
#' Cholesky factor.
#'
#' CHOLMOD factorizes a matrix with a NaN or an infinite entry without a
#' word (Matrix 1.7.6), so such a matrix answers FALSE before the factor.
#' On a finite matrix that is not positive definite it warns "not positive
#' definite" and then stops ("leading principal minor ... is not
#' positive"); only those two are a FALSE verdict. Any other warning or
#' error reaches the caller, so a new warning from Matrix cannot switch
#' the check off on every fit without a sign.
#'
#' @noRd
gp_chol_pd <- function(A) {
  if (!all(is.finite(A@x))) return(FALSE)
  # a matching condition is turned into one of class gp_not_pd, which
  # unwinds to the verdict; any other one goes on as it came
  to_verdict <- function(cnd) {
    if (grepl("not positive", conditionMessage(cnd), fixed = TRUE)) {
      signalCondition(structure(class = c("gp_not_pd", "condition"),
                                list(message = conditionMessage(cnd),
                                     call = NULL)))
    }
  }
  tryCatch(withCallingHandlers({
    Matrix::Cholesky(A, LDL = FALSE, perm = TRUE)
    TRUE
  }, warning = to_verdict, error = to_verdict),
  gp_not_pd = function(cnd) FALSE)
}

# The shortest length scale a relinearized descent may end at, as a share
# of the median nearest-neighbour distance. The descents kept on sweeps
# of 192 and 122 rows read 1.84 and up; the white-noise
# stationary points of a later check read 0.141 and, beside a
# near tie, 0.079; a tenth of the median gap kept the first.
gp_relin_ls_min <- 0.5

# The smallest eigenvalue of the inner Hessian a relinearized descent may
# end at. A field's coefficients have a unit prior, so where the likelihood
# is log-concave in them the eigenvalue is at least about 1. Over the
# descents of a 122-row sweep that rose, the regular ones read 0.997 to 1,
# the warned stops 1.9e-5 to 5.2e-4, and the spikes 4e-8 to
# 7e-4.
gp_relin_inner_ev_min <- 1e-2

# How many times the body is linearized again at a new optimum. Each round
# costs a working marginal and a descent, and runs only after a round
# that raised the log-likelihood.
gp_body_relin_rounds <- 3L

# The factor of each step of gp_profile_relin(), how many steps it takes
# up, and the iterations of each step's optimization. On the gsigma grid
# the profile first read above the fit 1.5 times above the fit's length
# scale (2 rows) and 1/1.5 to 1/8 below it (5 rows); a ladder up to the
# positions' range found nothing more and cost 4.5 times the fit.
gp_profile_step <- 1.5
gp_profile_up <- 2L
gp_profile_iter <- 5L

#' `theta` with each approximate gp() block below the spacing its basis
#' resolves (gp_basis_white()) moved back along its flat ridge to that
#' limit. There every basis sd is about `sd * prod(ls)^(1/2)` times a
#' constant, for each of brms's kernels, so the sd and the length scales
#' trade along a ridge on which the likelihood barely moves. The
#' marginal's descent ran out on it to a log sd of 2300, the fit stayed
#' there, and its standard errors could not be built. The length scales
#' are set to `gp_basis_white_frac` of the spacing, and the log sd moved
#' to keep `log sd + sum(log ls) / 2` (`D` times the one length scale of
#' an isotropic block).
#'
#' @noRd
gp_hsgp_ridge_back <- function(frame, theta) {
  for (bk in frame[["re_blocks"]] %||% list()) {
    ti <- bk[["theta_idx"]]
    if (!identical(bk[["covstruct"]], "hsgp") ||
          !gp_basis_white(bk, theta[ti])) {
      next
    }
    sp <- bk[["gp_spacing"]]
    old <- theta[ti][-1L]
    new <- if (length(old) == 1L) {
      log(gp_basis_white_frac * max(sp))
    } else log(gp_basis_white_frac * sp)
    w <- if (length(old) == 1L) length(sp) else 1
    theta[ti[1L]] <- theta[ti[1L]] + w * sum(old - new) / 2
    theta[ti[-1L]] <- new
  }
  theta
}

#' Whether the objective at the marginal's maximum reads the marginal's value,
#' to `1e-6` relative: a gaussian field integrates out exactly, so the two
#' differ only by rounding.
#'
#' @noRd
gp_marginal_agrees <- function(m, template, val, to_beta = identity) {
  tpl <- template
  tpl[["beta"]] <- to_beta(m$beta)
  tpl[["theta"]][] <- m$theta
  if (!is.null(m$betad)) tpl[["betad"]][] <- m$betad
  if (!is.null(m$thetaac)) tpl[["thetaac"]][] <- m$thetaac
  v <- val(tpl)
  isTRUE(abs(v - m$value) <= 1e-6 * max(1, abs(v)))
}

#' The best of a few length scales, read from the objective with each field's
#' sd on its predictor's unit and, where the response has a sigma, sigma on a
#' ladder below that. In y's units, because the objective at unit sd against a y
#' of size 1000 reads 4e6 on every length scale and tells them apart by nothing.
#'
#' A field that is rough against its positions has a second maximum at a long
#' length scale with the field near zero, which a descent from a long start ends
#' in. On a predictor whose link has no unit, the unit is 1 and there is no ladder.
#'
#' @noRd
gp_start_scan_units <- function(obj, template, frame, val, covered = integer(0)) {
  bks <- Filter(function(bk) {
    identical(bk[["covstruct"]], "gp") && !any(bk[["theta_idx"]] %in% covered)
  }, frame[["re_blocks"]] %||% list())
  units <- tryCatch(predictor_units(frame), error = function(e) numeric(0))
  best <- template
  fb <- val(best)
  if (is.na(fb)) fb <- Inf
  for (bk in bks) {
    pos <- bk[["theta_idx"]][-1L]
    d <- sqrt(max(Reduce(`+`, bk[["aux_D2"]])))
    if (!isTRUE(d > 0)) next
    key <- gp_block_lp(bk, frame)
    u <- if (key %in% names(units)) units[[key]] else 1
    sg <- gp_scan_sigma_slot(frame, bk)
    ladder <- if (is.null(sg)) NA_real_ else u * c(1, 0.1, 1e-2, 1e-3)
    sg_link <- attr(sg, "linkfun")
    for (r in d / 4^(0:3)) {
      for (nv in ladder) {
        tpl <- best
        tpl[["theta"]][pos] <- log(r)
        tpl[["theta"]][bk[["theta_idx"]][1L]] <- log(u)
        if (!is.na(nv)) tpl[["betad"]][sg] <- sg_link(nv)
        v <- val(tpl)
        if (!is.na(v) && v < fb) {
          fb <- v
          best <- tpl
        }
      }
    }
  }
  p <- outer_from_template(best, obj, frame)
  if (!is.null(p)) obj$par <- p
  obj
}

#' Where a block's response keeps a modeled sigma's intercept in `betad`, with
#' its link as an attribute, or `NULL`. On a block of sigma itself, or on a family
#' without one, there is nothing to ladder.
#'
#' @noRd
gp_scan_sigma_slot <- function(frame, bk) {
  lp <- frame[["linpreds"]][[gp_block_lp(bk, frame)]]
  if (is.null(lp) || !identical(lp[["dpar"]], "mu")) return(NULL)
  for (l in frame[["linpreds"]]) {
    if (!identical(l[["dpar"]], "sigma") || !identical(l[["par"]], "betad") ||
          !identical(l[["resp"]], lp[["resp"]])) {
      next
    }
    icpt <- match("(Intercept)", colnames(l[["X"]]))
    if (is.na(icpt) || !is.null(l[["constant"]])) return(NULL)
    if (l[["idx"]][icpt] %in% frame[["betad_fixed_idx"]]) return(NULL)
    return(structure(l[["idx"]][icpt], linkfun = l[["link"]]$linkfun))
  }
  NULL
}

#' Whether an approximate gp() block's length scales `theta[-1]` lie under
#' `gp_basis_white_frac` of the basis's spacing in every dimension, where
#' every basis function takes nearly the same prior sd: the field is then
#' white noise over the basis, and only `sdgp^2 lscale^D` is determined.
#'
#' @noRd
gp_basis_white <- function(bk, theta) {
  sp <- bk[["gp_spacing"]]
  if (is.null(sp)) return(FALSE)
  ls <- exp(theta[-1L])
  if (length(ls) == 1L) ls <- rep(ls, length(sp))
  isTRUE(all(ls < gp_basis_white_frac * sp))
}

# At a tenth of the spacing the spectral density of the squared
# exponential kernel falls by 5 percent from the basis's lowest frequency
# to its highest. The regular maxima of the gate rows read 0.45 and 4.3 of
# the spacing, their white stops 3e-5.
gp_basis_white_frac <- 0.1

#' Whether an approximate gp() block is at the white limit of its basis,
#' proved on the likelihood: its length scales lie under
#' `gp_basis_white_frac` of the spacing (gp_basis_white()), and along each
#' ridge on which `sdgp^2` times the product of the length scales stays
#' fixed, the objective stays within `se_edge_tol` of the fit's out to the
#' limit, a length scale of 0. Under that gate every basis function's
#' prior variance is within 5 percent of the limit's, and the gap falls as
#' the squared length scale, by exp(-2) per unit of the move: so a move of
#' `se_edge_step` and one of `se_edge_step + se_sd_far` (where the gap is
#' 4e-11 of the gate's, the limit to rounding) bound the ridge. A fit
#' whose length scale sits under the gate at an interior maximum (a prior
#' on lscale) or that stopped on the way there fails, and keeps its
#' warning. The ridges are gp_white_ridge_dirs()'s.
#'
#' The way back is asked too, as se_limit_dir() asks it of a coefficient:
#' along each ridge outward, every `se_edge_step` until the length scale
#' reaches the gate, the objective must not fall by more than `se_edge_tol`.
#' Deep in the white plateau every gradient is about 0, so a fit started
#' there stops there whatever the likelihood does at larger length scales,
#' and the probe toward 0 is level by construction: five resolved fits of
#' a sweep started at 3e-5 of the spacing stopped 3.6 to
#' 14.3 log-likelihood units short, and gained 1.5e-5 to 1.1e-4 at four
#' units outward, where the 13 white fits lose 4.7e-6 to 5.2e-5.
#' Such a stop returns
#' FALSE with attribute `short` TRUE.
#'
#' Kept per block in the fit's cache, since the standard-error check
#' (se_boundary_names()) and the end-of-fit condition (gp_basis_message())
#' ask it of the same point. The objective's state is put back.
#'
#' @noRd
gp_white_ridge <- function(fit, bk) {
  th <- fit$estimates[["theta"]]
  ti <- bk[["theta_idx"]]
  if (!identical(bk[["covstruct"]], "hsgp") || length(ti) < 2L ||
        !gp_basis_white(bk, th[ti])) {
    return(FALSE)
  }
  p <- fit$opt$par
  key <- paste(ti, collapse = "_")
  hit <- if (is.environment(fit$cache)) fit$cache$gp_white[[key]]
  if (!is.null(hit) && identical(hit$par, p)) return(hit$value)
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (length(thpos) != length(th) || length(om$names) != length(p)) {
    return(FALSE)
  }
  pos <- thpos[ti]
  dirs <- gp_white_ridge_dirs(bk)
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  pf <- se_probe_fn(fit)
  fn <- function(q) tryCatch(se_quiet(pf(q)), error = function(e) NA_real_)
  f0 <- fn(p)
  ok <- is.finite(f0)
  short <- FALSE
  at <- function(v, t) {
    q <- p
    q[pos] <- q[pos] + t * v
    fn(q) - f0
  }
  # each ridge's outward moves, to where its length scale reaches the gate
  # an isotropic block leaves the gate where its smallest spacing is
  sp <- if (length(pos) == 2L) min(bk[["gp_spacing"]]) else {
    rep_len(bk[["gp_spacing"]], length(pos) - 1L)
  }
  ls <- exp(th[ti][-1L])
  for (v in dirs) {
    for (t in c(se_edge_step, se_edge_step + se_sd_far)) {
      if (!ok) break
      d <- at(v, t)
      ok <- is.finite(d) && abs(d) <= se_edge_tol
    }
    j <- which(v[-1L] != 0)[1L]
    tg <- log(ls[j] / (gp_basis_white_frac * sp[j]))
    back <- unique(c(-seq(se_edge_step, max(se_edge_step, -tg),
                          by = se_edge_step), tg))
    # asked even where the way to 0 failed, so that the warning can say
    # the fit stopped short
    for (t in back[back < 0]) {
      if (short || !is.finite(f0)) break
      d <- at(v, t)
      if (is.finite(d) && d < -se_edge_tol) {
        ok <- FALSE
        short <- TRUE
      }
    }
  }
  if (short) ok <- structure(ok, short = TRUE)
  if (is.environment(fit$cache)) {
    fit$cache$gp_white[[key]] <- list(par = p, value = ok)
  }
  ok
}

#' The ridges of the approximate gp() blocks that gp_white_ridge() proves at
#' the white limit, one column per ridge over the `np` outer parameters
#' (raw units, gp_white_ridge_dirs()), for the standard-error check to
#' remove as it removes a joint end (cov_from_hessian()). Load-bearing: on
#' a single field the Hessian removed the ridge by itself (260 of 260 white
#' fits of a sweep under 20 roundings), but on
#' `gp(by = f)` with white sub-GPs it did not, and 0.83.0 kept finite
#' standard errors on every one of them on 21 of 21 roundings of sweep row
#' 21 (sdgp 197.7 with a standard error of 4916 on the log scale; on row 3
#' two of four), with no word.
#' NULL when there is none.
#'
#' @noRd
gp_white_dirs <- function(fit, np) {
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (!length(th) || length(thpos) != length(th) ||
        length(om$names) != np) {
    return(NULL)
  }
  out <- NULL
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "hsgp") ||
          !gp_white_ridge(fit, bk)) {
      next
    }
    pos <- thpos[bk[["theta_idx"]]]
    for (v in gp_white_ridge_dirs(bk)) {
      w <- numeric(np)
      w[pos] <- v
      out <- cbind(out, w)
    }
  }
  if (!is.null(out)) colnames(out) <- NULL
  out
}

#' Whether an exact gp() block is at its white limit: each length scale so
#' short that the kernel correlates no two distinct positions by more than
#' `gp_exact_white_corr`, and the likelihood level from there to a length
#' scale of 0. The kernel there is the identity, so the field is an
#' independent effect per position with variance `sdgp^2`, and the length
#' scales are at the end of their range. sdgp is not: a move of it by
#' `se_edge_step` must change the objective by more than `se_edge_tol`,
#' or the field is absent and the standard-error check's verdicts on a sd
#' at zero stand (se_edge_sd()).
#'
#' Each length scale, the rest held, is moved toward 0 by `se_edge_step`
#' and `se_edge_step + se_sd_far` on the log scale, and outward every
#' `se_edge_step` until the kernel reaches the gate. The moves toward 0
#' must stay within `se_edge_tol` of the fit's objective, and none
#' outward may gain more than that. FALSE with attribute `short` where one
#' outward gains: the fit stopped on the way to a maximum at a longer
#' length scale.
#'
#' Without it the verdict followed the Hessian's rounding: on an iid effect
#' per position, 40 positions of 3 rows (one seed) the length scale
#' ended at 0.18 of the smallest gap, level toward 0,
#' and kept a standard error in a fresh process (tier 1 accepted a row of
#' 5.2e-6) but lost it as "concave" in a process that had evaluated the
#' objective at other points, each time with no condition.
#' Kept per block in the fit's cache; the
#' objective's state is put back.
#'
#' @noRd
gp_exact_white <- function(fit, bk) {
  th <- fit$estimates[["theta"]]
  ti <- bk[["theta_idx"]]
  if (!identical(bk[["covstruct"]], "gp") || length(ti) < 2L ||
        is.null(fit$obj) || !gp_exact_white_gate(bk, th[ti])) {
    return(FALSE)
  }
  p <- fit$opt$par
  key <- paste0("exact_", paste(ti, collapse = "_"))
  hit <- if (is.environment(fit$cache)) fit$cache$gp_white[[key]]
  if (!is.null(hit) && identical(hit$par, p)) return(hit$value)
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (length(thpos) != length(th) || length(om$names) != length(p)) {
    return(FALSE)
  }
  pos <- thpos[ti]
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  pf <- se_probe_fn(fit)
  fn <- function(q) tryCatch(se_quiet(pf(q)), error = function(e) NA_real_)
  f0 <- fn(p)
  ok <- is.finite(f0)
  # a field whose sd the likelihood does not read is absent, and its length
  # scale undefined: the standard-error check says so (se_edge_sd())
  if (ok) {
    q <- p
    q[pos[1L]] <- q[pos[1L]] - se_edge_step
    d <- fn(q) - f0
    ok <- is.finite(d) && abs(d) > se_edge_tol
  }
  short <- FALSE
  for (j in seq_along(pos)[-1L]) {
    if (!ok) break
    at <- function(t) {
      q <- p
      q[pos[j]] <- q[pos[j]] + t
      fn(q) - f0
    }
    for (t in c(se_edge_step, se_edge_step + se_sd_far)) {
      if (!ok) break
      d <- at(-t)
      ok <- is.finite(d) && abs(d) <= se_edge_tol
    }
    # outward to where the kernel reaches the gate, at most 10 steps
    t <- 0
    for (k in seq_len(10L)) {
      if (short || !is.finite(f0)) break
      t <- t + se_edge_step
      tj <- th[ti]
      tj[j] <- tj[j] + t
      d <- at(t)
      if (is.finite(d) && d < -se_edge_tol) {
        ok <- FALSE
        short <- TRUE
      }
      if (!gp_exact_white_gate(bk, tj)) break
    }
  }
  if (short) ok <- structure(ok, short = TRUE)
  if (is.environment(fit$cache)) {
    fit$cache$gp_white[[key]] <- list(par = p, value = ok)
  }
  ok
}

#' Whether an exact gp() block's kernel at `theta` (its own: log sdgp, then
#' the log length scales) correlates no two distinct positions by more
#' than `gp_exact_white_corr`.
#'
#' @noRd
gp_exact_white_gate <- function(bk, theta) {
  if (!all(is.finite(theta))) return(FALSE)
  D2 <- Reduce(`+`, bk[["aux_D2"]])
  if (NROW(D2) < 2L) return(FALSE)
  K <- tryCatch(gp_corr(theta, bk), error = function(e) NULL)
  if (is.null(K) || !all(dim(K) == dim(D2))) return(FALSE)
  off <- K[D2 > 0]
  length(off) > 0L && all(is.finite(off)) &&
    max(abs(off)) <= gp_exact_white_corr
}

# The largest correlation between two distinct positions at which an exact
# field counts as white (gp_exact_white()): the approximate field's gate,
# where its spectral density falls 5 percent across the basis
# (gp_basis_white_frac).
gp_exact_white_corr <- 0.05

#' The ridges of an approximate gp() block, over its own parameters (log
#' sdgp, then the log length scales): for an isotropic block in D
#' dimensions one, log sdgp up D/2 and the log length scale down 1; for an
#' anisotropic block one per length scale, log sdgp up 1/2 and that log
#' length scale down 1. Along each `sdgp^2` times the product of the
#' length scales stays fixed.
#'
#' @noRd
gp_white_ridge_dirs <- function(bk) {
  nl <- length(bk[["theta_idx"]]) - 1L
  if (nl == 1L) return(list(c((bk[["gp_D"]] %||% 1) / 2, -1)))
  lapply(seq_len(nl), function(j) {
    v <- numeric(nl + 1L)
    v[c(1L, 1L + j)] <- c(0.5, -1)
    v
  })
}

#' The conditions for approximate gp() terms whose length scale ran under
#' the basis's spacing (gp_basis_white()): a list of up to two
#' `list(text, cert, pars, held, message)`, `cert` the certificate's reason,
#' `held` the outer names of the judged blocks' sd and length scales
#' (gp_block_outer()).
#' Terms that gp_white_ridge() proves at the white limit get a message,
#' as a boundary fit: their sdgp and length scales have no standard
#' error there, and the summary says why. The
#' others keep the warning: under a prior on lscale, or at a stop on the
#' way to the limit, their standard errors stay and read the prior or the
#' stop, not the field; at a stop in the white plateau short of a maximum
#' at larger length scales it says so. A fit with a convergence warning
#' (`fit$cache$conv_classes`, check_convergence()) keeps the warning too,
#' and so does a separated fit, whose estimates run toward infinity: at
#' code 1 it got the message beside the separation warning on 2 of 8
#' seeds.
#'
#' @noRd
gp_basis_message <- function(fit) {
  hits <- character(0)
  held <- list()
  flat <- logical(0)
  short <- logical(0)
  prod <- character(0)
  th <- fit$estimates[["theta"]]
  cvec <- NULL
  conv <- gp_stop_doubted(fit)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "hsgp")) next
    if (!gp_basis_white(bk, th[bk[["theta_idx"]]])) next
    # a field whose sd ran to 0 is absent, and its length scale with it:
    # the standard-error check says so, and this would only add noise
    cvec <- cvec %||% expand_b(fit$frame, fit$estimates[["b"]], th)
    lp <- fit$frame[["linpreds"]][[gp_block_lp(bk, fit$frame)]]
    if (!is.null(lp)) {
      Z <- lp_Z(fit, lp)
      fld <- as.vector(Z[, bk[["c_idx"]], drop = FALSE] %*%
                         cvec[bk[["c_idx"]]])
      eta <- as.vector(Z %*% cvec)
      if (ncol(lp[["X"]])) {
        eta <- eta + as.vector(as.matrix(lp[["X"]]) %*%
                                 fit$estimates[[lp[["par"]]]][lp[["idx"]]])
      }
      if (max(abs(fld)) <= 1e-6 * max(abs(eta))) next
    }
    hits <- c(hits, bk[["group_name"]] %||% bk[["term_label"]])
    held <- c(held, list(gp_block_outer(fit, bk)))
    wr <- tryCatch(gp_white_ridge(fit, bk), error = function(e) FALSE)
    # a stop the convergence check doubts is not a boundary fit, whatever
    # the ridge does with the rest held there (an nl body's coefficient at
    # code 1 with a gradient of 0.0059)
    fl <- isTRUE(wr) && !conv
    flat <- c(flat, fl)
    short <- c(short, isTRUE(attr(wr, "short")))
    if (fl) prod <- c(prod, gp_white_product(fit, bk))
  }
  if (!length(hits)) return(list())
  terms <- function(h) {
    paste0(if (length(h) > 1L) "terms " else "term ",
           paste(h, collapse = ", "))
  }
  out <- list()
  if (any(flat)) {
    h <- hits[flat]
    more <- length(h) > 1L
    out[[1L]] <- list(
      text = paste0(
        "Boundary fit: the approximate gp() ", terms(h), " ",
        if (more) "are" else "is", " at the white limit of ",
        if (more) "their bases" else "its basis", ". ",
        if (more) "Their length scales" else "Its length scale",
        " ran below a tenth of the spacing the basis resolves, and the ",
        "likelihood stays level from there to a length scale of 0, where ",
        "every basis function gets the same prior weight. The data ",
        "determine sdgp^2 times the product of the length scales, not ",
        "sdgp and the length scales apart, so these have no standard ",
        "error (NaN in summary(), vcov() and confint()).",
        if (length(prod)) {
          paste0(" hypothesis() reports the product on the log scale, as ",
                 paste0("\"", prod, " = 0\"", collapse = " and "), ".")
        },
        " The fitted field and its predictions hold. To read the ",
        "smoothness, raise k, or fit the exact gp() without k"),
      cert = "gp_basis", pars = h, held = unlist(held[flat]),
      message = TRUE)
  }
  if (any(!flat)) {
    sh <- hits[!flat & short]
    out[[length(out) + 1L]] <- list(
      text = paste0(
        "The length scale of the approximate gp() ", terms(hits[!flat]),
        " ran below a tenth of the spacing its basis resolves. There ",
        "every basis function gets nearly the same prior weight, and the ",
        "data determine sdgp^2 times the product of the length scales, ",
        "not sdgp and the length scales apart, so their estimates and ",
        "standard errors say nothing about the field's smoothness. ",
        if (length(sh)) {
          paste0("For ", terms(sh), " the likelihood still rises toward ",
                 "larger length scales, so the fit stopped short of its ",
                 "maximum: refit from a larger length scale (start =). ")
        } else {
          "The fitted field and its predictions hold. "
        },
        "To read the smoothness, raise k, or fit the exact gp() without k"),
      # short where the likelihood still rises for some term; otherwise
      # the field holds and only the split of sdgp and the length scales
      # is not determined
      cert = if (length(sh)) "gp_basis_short" else "gp_basis_undetermined",
      pars = hits[!flat], held = unlist(held[!flat]), message = FALSE)
  }
  out
}

#' The outer names (`theta_k`) of a gp() block's sd and length scales:
#' what a verdict on the block holds from the flat-direction test. The
#' label the verdict prints does not tell apart two blocks of one label
#' on different responses, dpars or nlpars.
#'
#' @noRd
gp_block_outer <- function(fit, bk) {
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  ti <- bk[["theta_idx"]]
  thn[ti[ti >= 1L & ti <= length(thn)]]
}

#' The hypothesis() string of the quantity a white block's data determine,
#' `2 * log(sdgp) + log` of each length scale (`D` times the one length
#' scale of an isotropic block in `D` dimensions), in brms's variable
#' names; `character(0)` where the names are not found.
#'
#' @noRd
gp_white_product <- function(fit, bk) {
  bi <- which(vapply(fit$frame[["re_blocks"]], function(b) {
    identical(b[["theta_idx"]], bk[["theta_idx"]])
  }, NA))
  for (e in tryCatch(gp_brms_terms(fit), error = function(e) list())) {
    k <- match(bi[1L], e$blocks)
    if (is.na(k)) next
    ls <- e$lscale[k, ]
    D <- bk[["gp_D"]] %||% 1
    lt <- if (length(ls) == 1L && D > 1) {
      paste0(D, " * log(", ls, ")")
    } else paste0("log(", ls, ")", collapse = " + ")
    return(paste0("2 * log(", e$sdgp[k], ") + ", lt))
  }
  character(0)
}

#' The first-order correction to the Laplace approximation of a fit whose
#' random effects all sit in the linear predictor of one exact gp():
#' `-1/8 sum(h4 v_ii^2) + 1/8 sum(h3_i h3_j v_ii v_jj v_ij) +
#' 1/12 sum(h3_i h3_j v_ij^3)`, with `h3` and `h4` each row's derivatives
#' of minus its log density in that predictor `u` and `v` the covariance of
#' `u` at the inner mode, `A H^-1 A'`. The marginal is about the Laplace
#' value plus this. `NULL` where the fit is outside that scope.
#'
#' Measured against importance sampling at the fit's own point:
#' `student()` on a step field 2.17 against 2.72 and
#' 1.72 against 2.67, a poisson field 0.004 against 0.016, bernoulli 0.240
#' against 0.234.
#'
#' @noRd
gp_laplace_tk <- function(fit) {
  fr <- fit$frame
  bks <- Filter(function(b) identical(b[["covstruct"]], "gp"),
                fr[["re_blocks"]] %||% list())
  if (!length(bks) || length(fr[["autocor"]]) ||
        length(fr[["me"]]$terms) || length(fit$spec$responses) != 1L) {
    return(NULL)
  }
  key <- gp_block_lp(bks[[1L]], fr)
  keys <- vapply(fr[["re_blocks"]], gp_block_lp, "", frame = fr)
  if (!nzchar(key) || any(keys != key)) return(NULL)
  lp <- fr[["linpreds"]][[key]]
  env <- fit$obj$env
  fit$obj$fn(fit$opt$par)
  H <- env$spHess(env$last.par, random = TRUE)
  H@factors <- list()
  Ch <- Matrix::Cholesky(Matrix::forceSymmetric(H), LDL = FALSE)
  A <- lp_Z(fit, lp) %*% rr_jacobians(fit)$Jb
  # rows with one row of A share every entry of v, so the sums run over the
  # distinct rows, with each one's derivatives summed: the positions, not
  # the rows, and no n x n matrix
  hk <- as.vector(A %*% cos(seq_len(ncol(A))))
  J <- match(hk, unique(hk))
  if (max(J) > gp_laplace_max_rows) return(NULL)
  Au <- A[match(seq_len(max(J)), J), , drop = FALSE]
  v <- as.matrix(Au %*% Matrix::solve(Ch, Matrix::t(Au)))
  dvu <- pmax(diag(v), 0)
  dv <- dvu[J]
  # a step of a share of each row's own posterior sd in u, so the stencil
  # reads neither the response's units nor a row the field barely moves
  h <- 0.05 * sqrt(dv)
  h[!(h > 0)] <- 1e-3
  l <- gp_row_ll_shift(fit, key, -2:2, h)
  h3 <- -(l[, 5L] - 2 * l[, 4L] + 2 * l[, 2L] - l[, 1L]) / (2 * h^3)
  h4 <- -(l[, 5L] - 4 * l[, 4L] + 6 * l[, 3L] - 4 * l[, 2L] + l[, 1L]) / h^4
  # a row the field does not reach adds nothing
  h3[dv == 0] <- 0
  h4[dv == 0] <- 0
  h3 <- rowsum(h3, J, reorder = TRUE)[, 1L]
  h4 <- rowsum(h4, J, reorder = TRUE)[, 1L]
  -sum(h4 * dvu^2) / 8 + sum(outer(h3 * dvu, h3 * dvu) * v) / 8 +
    sum(outer(h3, h3) * v^3) / 12
}

# Above this many distinct rows of the field's design the check's dense
# covariance of the latent predictor is not read: the exact field's limit,
# 500 positions, times a few levels of another term.
gp_laplace_max_rows <- 2000L

#' Whether every exact gp() block sits in the mean of a gaussian or
#' lognormal response with the identity link and no censored or truncated
#' row: the log density is quadratic
#' in that predictor, the Laplace value is the marginal, and the check has
#' nothing to read.
#'
#' @noRd
gp_laplace_exact <- function(fit, bks) {
  fr <- fit$frame
  all(vapply(bks, function(bk) {
    lp <- fr[["linpreds"]][[gp_block_lp(bk, fr)]]
    if (is.null(lp) || !identical(lp[["dpar"]], "mu") ||
          !is.null(lp[["nl_body"]])) {
      return(FALSE)
    }
    fam <- fit$spec$responses[[lp[["resp"]]]]$family[["family"]] %||% ""
    av <- fr[["aterm_values"]][[lp[["resp"]]]]
    # a censored or truncated row reads a probability, not a density
    fam %in% c("gaussian", "lognormal") &&
      is.null(av[["cens"]]) && is.null(av[["trunc_lb"]]) &&
      is.null(av[["trunc_ub"]]) &&
      isTRUE(all.equal(lp[["link"]]$linkfun(c(2, 3)), c(2, 3)))
  }, NA))
}

# The size of the first-order correction above which the Laplace value of a
# field is not a number to report as the marginal: the gate of the
# residual-term note (latres_laplace_reason()). Regular fits read up to
# 0.24, the student step fields 1.72 and 2.17, the white bernoulli fields
# -23 and 2660.
gp_laplace_tk_max <- 1

#' The warning for a fit with an exact gp() at a point where the Laplace
#' approximation does not hold: an inner Hessian near singular (an
#' eigenvalue under `gp_relin_inner_ev_min`, where a field's coefficients
#' with their unit prior hold 1 or more), or a first-order correction
#' (gp_laplace_tk()) above `gp_laplace_tk_max`. `NULL` otherwise, or where
#' it cannot be read: a diagnostic of a finished fit may not lose it.
#'
#' @noRd
gp_laplace_message <- function(fit) {
  bks <- Filter(function(b) identical(b[["covstruct"]], "gp"),
                fit$frame[["re_blocks"]] %||% list())
  if (!length(bks) || gp_laplace_exact(fit, bks)) return(NULL)
  lab <- paste(vapply(bks, function(bk) {
    bk[["group_name"]] %||% bk[["term_label"]] %||% ""
  }, ""), collapse = ", ")
  tail <- paste0(" The reported log-likelihood and the estimates rest on ",
                 "that approximation: the model's marginal likelihood can ",
                 "differ from it, and its maximum can lie elsewhere. ",
                 "frmtmb.sample::frm_sample() reads the model without it")
  # the inner Hessian holds every random effect, so its eigenvalue is the
  # field's only where every block sits in a predictor that holds a field
  fr <- fit$frame
  gk <- vapply(bks, gp_block_lp, "", frame = fr)
  ak <- vapply(fr[["re_blocks"]], gp_block_lp, "", frame = fr)
  sing <- all(ak %in% gk) && tryCatch(suppressWarnings(
    !gp_inner_pd(fit$obj, fit$opt$par, gp_relin_inner_ev_min)),
    error = function(e) FALSE)
  if (isTRUE(sing)) {
    return(paste0("The Laplace approximation does not hold at this fit's ",
                  "optimum for the exact gp() term ", lab, ": the inner ",
                  "Hessian is near singular (an eigenvalue below ",
                  gp_relin_inner_ev_min, ", where the field's coefficients ",
                  "and their unit prior hold 1 or more), and the Laplace ",
                  "value there gains minus half its log.", tail))
  }
  tk <- tryCatch(suppressWarnings(gp_laplace_tk(fit)),
                 error = function(e) NULL)
  if (is.null(tk) || (is.finite(tk) && abs(tk) <= gp_laplace_tk_max)) {
    return(NULL)
  }
  paste0("The Laplace approximation is not reliable at this fit's optimum ",
         "for the exact gp() term ", lab, ": its first-order correction ",
         "is ", if (is.finite(tk)) format(signif(tk, 3)) else "not finite",
         " in log-likelihood, more than ", gp_laplace_tk_max, ".", tail)
}

#' Say a fit's gp() warnings (gp_nugget_message(), gp_end_messages()) once,
#' and return the fit. The user's own fit says them at its end; a model with
#' a nonlinear body can return a refit instead (nl_fit_probed(): a sign
#' probe's or a saddle restart's), which runs unannounced, so frm() asks
#' again of the fit it returns. A white field on bernoulli rows came back
#' that way from the probe with no warning, its Laplace value 22 above
#' importance sampling's.
#' Quadrature and importance sampling leave no Laplace field to check.
#'
#' @noRd
gp_end_warn <- function(fit) {
  cache <- fit$cache
  if (!is.environment(cache) || isTRUE(cache$gp_end_said) ||
        isTRUE(fit$quadrature) || !is.null(fit$importance)) {
    return(fit)
  }
  cache$gp_end_said <- TRUE
  gp_msg <- gp_nugget_message(fit)
  if (!is.null(gp_msg)) {
    frm_warning(gp_msg, call. = FALSE, class = "frmtmb_gp_nugget")
  }
  for (gm in gp_end_messages(fit)) {
    # a field proved at its white limit is a boundary fit, which
    # `check_se` governs as it does the standard-error check's own
    if (isTRUE(gm$message)) {
      se_boundary_act(fit$control$check_se, gm$text, cert = gm$cert,
                      pars = gm$pars, held = gm$held)
    } else if (!is.null(gm$cert)) {
      cert_signal(gm$text, gm$cert, pars = gm$pars, held = gm$held)
    } else {
      frm_warning(gm$text, call. = FALSE, class = gm$class)
    }
  }
  fit
}

#' The conditions frm() gives at the end of a fit with a gp() term, each a
#' `list(text, class)` (with `message = TRUE` for a message, else a
#' warning), besides the nugget's (gp_nugget_message()). The
#' checks evaluate the objective; its state is put back.
#'
#' @noRd
gp_end_messages <- function(fit) {
  out <- list()
  if (!is.null(fit$obj)) {
    saved <- obj_state_save(fit$obj)
    on.exit(obj_state_restore(fit$obj, saved), add = TRUE)
  }
  m <- tryCatch(gp_laplace_message(fit), error = function(e) NULL)
  if (!is.null(m)) {
    out[[length(out) + 1L]] <- list(text = m, class = "frmtmb_gp_laplace")
  }
  c(out, tryCatch(gp_basis_message(fit), error = function(e) list()),
    tryCatch(gp_exact_white_message(fit), error = function(e) list()))
}

#' Whether check_convergence() doubted the stop (`fit$cache$conv_classes`):
#' a convergence warning, separation, whose estimates run toward infinity
#' or are held only by a prior where the likelihood is flat,
#' or a quantile_elf() fit on a local maximum of its Laplace sawtooth. None
#' of these is a maximum the gp() white-limit conditions can certify.
#'
#' @noRd
gp_stop_doubted <- function(fit) {
  cc <- fit$cache$conv_classes %||% character(0)
  any(cc %in% c("code", "gradient", "gradient_nonfinite", "separation",
                "separation_held", "laplace_sawtooth"))
}

#' The conditions for exact gp() terms whose length scales ran below the
#' distances between their positions (gp_exact_white()): a list of up to
#' two `list(text, cert, pars, held, message)`, `held` as in
#' gp_basis_message(). A term at its white limit gets a
#' message, as a boundary fit, and its length scales have no standard
#' error; one that stopped on the way there, short of a maximum at a
#' longer length scale, gets a warning. A doubted stop (a convergence
#' warning or separation, gp_basis_message()) gets neither: its warning
#' already says the estimates are not a maximum.
#'
#' @noRd
gp_exact_white_message <- function(fit) {
  if (gp_stop_doubted(fit)) {
    return(list())
  }
  white <- character(0)
  short <- character(0)
  held_w <- character(0)
  held_s <- character(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (!identical(bk[["covstruct"]], "gp")) next
    v <- gp_exact_white(fit, bk)
    nm <- bk[["group_name"]] %||% bk[["term_label"]]
    if (isTRUE(v)) {
      white <- c(white, nm)
      held_w <- c(held_w, gp_block_outer(fit, bk))
    }
    if (isTRUE(attr(v, "short"))) {
      short <- c(short, nm)
      held_s <- c(held_s, gp_block_outer(fit, bk))
    }
  }
  terms <- function(h) {
    paste0(if (length(h) > 1L) "terms " else "term ",
           paste(h, collapse = ", "))
  }
  out <- list()
  if (length(white)) {
    more <- length(white) > 1L
    out[[1L]] <- list(
      text = paste0(
        "Boundary fit: the length scale of the exact gp() ", terms(white),
        " ran below the distances between ",
        if (more) "their" else "its", " positions, and the likelihood ",
        "stays level from there to a length scale of 0. The field is then ",
        "an independent effect per position with standard deviation sdgp, ",
        "and the length scale has no standard error (NaN in summary(), ",
        "vcov() and confint()). The fitted field at the positions holds; ",
        "between them it falls back to its mean"),
      # a reason a nonlinear fit's restart holds for the fit it keeps
      # (nl_fit_probed())
      cert = "gp_white", pars = white, held = held_w, message = TRUE)
  }
  if (length(short)) {
    out[[length(out) + 1L]] <- list(
      text = paste0(
        "The length scale of the exact gp() ", terms(short), " ran below ",
        "the distances between its positions, but the likelihood still ",
        "rises toward longer length scales, so the fit stopped short of ",
        "its maximum: refit from a longer length scale (start =)"),
      cert = "gp_white_short", pars = short, held = held_s,
      message = FALSE)
  }
  out
}
