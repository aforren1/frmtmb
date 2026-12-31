# asym_laplace() and zero_inflated_asym_laplace() fits without random
# effects: the Hessian standard error refused by name, and the proof that
# the fit stops at the quantile regression's optimum.

#' The reason `se_lost` gives a parameter whose Hessian standard error is
#' refused by name (ald_se_lost()).
#'
#' @noRd
ald_se_reason <- "kink"

#' The routes to intervals that the refusal names, in this order. A
#' family with curvature that estimates the same quantile goes first
#' when there is one.
#'
#' frmtmb's own routes read the same working likelihood, so they are
#' named with that caveat: on gaussian data at quantile 0.9 (400 rows),
#' frm_bootstrap()'s slope standard error was 0.106 to 0.125 against a
#' Monte Carlo sd of rq()'s slope of 0.298 (measured on 0.83.0).
#'
#' @noRd
ald_se_routes <- c(
  paste0("quantile_elf(), a smoothed asymmetric Laplace with curvature ",
         "(?quantile_elf), with vcov_cluster(fit, ~ row, \"CR0\") for the ",
         "quantile estimate's standard errors"),
  paste0("frm_bootstrap(type = \"rows\"), or quantreg::rq() with se = ",
         "\"nid\", whose intervals do not assume the asymmetric Laplace"),
  paste0("the parametric frm_bootstrap() or ",
         "frmtmb.sample::frm_sample() only where the ",
         "data are asymmetric Laplace: both read this likelihood, and on ",
         "other data the bootstrap's standard errors were less than half ",
         "the true spread"))

#' The responses of a fit whose Hessian standard errors are refused by
#' name: asym_laplace() or zero_inflated_asym_laplace() responses of a
#' fit with no random effect, no latent value and no integration. With
#' random effects the outer Hessian is that of a Laplace or quadrature
#' marginal, which the refusal of check_ald_laplace() is about.
#'
#' @noRd
ald_fixed_resps <- function(fit) {
  if (!length(fit$opt$par) || length(fit$obj$env$random) ||
        length(fit$frame[["re_blocks"]]) || !is.null(fit$importance) ||
        isTRUE(fit$quadrature)) {
    return(character(0))
  }
  fams <- vapply(fit$spec$responses, function(r) {
    r$family[["family"]] %||% ""
  }, "")
  rs <- names(fams)[fams %in% ald_laplace_families]
  # the proof is about the density of an exact row; a response whose
  # every row is censored reads only tail probabilities, which are
  # curved, and the usual analysis judges it
  rs[vapply(rs, function(r) {
    av <- fit$frame[["aterm_values"]][[r]]
    y <- as.numeric(fit$frame[["y"]][[r]])
    ok <- is.finite(y) & (av[["cens"]] %||% 0) == 0 &
      (av[["weights"]] %||% 1) > 0
    if (fams[[r]] == "zero_inflated_asym_laplace") ok <- ok & y != 0
    any(ok)
  }, NA)]
}

#' The outer positions of a linear predictor's coefficients, NA for one
#' the fit holds fixed.
#'
#' @noRd
ald_lp_pos <- function(fit, lp, om) {
  cp <- lp[["par"]]
  idx <- lp[["idx"]]
  if (!length(idx) || !(cp %in% c("beta", "betad"))) return(integer(0))
  if (cp == "betad") {
    fx <- fit$frame[["betad_fixed_idx"]]
    keep <- setdiff(seq_along(fit$frame[["par_template"]][["betad"]]), fx)
    idx <- match(idx, keep)
  }
  which(om$comp == cp)[idx]
}

#' The outer parameters whose Hessian standard error is refused by name,
#' with reason `ald_se_reason`: every coefficient of an asym_laplace()
#' response but those of `zi`, whose rows the asymmetric Laplace does
#' not read. Empty when the fit has no such response.
#'
#' The log density is linear in mu on each side of its mode, so its
#' second derivative in mu is 0 wherever it is defined: the Hessian of
#' the location coefficients is exactly 0 (with the identity link) and
#' carries no information about their uncertainty, which depends on the
#' density of the data at the quantile (the sparsity), a quantity the
#' likelihood never reads. Another link adds `rho'(u) f''(eta)`, which is
#' not that either. The standard errors of sigma and the quantile need
#' the inverse of the whole matrix, so they go too. Measured on 0.82.0:
#' every fit lost every parameter as "nocurv",
#' or kept standard errors of exactly 0 before that repair.
#'
#' @noRd
ald_se_lost <- function(fit) {
  none <- stats::setNames(character(0), character(0))
  rs <- ald_fixed_resps(fit)
  if (!length(rs)) return(none)
  om <- outer_par_map(fit)
  if (length(om$names) != length(fit$opt$par)) return(none)
  pos <- integer(0)
  for (lp in fit$frame[["linpreds"]]) {
    if (!(lp[["resp"]] %in% rs) || identical(lp[["dpar"]], "zi")) next
    pos <- c(pos, ald_lp_pos(fit, lp, om))
  }
  pos <- sort(unique(pos[!is.na(pos)]))
  stats::setNames(rep(ald_se_reason, length(pos)), om$names[pos])
}

#' The standard-error analysis of a fit with refused parameters, in the
#' form cov_from_hessian() returns: those parameters NaN in `V` and
#' `shown`, and lost with reason `ald_se_reason`. The other parameters
#' (a `zi` part, another response) keep the analysis of their own block
#' when the exact Hessian holds no cross term between the two sets, as a
#' zero-inflation probability that reads only the zero rows does not;
#' otherwise they are lost with them. NULL when nothing is refused.
#' Cached, since every reader of the covariance asks.
#'
#' @noRd
ald_se_analysis <- function(fit) {
  lost <- ald_se_lost(fit)
  if (!length(lost)) return(NULL)
  cached <- if (is.environment(fit$cache)) fit$cache$ald_se_an
  if (!is.null(cached) && identical(cached$at, fit$opt$par)) {
    return(cached$an)
  }
  p <- fit$opt$par
  np <- length(p)
  nm <- outer_par_names(fit)
  L <- match(names(lost), nm)
  K <- setdiff(seq_len(np), L)
  an <- NULL
  if (length(K)) {
    obj <- fit$obj
    saved <- obj_state_save(obj)
    H <- tryCatch(obj_he_cached(obj, p), error = function(e) NULL)
    obj_state_restore(obj, saved)
    if (is.matrix(H) && all(dim(H) == np) && all(is.finite(H))) {
      Hs <- (H + t(H)) / 2
      cross <- Hs[L, K, drop = FALSE]
      if (max(abs(cross)) <= 64 * .Machine$double.eps * max(abs(Hs), 1)) {
        # the refused block replaced by a unit one, which the analysis of
        # the rest then never reads
        H2 <- Hs
        H2[L, ] <- 0
        H2[, L] <- 0
        H2[cbind(L, L)] <- 1
        an <- tryCatch(cov_from_hessian(fit, H2, abs(H - t(H)) / 2,
                                        exact = TRUE),
                       error = keep_missing(NULL))
      }
    }
    if (is.null(an)) {
      lost <- stats::setNames(rep(ald_se_reason, np), nm)
      L <- seq_len(np)
    }
  }
  V <- if (is.null(an)) matrix(NaN, np, np) else an$V
  shown <- if (is.null(an)) V else an$shown
  V[L, ] <- NaN
  V[, L] <- NaN
  shown[L, ] <- NaN
  shown[, L] <- NaN
  other <- if (is.null(an)) NULL else an$lost[!(names(an$lost) %in% nm[L])]
  null <- if (!is.null(an) && NCOL(an$null)) {
    N <- an$null
    N[L, ] <- 0
    N[, colSums(N != 0) > 0, drop = FALSE]
  }
  out <- list(V = V, shown = shown, lost = c(other, lost),
              null = if (NCOL(null)) null, flat = an$flat, tier = 3L,
              root = NULL)
  if (is.environment(fit$cache)) {
    fit$cache$ald_se_an <- list(at = fit$opt$par, an = out)
  }
  out
}

#' `sdr` with the refusal applied: whatever the sdreport and the repairs
#' before this made of the refused parameters, every reader of the
#' covariance (summary(), vcov(), confint(), predictions and the
#' adapters that read vcov()) gets NaN for them, the same reason, and
#' the other parameters' analysis, also where the stop was short of the
#' maximum (sdr_rescue_hessian() keeps sdreport()'s inverse there).
#'
#' @noRd
ald_sdr_refuse <- function(fit, sdr) {
  V0 <- sdr$cov.fixed
  if (!is.matrix(V0)) return(sdr)
  an <- ald_se_analysis(fit)
  if (is.null(an) || !all(dim(an$V) == dim(V0))) return(sdr)
  dn <- dimnames(V0)
  sdr$cov_fixed_raw <- sdr$cov_fixed_raw %||% V0
  sdr$cov.fixed <- an$shown
  dimnames(sdr$cov.fixed) <- dn
  sdr$cov_fixed_prop <- an$V
  dimnames(sdr$cov_fixed_prop) <- dn
  sdr$cov_fixed_root <- NULL
  sdr$se_lost <- an$lost
  sdr$se_null <- an$null
  sdr$se_null_flat <- an$flat
  sdr
}

#' The families a refusal names, as written.
#'
#' @noRd
ald_family_names <- function(fit) {
  rs <- ald_fixed_resps(fit)
  unique(vapply(fit$spec$responses[rs], function(r) {
    paste0(r$family[["family"]], "()")
  }, ""))
}

#' The outer names of the location coefficients of asym_laplace()
#' responses whose location is linear on the identity link, where the
#' log density's curvature in them is 0 by the kinks; with the family
#' each belongs to.
#'
#' @noRd
ald_kink_names <- function(fit) {
  fams <- vapply(fit$spec$responses, function(r) {
    r$family[["family"]] %||% ""
  }, "")
  if (!any(fams %in% ald_laplace_families)) return(character(0))
  om <- outer_par_map(fit)
  nm <- outer_par_names(fit)
  out <- character(0)
  for (r in names(fit$spec$responses)) {
    fam <- fit$spec$responses[[r]]$family[["family"]] %||% ""
    if (!(fam %in% ald_laplace_families)) next
    lp <- fit$frame[["linpreds"]][[linpred_key(r, "mu")]]
    if (is.null(lp) || !is.null(lp[["nl_body"]]) ||
          !identical(lp[["link"]][["name"]] %||% "", "identity")) {
      next
    }
    # a direction the data do not determine is flat for that reason, not
    # the kinks', so the design must have full rank on the rows read
    X <- as.matrix(lp[["X"]])
    y <- as.numeric(fit$frame[["y"]][[r]])
    wv <- rep_len(as.numeric(fit$frame[["aterm_values"]][[r]][["weights"]] %||%
                               1), length(y))
    rows <- is.finite(y) & wv > 0
    if (nrow(X) != length(y) || !any(rows) ||
          qr(X[rows, , drop = FALSE])$rank < ncol(X)) {
      next
    }
    pos <- ald_lp_pos(fit, lp, om)
    pos <- pos[!is.na(pos)]
    out <- c(out, stats::setNames(rep(paste0(fam, "()"), length(pos)),
                                  nm[pos]))
  }
  out
}

#' Why the refused parameters have no standard error, and where
#' intervals come from instead: the clause summary() and the fit-time
#' warning share.
#'
#' @noRd
ald_se_why <- function(fit, one) {
  fams <- paste(ald_family_names(fit), collapse = " and ")
  paste0(if (one) "it has" else "they have", " no Hessian standard ",
         "error, by design: the ", fams, " log density is linear in mu ",
         "on each side of its mode, so its curvature in mu is 0 almost ",
         "everywhere and the Hessian carries no information about the ",
         "uncertainty of the location coefficients, while the scale's and ",
         "the quantile's standard errors need the inverse of that same ",
         "Hessian. For intervals use ",
         paste(ald_se_routes, collapse = "; or "))
}

#' The fit-time refusal, one condition of class `frmtmb_ald_no_se` (an
#' edge of the certificate),
#' under `frmtmb_control(check_se = )`: a warning by default, an error
#' under "stop", nothing under "ignore".
#'
#' @noRd
ald_se_report <- function(fit, lost, act) {
  if (!length(lost) || identical(act, "ignore")) return(invisible(NULL))
  np <- length(fit$opt$par)
  cert <- fit$opt$ald_cert
  msg <- paste0("Standard errors are not available for ", length(lost),
                " of ", np, " parameters. ",
                paste(names(lost), collapse = ", "), ": ",
                ald_se_why(fit, length(lost) == 1L),
                if (isTRUE(cert$ok)) {
                  paste0(". The estimates are the exact quantile ",
                         "regression solution at the fitted scale and ",
                         "quantile, and ", if (isTRUE(cert$global)) {
                           paste0("the highest maximum of the likelihood",
                                  if (isTRUE(cert$bound)) {
                                    " inside the bounds"
                                  })
                         } else "a local maximum of the likelihood")
                },
                "; summary() and diagnose() list them")
  cert_signal(msg, "ald_no_se", pars = names(lost),
              kind = if (identical(act, "stop")) "error")
}

#' The clause a convergence warning of a refused fit ends with, in place
#' of conv_headroom_clause(), which would promise the standard errors of
#' the stop: what the proof of ald_polish() found instead. NULL for any
#' other fit.
#'
#' @noRd
ald_conv_clause <- function(fit) {
  if (!length(ald_se_lost(fit))) return(NULL)
  why <- fit$opt$ald_cert$why %||% "it was not attempted"
  paste0(". The ", paste(ald_family_names(fit), collapse = " and "),
         " log density has kinks, so a Newton step cannot measure how far ",
         "the stop is from the maximum, and the proof that it is the ",
         "quantile regression's optimum failed: ", why)
}

# The proof, and the move to the exact solution --------------------------

#' The largest Newton gain over the smooth parameters at which the polish
#' stops: rounding, two orders below what check_convergence() accepts at
#' a maximum (conv_at_max_tol).
#'
#' @noRd
ald_gain_tol <- 1e-10

#' The rounds of ald_polish(): each solves the quantile regression at the
#' current scale and quantile, then takes one Newton step in them.
#' Inside one interval of the quantile regression's solution the steps
#' are Newton's on a smooth function, so a handful settles them.
#'
#' @noRd
ald_polish_rounds <- 30L

#' How far outside its interval a basic row's subgradient may lie and
#' still count as inside: rounding of the k by k solve, on a quantity of
#' order 1.
#'
#' @noRd
ald_margin_tol <- 1e-8

#' The data of each asym_laplace() response whose location the proof can
#' read, or a sentence saying why it cannot. It needs the location to be
#' the identity of a linear predictor (no nonlinear body, no mo()), every
#' row exact (no cens() or trunc()), no me() or residual correlation term,
#' no prior with a density and no bound on the location's coefficients,
#' and the design of full column rank. The other parameters only need a
#' smooth objective.
#'
#' @noRd
ald_lp_blocks <- function(fit, rs, bounds) {
  fr <- fit$frame
  # (an mi() value the fit estimates is a random effect, which
  # ald_fixed_resps() has excluded; one no density reads leaves its row,
  # as the objective's weight of 0 does)
  if (length(fr[["me"]] %||% list()) || length(fr[["autocor"]] %||% list())) {
    return("the model has me() or a residual correlation term")
  }
  om <- outer_par_map(fit)
  np <- length(fit$opt$par)
  if (length(om$names) != np) return("its parameters could not be mapped")
  ent <- tryCatch(fit_prior_entries(fit), error = keep_missing(NULL))
  dens <- Filter(function(e) !prior_entry_constant(e), ent %||% list())
  reads <- unlist(lapply(dens, function(e) {
    c(e[["comp"]], e[["offset"]][["comp"]])
  }))
  if (is.null(ent) || "beta" %in% reads) {
    return("a prior density on the coefficients")
  }
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  out <- list()
  for (r in rs) {
    lp <- fr[["linpreds"]][[linpred_key(r, "mu")]]
    if (is.null(lp) || !is.null(lp[["nl_body"]]) ||
          length(lp[["mo"]] %||% list()) || !is.null(lp[["Z"]]) ||
          !identical(lp[["link"]][["name"]] %||% "", "identity") ||
          !identical(lp[["par"]], "beta")) {
      return(paste0("the location of response ", r, " is not linear in ",
                    "its coefficients on the identity link"))
    }
    av <- fr[["aterm_values"]][[r]]
    if (any((av[["cens"]] %||% 0) != 0) || !is.null(av[["trunc_lb"]]) ||
          !is.null(av[["trunc_ub"]])) {
      return("a censored or truncated row reads a curved tail probability")
    }
    pos <- ald_lp_pos(fit, lp, om)
    X <- as.matrix(lp[["X"]])
    if (!length(pos) || anyNA(pos) || length(pos) != ncol(X)) {
      return("a location coefficient is held fixed")
    }
    if (any(is.finite(lower[pos]) | is.finite(upper[pos]))) {
      return("a bound holds a location coefficient")
    }
    y <- as.numeric(fr[["y"]][[r]])
    w <- as.numeric(av[["weights"]] %||% rep(1, length(y)))
    if (length(y) != nrow(X) || length(w) != nrow(X)) {
      return("the rows of the response and its design differ")
    }
    off <- lp[["offset"]] %||% 0
    w[fr[["mi_map"]][[r]][["unread"]]] <- 0
    rows <- is.finite(y) & is.finite(w) & w > 0
    if (identical(fit$spec$responses[[r]]$family[["family"]],
                  "zero_inflated_asym_laplace")) {
      rows <- rows & y != 0
    }
    rows <- which(rows)
    Xr <- X[rows, , drop = FALSE]
    if (!length(rows) || qr(Xr)$rank < ncol(X)) {
      return(paste0("the location design of response ", r, " is not of ",
                    "full rank on its rows"))
    }
    out[[r]] <- list(resp = r, X = Xr, y = (y - rep_len(off, length(y)))[rows],
                     w = w[rows], rows = rows, pos = pos, n = length(y))
  }
  out
}

#' The outer parameter vector `par` as the fit's estimates, as fit_assembled()'s
#' est_at() writes them (no integrated component: the fit has none).
#'
#' @noRd
ald_est_at <- function(fit, par) {
  est <- fit$estimates
  tpl <- fit$frame[["par_template"]]
  pn <- names(fit$opt$par)
  for (cp in unique(pn)) {
    pos <- seq_along(tpl[[cp]])
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      pos <- setdiff(pos, fit$frame[["betad_fixed_idx"]])
    }
    est[[cp]][pos] <- unname(par[pn == cp])
  }
  est
}

#' The exact minimizer of `sum(w * rho_p(y - X b))` (the check function
#' at a quantile per row), from the basis of the k rows nearest the fit
#' at `b0`, or from the basis `h0`, by the simplex steps of an L1 problem
#' (Barrodale and Roberts): from a vertex, the edge along which a basic
#' row leaves zero, a weighted-median line search to the next vertex.
#'
#' A vertex `h` is optimal exactly when the subgradient condition holds:
#' with `psi_i = w_i (p_i - [r_i < 0])` off the basis, the `s` solving
#' `X_h' (w_h s) = -sum psi_i x_i` lies in `[p_i - 1, p_i]` row by row
#' (Koenker 2005, Theorem 2.1, with weights and a quantile per row). A
#' row off the basis with a zero residual takes `p_i`, one point of its
#' interval, so a pass is still a proof; at a degenerate vertex (tied
#' data) that choice can fail where another would pass, and the steps
#' can then cycle. The first step of length 0 therefore goes to
#' ald_vertex_ties() from the basis reached: the plain steps ran to the
#' end of `iter` on most programs of a search over rounded data, which
#' then took 25 times as long as on data without ties. `ties = FALSE`
#' is that function's own call. Returns `b`, the
#' basis `h`, `margin` (the least distance of an `s` inside its
#' interval; negative outside, 0 for a solution that is not unique),
#' `ok`, the residuals `r` (0 on the basis) and the sum `S`; NULL when no
#' vertex was reached. `q` is `1 - p`, given apart where `p` is within
#' rounding of 1 (a quantile model's rows far in its tail), so that the
#' weight on the negative residuals is not lost. `mtol` is the violation
#' the test allows, with `rel` as a fraction of `min(p, q)` of the row.
#'
#' @noRd
ald_vertex <- function(X, y, w, p, b0, h0 = NULL, iter = NULL, q = 1 - p,
                       mtol = ald_margin_tol, rel = FALSE, ties = TRUE) {
  n <- nrow(X)
  k <- ncol(X)
  if (n < k) return(NULL)
  h <- h0
  if (length(h) != k) {
    ord <- order(abs(y - drop(X %*% b0)) * w)
    m <- min(n, 4L * k)
    repeat {
      cand <- ord[seq_len(m)]
      qc <- qr(t(X[cand, , drop = FALSE]))
      if (qc$rank == k || m == n) break
      m <- min(n, 2L * m)
    }
    if (qc$rank < k) return(NULL)
    h <- cand[qc$pivot[seq_len(k)]]
  }
  iter <- iter %||% (50L + 10L * k)
  wp <- w * p
  wq <- w * q
  for (it in seq_len(iter)) {
    Xh <- X[h, , drop = FALSE]
    b <- tryCatch(solve(Xh, y[h]), error = function(e) NULL)
    if (is.null(b)) return(NULL)
    r <- y - drop(X %*% b)
    r[h] <- 0
    neg <- r < 0
    # one of the two products is 0 on each row, so neither rounds the
    # other: a masked assignment took three times as long
    psi <- wp * (!neg) - wq * neg
    psi[h] <- 0
    g <- drop(crossprod(X, psi))
    u <- tryCatch(solve(t(Xh), -g), error = function(e) NULL)
    if (is.null(u)) return(NULL)
    s <- u / w[h]
    lo <- -q[h]
    hi <- p[h]
    margin <- min(hi - s, s - lo)
    mt <- if (rel) mtol * pmin(p[h], q[h]) else mtol
    if (all(hi - s >= -mt & s - lo >= -mt)) {
      return(list(b = b, h = h, margin = margin, ok = TRUE, iter = it,
                  r = r, s = s, S = sum(r * psi)))
    }
    # the leaving row: the steepest descent of the objective along its
    # edge, per unit move of its residual
    dn_hi <- w[h] * (hi - s)
    dn_lo <- w[h] * (s - lo)
    slope <- pmin(dn_hi, dn_lo)
    j <- which.min(slope)
    # its residual leaves zero upward when s is above its interval
    delta <- if (dn_hi[j] < dn_lo[j]) -1 else 1
    e <- numeric(k)
    e[j] <- delta
    d <- tryCatch(solve(Xh, e), error = function(e) NULL)
    if (is.null(d)) return(NULL)
    xd <- drop(X %*% d)
    xd[h] <- 0
    # rows whose residual crosses zero as t grows: a row at zero counts
    # as positive (psi above), so it crosses when it moves down
    ci <- which(neg == (xd < 0) & xd != 0)
    if (!length(ci)) return(NULL)
    h_new <- ald_edge_stop(r[ci] / xd[ci], w[ci] * abs(xd[ci]), slope[j])
    if (is.null(h_new)) return(NULL)
    if (ties && abs(r[ci[h_new]]) <= 1e-12 * (1 + max(abs(y)))) {
      v <- ald_vertex_ties(X, y, w, p, b0, h0 = h, q = q, mtol = mtol,
                           rel = rel)
      if (!is.null(v)) return(v)
      ties <- FALSE
    }
    h[j] <- ci[h_new]
  }
  NULL
}

#' The row at which the line search of ald_vertex() stops: the first, in
#' the order of the steps `t`, where the slope `s0` (below 0) plus the
#' rows' gains `a` passed so far reaches 0. NULL where none does.
#'
#' A warm start is a few rows from its solution, so the row is looked for
#' first among the rows below a small quantile of a sample of `t`: on
#' 5000 rows the sort of all of them was a third of the step's time.
#'
#' @noRd
ald_edge_stop <- function(t, a, s0) {
  m <- length(t)
  if (m > 200L) {
    near <- which(t <= sort(t[seq.int(1L, m, length.out = 50L)])[3L])
    if (s0 + sum(a[near]) >= 0) {
      hit <- ald_edge_stop_all(t[near], a[near], s0)
      if (!is.null(hit)) return(near[hit])
    }
  }
  ald_edge_stop_all(t, a, s0)
}

ald_edge_stop_all <- function(t, a, s0) {
  o <- order(t)
  hit <- which(s0 + cumsum(a[o]) >= 0)
  if (length(hit)) o[hit[1L]]
}

#' The size of the perturbation that breaks ties (ald_vertex_ties()),
#' relative to `1 + max|y|`: far above the rounding of a residual, far
#' below the spacing of rounded data.
#'
#' @noRd
ald_tie_eps <- 1e-9

#' ald_vertex() for tied data. Rows with equal `y` at equal `x` make
#' vertices degenerate: several rows off the basis have a zero residual,
#' the steps can pivot with a step of 0 and cycle, and the test that
#' gives each such row the subgradient `p_i` can fail at an optimal
#' vertex (on integer-y fits, 17 of 18 kept their warnings,
#' 5 of them at rq()'s own optimum).
#'
#' The search runs on `y` perturbed by a fixed pattern of size
#' `ald_tie_eps` (a symbolic perturbation in the sense of the simplex
#' method's anti-cycling rules), where no vertex is degenerate. Its
#' basis then gives `b` on the data as they are, and the proof is made
#' on those data: every row whose residual is not zero keeps its sign
#' (else NULL), and each row at zero off the basis takes the end of its
#' interval that its perturbed residual's sign picks. Those are
#' subgradients, so when the basic rows' `s` falls inside their
#' intervals, 0 is in the subdifferential and `b` is optimal: the
#' perturbation only finds the basis, it is not in the proof.
#'
#' @noRd
ald_vertex_ties <- function(X, y, w, p, b0, h0 = NULL, q = 1 - p,
                            mtol = ald_margin_tol, rel = FALSE) {
  n <- length(y)
  scale <- 1 + max(abs(y))
  pat <- ((seq_len(n) * 0.6180339887498949) %% 1) - 0.5
  yp <- y + ald_tie_eps * scale * pat
  v <- ald_vertex(X, yp, w, p, b0, h0, q = q, mtol = mtol, rel = rel,
                  ties = FALSE)
  if (is.null(v)) return(NULL)
  h <- v$h
  Xh <- X[h, , drop = FALSE]
  b <- tryCatch(solve(Xh, y[h]), error = function(e) NULL)
  if (is.null(b)) return(NULL)
  r <- y - drop(X %*% b)
  rp <- yp - drop(X %*% v$b)
  r[h] <- 0
  rp[h] <- 0
  zero <- abs(r) <= 1e-12 * scale
  if (any(!zero & sign(r) != sign(rp))) return(NULL)
  neg <- ifelse(zero, rp < 0, r < 0)
  psi <- w * p
  psi[neg] <- -(w[neg] * q[neg])
  psi[h] <- 0
  g <- drop(crossprod(X, psi))
  u <- tryCatch(solve(t(Xh), -g), error = function(e) NULL)
  if (is.null(u)) return(NULL)
  s <- u / w[h]
  margin <- min(p[h] - s, s + q[h])
  mt <- if (rel) mtol * pmin(p[h], q[h]) else mtol
  if (!all(p[h] - s >= -mt & s + q[h] >= -mt)) return(NULL)
  list(b = b, h = h, margin = margin, ok = TRUE, iter = v$iter, ties = TRUE,
       r = r, s = s, S = sum(w * (p * pmax(r, 0) + q * pmax(-r, 0))))
}

#' ald_vertex() from the last basis, then from the rows nearest `b0`,
#' then with the ties broken.
#'
#' @noRd
ald_vertex_try <- function(X, y, w, p, b0, h0 = NULL, q = 1 - p,
                           mtol = ald_margin_tol, rel = FALSE) {
  v <- ald_vertex(X, y, w, p, b0, h0, q = q, mtol = mtol, rel = rel)
  if (is.null(v) && length(h0)) {
    v <- ald_vertex(X, y, w, p, b0, q = q, mtol = mtol, rel = rel)
  }
  v %||% ald_vertex_ties(X, y, w, p, b0, q = q, mtol = mtol, rel = rel)
}

#' One local run of ald_polish(): from `par`, solve the location exactly
#' at the current scale and quantile, take a Newton step in the rest,
#' and repeat until the Newton gain is below `ald_gain_tol`. The
#' parameters `held` (at a bound) stay where they are. Returns `par`,
#' `gain`, `margin`, `rounds`, `bases` and `why` (NULL when the run
#' settled at a proved point).
#'
#' @noRd
ald_local <- function(fit, blocks, par, fn, inside, bases = list(),
                      held = integer(0)) {
  obj <- fit$obj
  bpos <- unlist(lapply(blocks, `[[`, "pos"))
  tpos <- setdiff(seq_along(par), c(bpos, held))
  margin <- Inf
  gain <- 0
  why <- NULL
  settled <- FALSE
  at_rows <- function(v, rows) {
    v <- as.numeric(v)
    if (length(v) == 1L) rep(v, length(rows)) else v[rows]
  }
  for (rd in seq_len(ald_polish_rounds)) {
    fp <- fit
    fp$estimates <- ald_est_at(fit, par)
    dp <- tryCatch(eval_dpars(fp, b = NULL), error = keep_missing(NULL))
    if (is.null(dp)) {
      why <- "the distributional parameters could not be evaluated"
      break
    }
    margin <- Inf
    for (blk in blocks) {
      d <- dp[[blk[["resp"]]]]
      s <- at_rows(d[["sigma"]], blk[["rows"]])
      q <- at_rows(d[["quantile"]], blk[["rows"]])
      if (!all(is.finite(s) & s > 0) || !all(is.finite(q) & q > 0 & q < 1)) {
        why <- "a scale or quantile is at the end of its range"
        break
      }
      v <- ald_vertex_try(blk[["X"]], blk[["y"]], blk[["w"]] / s, q,
                          par[blk[["pos"]]], bases[[blk[["resp"]]]])
      if (is.null(v)) {
        why <- paste0("no optimal vertex of the quantile regression of ",
                      "response ", blk[["resp"]], " was reached")
        break
      }
      par[blk[["pos"]]] <- v$b
      bases[[blk[["resp"]]]] <- v$h
      margin <- min(margin, v$margin)
    }
    if (!is.null(why)) break
    if (!length(tpos)) {
      gain <- 0
      settled <- TRUE
      break
    }
    g <- tryCatch(drop(obj$gr(par))[tpos], error = function(e) NULL)
    H <- tryCatch(obj_he_cached(obj, par)[tpos, tpos, drop = FALSE],
                  error = function(e) NULL)
    R <- if (!is.null(g) && all(is.finite(g)) && is.matrix(H) &&
               all(is.finite(H))) {
      tryCatch(chol((H + t(H)) / 2), error = function(e) NULL)
    }
    if (is.null(R)) {
      why <- paste0("the curvature in the scale, the quantile or another ",
                    "smooth parameter is not positive definite")
      break
    }
    step <- backsolve(R, forwardsolve(t(R), g))
    gain <- sum(g * step) / 2
    # no step can gain on a point that is level to rounding, so a failed
    # line search ends the rounds as a small gain does
    settled <- gain <= ald_gain_tol
    if (settled) break
    fpar <- fn(par)
    a <- 1
    for (k in 1:30) {
      cand <- par
      cand[tpos] <- par[tpos] - a * step
      fc <- if (inside(cand)) fn(cand) else NA_real_
      if (is.finite(fc) && is.finite(fpar) && fc < fpar) break
      a <- a / 2
    }
    if (!(is.finite(fc) && is.finite(fpar) && fc < fpar)) {
      settled <- TRUE
      break
    }
    par <- cand
  }
  if (is.null(why) && !settled) {
    why <- paste0("the scale and the quantile did not settle in ",
                  ald_polish_rounds, " rounds")
  }
  list(par = par, gain = gain, margin = margin, rounds = rd, bases = bases,
       why = why)
}

#' The direction of a scale model with one slope, `sigma ~ z`, on the
#' rows of a block: log sigma_i is `c + g z_i` with `z` centered so that
#' `sum(w z) = 0`, whatever the two columns of the design are, as long as
#' the constant lies in their span. Returns `z` and the maps between the
#' model's two coefficients and `(c, g)`, or NULL when the model is not
#' of that form (another link, an offset, a random effect, a nonlinear
#' body, or another number of columns).
#'
#' @noRd
ald_scale_dir <- function(ls, ps, blk) {
  if (is.null(ls) || !is.null(ls[["Z"]]) || !is.null(ls[["nl_body"]]) ||
        !is.null(ls[["offset"]]) || !identical(ls[["par"]], "betad") ||
        !identical(ls[["link"]][["name"]] %||% "", "log") ||
        NCOL(ls[["X"]]) != 2L || length(ps) != 2L || anyNA(ps)) {
    return(NULL)
  }
  Xs <- as.matrix(ls[["X"]])
  if (nrow(Xs) != blk[["n"]]) return(NULL)
  Q <- Xs[blk[["rows"]], , drop = FALSE]
  if (qr(Q)$rank < 2L) return(NULL)
  a <- qr.solve(Q, rep(1, nrow(Q)))
  if (max(abs(drop(Q %*% a) - 1)) > 1e-10) return(NULL)
  cv <- c(-a[2L], a[1L])
  u <- drop(Q %*% cv)
  w <- blk[["w"]]
  ubar <- sum(w * u) / sum(w)
  z <- u - ubar
  if (!(max(abs(z)) > 0)) return(NULL)
  A <- cbind(a, cv)
  list(z = z, g_of = function(gam) {
    ab <- solve(A, gam)
    c(c = ab[[1L]] + ab[[2L]] * ubar, g = ab[[2L]])
  }, gam_of = function(c0, g) unname((c0 - g * ubar) * a + g * cv))
}

#' Which global proof each response admits, from the shape of its
#' likelihood: `"convex"`, `"search"` or `"scale"`, or a sentence saying
#' why none.
#'
#' With a fixed quantile and a constant sigma, the negative
#' log-likelihood of the asymmetric Laplace part is
#' `W log sigma + sum w_i rho_p(y_i - x_i b) / sigma`; in `t = 1 / sigma`
#' and `a = b / sigma` it is `-W log t + sum w_i rho_p(t y_i - x_i a)`,
#' since `rho_p` is positively homogeneous. Both terms are convex, so
#' every local maximum is the global one (a `zi` part is a logistic
#' regression on the zeros, convex and apart). With the quantile
#' estimated too, the profile in it has several local maxima, and
#' ald_quantile_search() decides ("search"). With a scale model of one
#' log-linear slope, `sigma ~ z`, the profile in the slope has several
#' local maxima too (with the quantile fixed at 0.2, 4 of 40 fits stopped
#' up to 0.153 below a multi-start maximum), and
#' ald_scale_search() decides, inside ald_quantile_search() when the
#' quantile is estimated ("scale"). With a quantile model of one term on
#' the logit link, `quantile ~ z`, and a constant sigma, the profile in
#' the model's two coefficients has several local maxima too (17 of 40
#' fits stopped up to 1.885 below the highest), and ald_qmodel_search()
#' decides ("qmodel"). A quantile model with more terms or another link,
#' one beside a scale model, or a scale model with more terms has no
#' proof.
#'
#' The constant's link may be any that maps its coefficient one-to-one
#' onto the parameter's range: the likelihood is then the same function
#' of sigma or the quantile. A box on log sigma keeps the concave case
#' (an interval in `t` is convex); a box on the quantile's coefficient
#' limits the search to the quantiles inside it, and a box on a constant
#' sigma beside a constant quantile is in the profile the search reads.
#' The searches of a scale or a quantile model profile sigma freely, so a
#' bound on it, or on the scale model, leaves the fit local (a bound was
#' seen crossed).
#'
#' Responses that share no parameter separate: the log-likelihood is
#' the sum of theirs, so the highest maximum is each response's highest
#' Returns `list(cases = )`, one case per response
#' with each constant's link, or the sentence with attribute `advice`,
#' the remedy the warning gives.
#'
#' @noRd
ald_global_case <- function(fit, blocks, bounds = NULL) {
  local_why <- function(x, advice) {
    structure(x, advice = advice, class = "ald_local_why")
  }
  rs <- names(fit$spec$responses)
  if (!setequal(names(blocks), rs)) {
    return(local_why(paste0("a response is not an asymmetric Laplace one ",
                            "the proof reads"),
                     paste0("Each asym_laplace() response fitted alone with ",
                            "a fixed quantile or a constant sigma has a ",
                            "proved highest maximum")))
  }
  if (isTRUE(tryCatch(fit_prior_density(fit), error = function(e) TRUE))) {
    return(local_why("a prior density makes the objective not convex",
                     paste0("Without the prior density, a model with a ",
                            "fixed quantile and a constant sigma, or an ",
                            "estimated constant quantile, has a proved ",
                            "highest maximum")))
  }
  om <- outer_par_map(fit)
  cases <- list()
  for (r in rs) {
    cs <- ald_case_one(fit, r, blocks[[r]], bounds, om)
    if (inherits(cs, "ald_local_why")) return(cs)
    cases[[r]] <- cs
  }
  known <- unlist(lapply(cases, `[[`, "known"))
  if (anyDuplicated(known)) {
    return(local_why("the responses share a parameter",
                     paste0("Each response fitted alone with a fixed ",
                            "quantile or a constant sigma has a proved ",
                            "highest maximum")))
  }
  if (!all(seq_along(fit$opt$par) %in% known)) {
    return(local_why("the model has parameters the proof does not read",
                     paste0("A model with a fixed quantile and a constant ",
                            "sigma, or an estimated constant quantile, has ",
                            "a proved highest maximum")))
  }
  list(cases = cases)
}

#' ald_global_case() for one response `r` with the block `blk`.
#'
#' @noRd
ald_case_one <- function(fit, r, blk, bounds, om) {
  local_why <- function(x, advice) {
    structure(x, advice = advice, class = "ald_local_why")
  }
  fr <- fit$frame
  # a constant whose link maps its one coefficient one-to-one onto the
  # parameter's range: the likelihood is the same function of the
  # parameter, so the proofs in sigma and the quantile carry over
  intercept_only <- function(lp, links) {
    !is.null(lp) && is.null(lp[["Z"]]) && is.null(lp[["nl_body"]]) &&
      is.null(lp[["offset"]]) && identical(lp[["par"]], "betad") &&
      (lp[["link"]][["name"]] %||% "") %in% links &&
      is.function(lp[["link"]][["linkfun"]]) &&
      is.function(lp[["link"]][["linkinv"]]) &&
      NCOL(lp[["X"]]) == 1L && all(lp[["X"]] == lp[["X"]][1L]) &&
      lp[["X"]][1L] > 0
  }
  ls <- fr[["linpreds"]][[linpred_key(r, "sigma")]]
  lq <- fr[["linpreds"]][[linpred_key(r, "quantile")]]
  ps <- ald_lp_pos(fit, ls, om)
  pq <- ald_lp_pos(fit, lq, om)
  sig_const <- intercept_only(ls, dpar_links_positive) &&
    length(ps) == 1L && !anyNA(ps)
  dir <- if (!sig_const) ald_scale_dir(ls, ps, blk)
  if (!sig_const && is.null(dir)) {
    return(local_why(paste0("sigma is neither one estimated constant nor ",
                            "log-linear in one term, so the likelihood is ",
                            "not proved concave"),
                     paste0("A scale model with one term on the log link ",
                            "(sigma ~ z), or a constant sigma, with a fixed ",
                            "quantile or an estimated constant one has a ",
                            "proved highest maximum")))
  }
  fixed_q <- !length(pq[!is.na(pq)])
  qdir <- if (!fixed_q && sig_const && !intercept_only(lq, dpar_links_unit)) {
    ald_qmodel_dir(lq, pq, blk)
  }
  if (!fixed_q && is.null(qdir) && (!intercept_only(lq, dpar_links_unit) ||
                                      length(pq) != 1L)) {
    return(local_why(paste0("the quantile has a model the search does not ",
                            "read, so the likelihood can have several local ",
                            "maxima"),
                     paste0("Fix the quantile for a quantile regression ",
                            "(bf(y ~ x, quantile = 0.5)), whose maximum is ",
                            "then the highest; a quantile model of one term ",
                            "on the logit link (quantile ~ z) with a constant ",
                            "sigma is searched for its highest maximum")))
  }
  zpos <- ald_lp_pos(fit, fr[["linpreds"]][[linpred_key(r, "zi")]], om)
  np <- length(fit$opt$par)
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  boxed <- function(pos) any(is.finite(lower[pos]) | is.finite(upper[pos]))
  kind <- if (sig_const && fixed_q) "convex" else if (!is.null(qdir)) {
    "qmodel"
  } else if (sig_const) "search" else "scale"
  if (!is.null(qdir) && boxed(pq)) {
    return(local_why(paste0("a bound on the quantile model limits the ",
                            "search"),
                     paste0("Without the bound on the quantile model, the ",
                            "maximum is proved the highest")))
  }
  # the concave case holds in a box on sigma, and the search over a
  # constant quantile reads the box of a constant sigma; the searches of a
  # scale or a quantile model profile sigma freely, so a box on it leaves
  # them open
  if (!kind %in% c("convex", "search") && boxed(ps)) {
    return(local_why(paste0("a bound on sigma limits the profile the ",
                            "search reads"),
                     paste0("Without the bound on sigma, or with a constant ",
                            "quantile and a constant sigma, the maximum ",
                            "is proved the highest")))
  }
  s_range <- c(0, Inf)
  if (kind == "search" && boxed(ps)) {
    # every link of a positive parameter rises
    ends <- c(lower[ps], upper[ps])
    at <- ls[["link"]][["linkinv"]](ls[["X"]][1L] * ends)
    s_range <- ifelse(is.finite(ends), pmax(at, 0), s_range)
    if (!isTRUE(s_range[1L] < s_range[2L])) {
      return(local_why("the bounds leave sigma no range",
                       "Widen the bounds on sigma"))
    }
  }
  p_range <- c(0, 1)
  if (!fixed_q && is.null(qdir)) {
    q_c <- lq[["X"]][1L]
    ends <- c(lower[pq], upper[pq])
    pe <- vapply(ends, function(e) {
      if (is.finite(e)) lq[["link"]][["linkinv"]](q_c * e) else NA_real_
    }, 0)
    p_range <- c(if (is.finite(pe[1L])) max(0, min(pe[1L], 1)) else 0,
                 if (is.finite(pe[2L])) max(0, min(pe[2L], 1)) else 1)
    if (!(p_range[1L] < p_range[2L])) {
      return(local_why("the bounds leave the quantile no range",
                       "Widen the bounds on the quantile"))
    }
  }
  list(kind = kind, resp = r, known = c(blk[["pos"]], ps,
                                        if (!fixed_q) pq, zpos),
       sig = ps, sig_c = if (sig_const) ls[["X"]][1L],
       sig_link = ls[["link"]], dir = dir, qdir = qdir,
       q = if (!fixed_q) pq, q_c = if (!fixed_q) lq[["X"]][1L],
       q_link = if (!fixed_q) lq[["link"]], p_range = p_range,
       s_range = s_range)
}

#' The upper bound of the profile `W (log p + log(1 - p) - log(S / W) -
#' 1)` on `[a, b]` when `S` is concave and is at least `Sa` and `Sb` at
#' the ends (at least 0 at 0 and 1): `S` lies above the chord
#' `c0 + c1 p`, whose profile is largest at an end or at a root of
#' `c1 p^2 + 2 c0 p - c0 = 0`. In a box `s_range` on sigma the profile
#' (ald_const_value()) falls as `S` grows too, so the chord bounds it the
#' same way. Returns the bound and the point to split at.
#'
#' @noRd
ald_chord_bound <- function(a, b, Sa, Sb, W, s_range = c(0, Inf)) {
  if (a == 0 && s_range[1L] == 0) {
    return(c(W * (log(b / Sb) + log(W) - 1), (a + b) / 2))
  }
  if (b == 1 && s_range[1L] == 0) {
    return(c(W * (log((1 - a) / Sa) + log(W) - 1), (a + b) / 2))
  }
  c1 <- (Sb - Sa) / (b - a)
  c0 <- Sa - c1 * a
  cand <- c(a, b)
  disc <- c0 * (c0 + c1)
  if (c1 == 0) {
    cand <- c(cand, 0.5)
  } else if (disc >= 0) {
    cand <- c(cand, (-c0 + c(-1, 1) * sqrt(disc)) / c1)
  }
  # where sigma is held at an end `s` of its box the profile is
  # `W log(p (1 - p)) - S / s`, stationary at one point of (0, 1)
  s <- s_range[s_range > 0 & is.finite(s_range)]
  cand <- c(cand, 2 * W / (c1 / s + 2 * W + sqrt((c1 / s)^2 + 4 * W^2)))
  cand <- cand[cand >= a & cand <= b]
  v <- ald_const_value(cand, c0 + c1 * cand, W, s_range)
  k <- which.max(v)
  at_p <- cand[k]
  # a split at an end would not shrink the interval
  if (at_p <= a + 1e-3 * (b - a) || at_p >= b - 1e-3 * (b - a)) {
    at_p <- (a + b) / 2
  }
  c(v[k], at_p)
}

#' The profile of a constant sigma, in its box `s_range`, at the quantile
#' `p` with the check sum `S`: sigma is `S / W` where the box holds it,
#' else the box's nearer end.
#'
#' @noRd
ald_const_value <- function(p, S, W, s_range = c(0, Inf)) {
  s <- pmin(pmax(S / W, s_range[1L]), s_range[2L])
  W * (log(p) + log1p(-p) - log(s)) - S / s
}

#' The highest maximum of the asymmetric Laplace part over an estimated
#' constant quantile, by branch and bound on the quantile `p`.
#'
#' With sigma profiled the log-likelihood in `p` is
#' `W (log p + log(1 - p) - log(S(p) / W) - 1)`, with `S(p)` the
#' minimum of `sum w_i rho_p(y_i - x_i b)` over b: a minimum of
#' functions linear in `p`, so concave and piecewise linear, with a
#' breakpoint wherever the quantile regression's solution changes. On
#' an interval `[a, b]` a concave `S` lies above its chord
#' (ald_chord_bound()), which bounds the profile; the bound is exact on
#' an interval with no breakpoint inside, where `S` is its chord. An
#' interval whose bound is within `tol` of the best value seen is
#' dropped; the others are split at the bound's maximum, which on an
#' interval with no breakpoint is the profile's own, until none is left.
#' Each `S(p)` is one exact linear program (ald_vertex_try(), warm from
#' the nearest basis).
#'
#' With a scale model `sigma ~ z` (`z` given, ald_scale_dir()), `S(p)` is
#' the least over the slope `g` of the same sum at weights
#' `w exp(-g z)`, found by ald_scale_search() to within `tol / 4`: still
#' a minimum of functions linear in `p`, so concave, and the bound is
#' read at the least value that search proved. `range` is the box's
#' range of the quantile. Returns `p`, `S`, `b`, `g`, `value` of the best
#' point, `proved` (no interval left above it) and `evals`, the linear
#' programs solved.
#'
#' @noRd
ald_quantile_search <- function(blk, p_fit, b_fit, tol, range = c(0, 1),
                                z = NULL, g_fit = 0, s_range = c(0, Inf)) {
  X <- blk[["X"]]
  y <- blk[["y"]]
  w <- blk[["w"]]
  W <- sum(w)
  n <- length(y)
  tin <- tol / 4
  # state the inner functions share
  acc <- new.env(parent = emptyenv())
  acc$pts <- list()
  acc$evals <- 0L
  pvec <- function() vapply(acc$pts, `[[`, 0, "p")
  at <- function(p) {
    nb <- if (length(acc$pts)) acc$pts[[which.min(abs(pvec() - p))]]
    if (is.null(z)) {
      v <- ald_vertex_try(X, y, w, rep(p, n), nb$b %||% b_fit, nb$h)
      acc$evals <- acc$evals + 1L
      if (is.null(v)) return(NULL)
      r <- y - drop(X %*% v$b)
      S <- sum(w * r * (p - (r < 0)))
      if (!(is.finite(S) && S > 0)) return(NULL)
      pt <- list(p = p, S = S, S_lo = S, b = v$b, h = v$h, g = 0)
    } else {
      if (acc$evals * n > ald_scale_work_limit()) {
        acc$capped <- TRUE
        return(NULL)
      }
      # a quantile whose profile is proved more than ald_scale_coarse below
      # the best point so far needs no closer proof: the chords next to it
      # read its proved bound, which keeps them that far below too
      best <- if (length(acc$pts)) max(vapply(acc$pts, `[[`, 0, "value"))
      stop_at <- if (is.null(best)) Inf else {
        log(p) + log1p(-p) + log(W) - 1 - (best - ald_scale_coarse) / W
      }
      s <- ald_scale_search(blk, z, p, nb$g %||% g_fit, nb$b %||% b_fit,
                            tin, nb$h, stop_at = stop_at)
      acc$evals <- acc$evals + s$evals
      acc$nomax <- isTRUE(acc$nomax) || isTRUE(s$nomax)
      acc$capped <- isTRUE(acc$capped) || isTRUE(s$capped)
      if (!isTRUE(s$proved) || !is.finite(s$logS)) return(NULL)
      pt <- list(p = p, S = exp(s$logS),
                 S_lo = exp(min(s$lower, s$logS - tin / W)),
                 b = s$b, h = s$h, g = s$g)
    }
    pt$value <- ald_const_value(p, pt$S, W, s_range)
    acc$pts[[length(acc$pts) + 1L]] <- pt
    pt
  }
  fail <- function() {
    list(proved = FALSE, evals = acc$evals, nomax = isTRUE(acc$nomax),
         capped = isTRUE(acc$capped))
  }
  step <- if (is.null(z)) 1 / 32 else 1 / 8
  grid <- c(seq(step, 1 - step, by = step), p_fit, range)
  grid <- unique(grid[grid >= range[1L] & grid <= range[2L] &
                        grid > 0 & grid < 1])
  # the fit's own quantile first, so the others are read against it
  grid <- c(intersect(p_fit, grid), sort(setdiff(grid, p_fit)))
  for (p in grid) {
    if (is.null(at(p))) return(fail())
  }
  bounds_now <- function() {
    o <- order(pvec())
    ps <- pvec()[o]
    Ss <- vapply(acc$pts, `[[`, 0, "S_lo")[o]
    if (range[1L] == 0) {
      ps <- c(0, ps)
      Ss <- c(0, Ss)
    }
    if (range[2L] == 1) {
      ps <- c(ps, 1)
      Ss <- c(Ss, 0)
    }
    m <- length(ps) - 1L
    out <- vapply(seq_len(m), function(j) {
      ald_chord_bound(ps[j], ps[j + 1L], Ss[j], Ss[j + 1L], W, s_range)
    }, numeric(2))
    list(ub = out[1L, ], split = out[2L, ], width = diff(ps))
  }
  # the sigma-model search counts its linear programs, the plain one its
  # points
  repeat {
    if (if (is.null(z)) length(acc$pts) > ald_search_evals else
          acc$evals * n > ald_scale_work_limit()) {
      acc$capped <- !is.null(z)
      break
    }
    best <- max(vapply(acc$pts, `[[`, 0, "value"))
    bn <- bounds_now()
    open <- which(bn$ub > best + tol & bn$width > 1e-12)
    if (!length(open)) break
    j <- open[which.max(bn$ub[open])]
    if (is.null(at(bn$split[j]))) return(fail())
  }
  vals <- vapply(acc$pts, `[[`, 0, "value")
  top <- acc$pts[[which.max(vals)]]
  bn <- bounds_now()
  # whether the best point is the outermost one read toward an open end
  # of (0, 1), so that it lies in the end interval, where the profile may
  # rise toward the end
  pv <- pvec()
  end <- if (range[1L] == 0 && top$p <= min(pv)) -1L else
    if (range[2L] == 1 && top$p >= max(pv)) 1L else 0L
  c(top, list(proved = all(bn$ub <= max(vals) + tol), evals = acc$evals,
              capped = isTRUE(acc$capped), end = end))
}

#' The most linear programs ald_quantile_search() solves: on the
#' measured designs (100 rows and more) the search ends well below it.
#'
#' @noRd
ald_search_evals <- 600L

#' The most work, in linear programs times rows, of the searches with a
#' scale model: all of them in ald_quantile_search(), a tenth of it in
#' one ald_scale_search(); `options(frmtmb.ald_scale_work = )` moves it.
#' A linear program's cost grows with the rows, so the cap bounds the
#' time, at about 35 s. At 20000 rows the search with an estimated
#' quantile settles at a third of it. A search that does not settle within
#' it leaves the fit local, and the warning names the cap.
#'
#' @noRd
ald_scale_work <- 5e7

#' How far below the best point so far, in log-likelihood, a quantile's
#' profile need only be proved in ald_quantile_search() with a scale
#' model; closer quantiles are proved to the search's own tolerance.
#'
#' @noRd
ald_scale_coarse <- 1

#' The cap in force: `options(frmtmb.ald_scale_work = )`, else
#' `ald_scale_work`.
#'
#' @noRd
ald_scale_work_limit <- function() {
  v <- getOption("frmtmb.ald_scale_work", ald_scale_work)
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0) {
    ald_scale_work
  } else v
}

#' The highest maximum over the slope `g` of a scale model, at a fixed
#' quantile `p`, with log sigma `c + g z` (`z` centered, ald_scale_dir()).
#'
#' With `c` and the location profiled, the log-likelihood in `g` is
#' `W (log p + log(1 - p) - log(S(g) / W) - 1)`, `S(g)` the least
#' `sum w_i exp(-g z_i) rho_p(y_i - x_i b)` over b (the term `g sum w z`
#' is 0 by the centering). So the search finds the least `S`, by branch
#' and bound on `g`. Between two slopes `g1` and `g2` with
#' `S(g1) <= S(g2)`, each weight `exp(-g z_i)` is above its tangent at
#' `g1`, which is linear in `g` and positive while `(g2 - g1) |z_i| < 1`;
#' the least sum at those weights is a minimum of functions linear in
#' `g`, so concave, and least at an end. At `g1` it is `S(g1)` itself, so
#' one linear program at `g2` bounds `S` from below on the interval. The
#' tangent at the lower end, not at the center, closes an interval beside
#' the minimum as soon as `S` rises across it. A row whose tangent would
#' reach 0 takes one farther in, and the bound then reads both ends.
#' Beyond a far end `G`, the rows on the far side of `z` alone, at their
#' weights at `G`, bound it: `exp(-g z_i)` only grows there. An interval
#' whose bound is within `tol` of the best value seen is dropped; the
#' others are cut nearer their lower end, until none is left or every
#' bound is above `stop_at`. A scale model with no maximum (sigma to 0
#' along a set of rows the location fits exactly) has no far end, and the
#' search fails. Returns the least `logS` and its `g`, `b` and `h`,
#' `proved` and `evals`.
#'
#' @noRd
ald_scale_search <- function(blk, z, p, g0, b0, tol, h0 = NULL,
                             stop_at = Inf) {
  X <- blk[["X"]]
  y <- blk[["y"]]
  w <- blk[["w"]]
  W <- sum(w)
  lwb <- log(w)
  n <- length(y)
  pv <- rep(p, n)
  zmax <- max(abs(z))
  ltol <- tol / W
  acc <- new.env(parent = emptyenv())
  acc$evals <- 0L
  acc$best <- NULL
  fail <- function(nomax = FALSE, capped = FALSE) {
    list(proved = FALSE, evals = acc$evals, nomax = nomax, capped = capped)
  }
  # the least sum at weights a * exp(m), on the log scale; rows whose
  # weight is 0 in double precision leave the program, which only lowers
  # it
  lp <- function(a, m, bb, hb) {
    full <- all(a > 0)
    idx <- if (full) seq_len(n) else which(a > 0)
    if (length(idx) <= ncol(X)) return(list(logS = -Inf))
    hh <- if (length(hb)) match(hb, idx)
    if (anyNA(hh)) hh <- NULL
    acc$evals <- acc$evals + 1L
    v <- if (full) {
      ald_vertex_try(X, y, a, pv, bb %||% b0, hh)
    } else {
      ald_vertex_try(X[idx, , drop = FALSE], y[idx], a[idx], pv[idx],
                     bb %||% b0, hh)
    }
    if (is.null(v)) return(NULL)
    list(logS = if (v$S > 0) log(v$S) + m else -Inf, b = v$b, h = idx[v$h])
  }
  # the least sum at slope g; the point keeps its weights, which the
  # bounds next to it read
  at <- function(g, bb = NULL, hb = NULL) {
    lw <- lwb - g * z
    m <- max(lw)
    a <- exp(lw - m)
    v <- lp(a, m, bb, hb)
    if (is.null(v)) return(NULL)
    pt <- list(g = g, logS = v$logS, b = v$b, h = v$h, a = a, m = m)
    if (is.finite(v$logS) &&
          (is.null(acc$best) || v$logS < acc$best$logS)) {
      acc$best <- pt
    }
    pt
  }
  # the best point moved to the local minimum of S next to it: the least
  # over g at its location, then the location there, in turn. A box whose
  # end is that minimum closes at a wider width.
  polish <- function() {
    for (it in seq_len(20L)) {
      bs <- acc$best
      r <- y - drop(X %*% bs$b)
      e <- w * r * (p - (r < 0))
      g <- bs$g
      for (nw in seq_len(30L)) {
        q <- -g * z
        q <- e * exp(q - max(q))
        q <- q / sum(q)
        zb <- sum(q * z)
        dg <- zb / sum(q * (z - zb)^2)
        if (!is.finite(dg)) break
        g <- g + max(-1 / zmax, min(1 / zmax, dg))
        if (abs(dg) * zmax < 1e-9) break
      }
      if (is.null(at(g, bs$b, bs$h))) return(FALSE)
      if (!(acc$best$logS < bs$logS - ltol / 100)) break
    }
    TRUE
  }
  if (is.null(at(g0, b0, h0)) || is.null(acc$best)) return(fail())
  if (!polish()) return(fail())
  # the rows on one side of z that the location fits exactly: sigma can
  # go to 0 there while S goes to 0, so the likelihood has no maximum
  exact_side <- function(rows) {
    if (!any(rows)) return(FALSE)
    Xr <- X[rows, , drop = FALSE]
    if (nrow(Xr) <= ncol(Xr) && qr(Xr)$rank == nrow(Xr)) return(TRUE)
    v <- ald_vertex_try(Xr, y[rows], w[rows], rep(0.5, sum(rows)), b0)
    !is.null(v) && all(v$r == 0)
  }
  mid <- acc$best
  ends <- c(mid$g, mid$g)
  for (side in c(-1, 1)) {
    rows <- if (side > 0) z < 0 else z > 0
    # the far end starts one unit of z out, so the units of z do not set
    # the first step (in units of 1000 every first step underflowed)
    d <- 1 / zmax
    repeat {
      G <- mid$g + side * d
      lw <- ifelse(rows, lwb - G * z, -Inf)
      m <- max(lw)
      v <- lp(exp(lw - m), m, mid$b, NULL)
      if (is.null(v)) return(fail())
      if (v$logS >= acc$best$logS - ltol) break
      if (!is.finite(v$logS) &&
            exact_side(if (side > 0) z <= 0 else z >= 0)) {
        return(fail(nomax = TRUE))
      }
      d <- 2 * d
      if (d * zmax > 2^30) return(fail())
    }
    ends[(side + 3) / 2] <- G
  }
  # the bound between the points P and Q (see above); `up` is the interval
  # this one was cut from, whose bound holds here too
  bound <- function(P, Q, up = NULL) {
    iv <- list(P = P, Q = Q, lb = up$lb %||% -Inf, loss = Inf)
    near <- if (P$logS <= Q$logS) P else Q
    far <- if (P$logS <= Q$logS) Q else P
    step <- far$g - near$g
    iv$near <- near$g
    iv$step <- step
    x <- step * z
    # the bound falls short of the near end by the square of the width, so
    # one that would still be far short is not read
    if (identical(up$near, near$g) && is.finite(up$loss)) {
      loss <- up$loss * (step / up$step)^2
      if (loss > 2 * slack() + near$logS - acc$best$logS) {
        iv$loss <- loss
        return(iv)
      }
    }
    # a row whose tangent at the near end would reach 0 takes the tangent
    # farther in, below its weight at the near end too
    s_n <- near$logS
    a <- near$a
    if (any(cutr <- x > 0.75)) {
      tx <- x[cutr] - 0.75
      a[cutr] <- a[cutr] * exp(-tx) * (1 + tx)
      v <- lp(a, near$m, near$b, near$h)
      if (is.null(v)) return(NULL)
      s_n <- v$logS
      a <- a * (1 - x)
      a[cutr] <- near$a[cutr] * exp(-tx) * 0.25
    } else a <- a * (1 - x)
    v <- lp(a, near$m, far$b, far$h)
    if (is.null(v)) return(NULL)
    iv$lb <- max(iv$lb, min(s_n, v$logS))
    iv$loss <- near$logS - min(s_n, v$logS)
    iv
  }
  # how far below the best point a bound may stay
  slack <- function() max(ltol, acc$best$logS - stop_at)
  boxes <- list()
  # cuts the interval `j` at the point `pt`; NULL where a bound fails
  cut_at <- function(j, pt) {
    bx <- boxes[[j]]
    kids <- list(bound(bx$P, pt, bx), bound(pt, bx$Q, bx))
    if (any(vapply(kids, is.null, NA))) return(NULL)
    c(boxes[-j], kids)
  }
  lo <- at(ends[1L], mid$b, mid$h)
  hi <- at(ends[2L], mid$b, mid$h)
  if (is.null(lo) || is.null(hi)) return(fail())
  boxes <- list(bound(lo, mid), bound(mid, hi))
  if (any(vapply(boxes, is.null, NA))) return(fail())
  proved <- FALSE
  repeat {
    lbs <- vapply(boxes, `[[`, 0, "lb")
    open <- which(lbs < acc$best$logS - ltol)
    # the least S proved so far: every box's bound, and beyond the far
    # ends the tails, which were above the best then and so are now
    lower <- min(c(lbs, acc$best$logS - ltol))
    if (!length(open) || lower >= stop_at) {
      proved <- TRUE
      break
    }
    if (acc$evals * n > ald_scale_work_limit() / 10) {
      acc$capped <- TRUE
      break
    }
    j <- open[which.min(lbs[open])]
    bx <- boxes[[j]]
    old <- acc$best
    near <- if (bx$P$logS <= bx$Q$logS) bx$P else bx$Q
    # a quarter of the way from the lower end, where S has usually risen
    # enough for the rest to close, or where the bound is due to close
    frac <- if (is.finite(bx$loss)) {
      max(0.25, min(0.5, sqrt(0.7 * slack() / max(bx$loss, slack()))))
    } else 0.5
    pt <- at(near$g + frac * bx$step, near$b, near$h)
    if (is.null(pt) || is.null(boxes <- cut_at(j, pt))) return(fail())
    if (acc$best$logS < old$logS - ltol) {
      if (!polish()) return(fail())
      bg <- acc$best$g
      j <- which(vapply(boxes, function(b) b$P$g < bg && bg < b$Q$g, NA))
      if (length(j) && is.null(boxes <- cut_at(j, acc$best))) return(fail())
    }
  }
  best <- acc$best[c("g", "b", "h", "logS")]
  c(best, list(proved = proved, evals = acc$evals, lower = lower,
               capped = isTRUE(acc$capped)))
}

#' The profile value `W (log p + log(1 - p) - log(S / W) - 1)` of a
#' response's case at the outer parameters `par`, its location at its
#' exact solution, and the quantile and slope it reads there.
#'
#' @noRd
ald_case_value <- function(cs, blk, par, p_fix) {
  if (identical(cs$kind, "qmodel")) {
    ab <- cs$qdir$ab_of(par[cs$q])
    e <- (1 - cs$qdir$lam) * ab[1L] + cs$qdir$lam * ab[2L]
    w <- blk[["w"]]
    W <- sum(w)
    r <- blk[["y"]] - drop(blk[["X"]] %*% par[blk[["pos"]]])
    S <- sum(w * (stats::plogis(e) * pmax(r, 0) +
                    stats::plogis(-e) * pmax(-r, 0)))
    return(list(value = sum(w * ald_qm_h(e)) - W * log(S / W) - W,
                qa = ab[1L], qb = ab[2L]))
  }
  p <- if (is.null(cs$q)) p_fix else cs$q_link$linkinv(cs$q_c * par[cs$q])
  g <- if (identical(cs$kind, "scale")) {
    cs$dir$g_of(par[cs$sig])[["g"]]
  } else 0
  z <- cs$dir$z %||% 0
  w <- blk[["w"]]
  W <- sum(w)
  r <- blk[["y"]] - drop(blk[["X"]] %*% par[blk[["pos"]]])
  lw <- log(w) - g * z
  m <- max(lw)
  S <- sum(exp(lw - m) * r * (p - (r < 0)))
  list(value = if (is.null(cs$dir)) {
    ald_const_value(p, S * exp(m), W, cs$s_range)
  } else W * (log(p) + log1p(-p) - (log(S) + m) + log(W) - 1),
  p = p, g = g)
}

#' The global search of one response's case from the local run's
#' parameters `par`: NULL for the concave case, which needs none, or
#' `search` (the highest point found and whether it is proved) with
#' `start`, the outer parameters at that point, when it is above the
#' run by more than `tol`.
#'
#' @noRd
ald_case_search <- function(cs, blk, par, p_fix, tol) {
  if (identical(cs$kind, "convex")) return(NULL)
  cur <- ald_case_value(cs, blk, par, p_fix)
  b <- par[blk[["pos"]]]
  W <- sum(blk[["w"]])
  if (identical(cs$kind, "qmodel")) {
    s <- ald_qmodel_search(blk, cs$qdir, cur$qa, cur$qb, b, tol)
    out <- list(search = s, value = cur$value)
    if (!identical(s$nomax %||% 0L, 0L)) out$nomax_end <- s$nomax
    # a search that did not settle still moves the fit to a higher point
    # it read; the fit then stays local
    if (!isTRUE(s$value > cur$value + tol)) return(out)
    start <- par
    start[cs$q] <- cs$qdir$beta_of(s$qa, s$qb)
    start[cs$sig] <- cs$sig_link$linkfun(s$S / W) / cs$sig_c
    start[blk[["pos"]]] <- s$b
    return(c(out, list(start = start)))
  }
  if (identical(cs$kind, "search")) {
    s <- ald_quantile_search(blk, cur$p, b, tol, range = cs$p_range,
                             s_range = cs$s_range)
  } else if (is.null(cs$q)) {
    s <- ald_scale_search(blk, cs$dir$z, p_fix, cur$g, b, tol)
    if (isTRUE(s$proved)) {
      s$p <- p_fix
      s$S <- exp(s$logS)
      s$value <- W * (log(p_fix) + log1p(-p_fix) - s$logS + log(W) - 1)
    }
  } else {
    s <- ald_quantile_search(blk, cur$p, b, tol, range = cs$p_range,
                             z = cs$dir$z, g_fit = cur$g)
  }
  out <- list(search = s, value = cur$value, p = cur$p)
  # the best point in an end interval with the profile still rising
  # toward the end (higher halfway to it): the likelihood's highest value
  # is the limit at quantile 0 or 1, which no quantile reaches, so it has
  # no maximum (a quantile run out to 1e-8 was reported the highest
  # maximum)
  if (isTRUE(s$proved) && !is.null(cs$q) && !identical(s$end, 0L) &&
        !is.null(s$end)) {
    p2 <- if (s$end < 0) s$p / 2 else (1 + s$p) / 2
    v2 <- if (is.null(cs$dir)) {
      n <- length(blk[["y"]])
      v <- ald_vertex_try(blk[["X"]], blk[["y"]], blk[["w"]], rep(p2, n), s$b,
                          s$h)
      if (!is.null(v)) {
        S2 <- sum(blk[["w"]] * v$r * (p2 - (v$r < 0)))
        if (S2 > 0) ald_const_value(p2, S2, W, cs$s_range)
      }
    } else {
      s2 <- ald_scale_search(blk, cs$dir$z, p2, s$g, s$b, tol / 4, s$h)
      if (isTRUE(s2$proved) && is.finite(s2$logS)) {
        W * (log(p2) + log1p(-p2) - s2$logS + log(W) - 1)
      }
    }
    # the inner search proves its point to tol / 4 only
    slack <- if (is.null(cs$dir)) 1e-12 * abs(s$value) else tol / 4
    if (isTRUE(v2 >= s$value - slack)) {
      out$nomax_end <- s$end
      return(out)
    }
  }
  if (!isTRUE(s$proved) || !(s$value > cur$value + tol)) return(out)
  start <- par
  if (!is.null(cs$q)) {
    start[cs$q] <- cs$q_link$linkfun(s$p) / cs$q_c
  }
  if (identical(cs$kind, "search")) {
    sg <- min(max(s$S / W, cs$s_range[1L]), cs$s_range[2L])
    start[cs$sig] <- cs$sig_link$linkfun(sg) / cs$sig_c
  } else {
    start[cs$sig] <- cs$dir$gam_of(log(s$S / W), s$g)
  }
  start[blk[["pos"]]] <- s$b
  c(out, list(start = start))
}

#' Whether the parameters `held` at a bound are where the likelihood
#' stops rising: the gradient of the objective points out of the box, or
#' a Newton step back inside would gain at most `tol`. The step moves the
#' smooth parameters `free` too: with them held, a held parameter
#' correlated with a free one reads a gain smaller by `1 - rho^2` (on a
#' zi model of two correlated terms, 1.5e-6 where the step gains 1.5e-4).
#' NULL when so, else why not.
#'
#' @noRd
ald_held_ok <- function(obj, par, at_lo, at_hi, tol, free = integer(0)) {
  held <- c(at_lo, at_hi)
  if (!length(held)) return(NULL)
  g <- tryCatch(drop(obj$gr(par)), error = function(e) NULL)
  H <- tryCatch(obj_he_cached(obj, par), error = function(e) NULL)
  if (is.null(g) || !all(is.finite(g[c(held, free)])) || !is.matrix(H)) {
    return("the gradient at a bound could not be evaluated")
  }
  # the objective is the negative log-likelihood: at a lower bound it
  # must not fall going up, at an upper one going down
  inward <- c(-g[at_lo], g[at_hi])
  inn <- held[inward > 0]
  if (!length(inn)) return(NULL)
  A <- c(free, inn)
  HA <- (H[A, A, drop = FALSE] + t(H[A, A, drop = FALSE])) / 2
  R <- if (all(is.finite(HA))) tryCatch(chol(HA), error = function(e) NULL)
  # what the held parameters add to the step over the free ones (the
  # free ones' own gain is the local proof's, already within tol): the
  # Schur complement's gain
  nf <- length(free)
  gain <- if (!is.null(R)) {
    z <- backsolve(R, g[A], transpose = TRUE)
    sum(z[seq_along(z) > nf]^2) / 2
  } else Inf
  if (!(gain <= tol)) {
    return(paste0("the likelihood still rises from a bound into the box ",
                  "(a Newton step would gain ", format(gain, digits = 3),
                  ")"))
  }
  NULL
}

#' Whether the likelihood of a fit whose local run did not settle has no
#' maximum: the sentence that says so, or NULL.
#'
#' On skewed errors the estimated quantile can run to 0 or 1, where the
#' curvature vanishes, so the local run fails there and names the
#' curvature, which is a symptom. The search needs no local maximum to
#' read the profile toward that end (exponential errors, 200 rows, a
#' quantile model of one term: 5 of 12 fits). Only the sentence changes,
#' so the search gets a tenth of its work cap, and one that needs more
#' says nothing.
#'
#' @noRd
ald_no_max <- function(fit, blocks, bounds, par, tol) {
  case <- ald_global_case(fit, blocks, bounds)
  if (inherits(case, "ald_local_why")) return(NULL)
  old <- options(frmtmb.ald_scale_work = ald_scale_work_limit() / 10)
  on.exit(options(old), add = TRUE)
  for (cs in case$cases) {
    if (is.null(cs$q)) next
    sr <- tryCatch(ald_case_search(cs, blocks[[cs$resp]], par, NULL, tol),
                   error = keep_missing(NULL))
    if (is.null(sr[["nomax_end"]])) next
    return(paste0("the likelihood has no maximum: it still rises as the ",
                  "quantile of response ", cs$resp, " goes to ",
                  if (sr$nomax_end < 0) "0" else "1"))
  }
  NULL
}

#' Move an asym_laplace() fit without random effects to the exact
#' quantile regression solution, prove that it is a maximum, and prove
#' it the highest where the likelihood's shape allows.
#'
#' The optimizer stops on the kinks of the likelihood (code 8, or a
#' gradient of 0.1 to 3 at code 0 or 4): measured against
#' quantreg::rq() at the fit's own scale and quantile, 43 of 179 fits on
#' 0.83.0 stopped more than 2e-5 below it, up to 0.042.
#' With the scale and the
#' quantile held, the location coefficients minimize a weighted check
#' function, a linear program, so they are found exactly
#' (ald_vertex_try()); the scale, the quantile and every other parameter
#' enter smoothly, so a Newton step on them, with the location solved
#' again, settles them (ald_local()).
#'
#' The local proof: the location is the exact optimum for the scale and
#' quantile held (the vertex condition), and the Newton gain over the
#' rest is within `min(conv_at_max_tol, grad_tol)` on a Hessian that is
#' positive definite. The kinks sit on hyperplanes in the location
#' alone, so the derivative in the other parameters is continuous across
#' them and this is the first-order condition of the whole problem, at a
#' minimum in the location; so the point is a local maximum of the
#' likelihood (strict when the vertex condition holds with a positive
#' margin; a margin of 0 is a solution that is not unique). A smooth
#' parameter the optimizer left at a bound of its box stays there, and
#' the likelihood must not rise from it into the box (ald_held_ok():
#' such fits warned that they had not converged).
#'
#' The global proof (ald_global_case()): with a fixed quantile and a
#' constant sigma the likelihood is concave in a reparameterization, so
#' the local maximum is the global one, in the box too; with an
#' estimated constant quantile or a scale model `sigma ~ z`,
#' ald_quantile_search() or ald_scale_search() finds the highest maximum,
#' and the local run restarts there when it is higher. Only a fit proved
#' global gets code 0, its message says so, and the optimizer's own code
#' and message are kept in `ald_cert`. A fit proved only local keeps the
#' optimizer's code and gets the message and the warning of a local
#' maximum (ald_local_message()). Returns the fit's `opt` with `ald_cert`
#' (`ok`, `global`, `why` when not proved, `local` when not global, and
#' the numbers); NULL for a fit this does not apply to.
#'
#' @noRd
ald_polish <- function(fit, bounds) {
  rs <- ald_fixed_resps(fit)
  if (!length(rs)) return(NULL)
  opt <- fit$opt
  fail <- function(why) {
    opt$ald_cert <- list(ok = FALSE, why = why)
    opt
  }
  blocks <- ald_lp_blocks(fit, rs, bounds)
  if (is.character(blocks)) return(fail(blocks))
  obj <- fit$obj
  saved <- obj_state_save(obj)
  restore <- function() obj_state_restore(obj, saved)
  p0 <- opt$par
  fn <- function(q) {
    v <- tryCatch(se_quiet(obj$fn(q)), error = function(e) NA_real_)
    if (is.finite(v)) v else NA_real_
  }
  f0 <- fn(p0)
  if (!is.finite(f0)) {
    restore()
    return(fail("the objective is not finite at the stop"))
  }
  np <- length(p0)
  bpos <- unlist(lapply(blocks, `[[`, "pos"))
  tpos <- setdiff(seq_along(p0), bpos)
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  # a parameter the optimizer left at a bound stays there; a step keeps
  # the others strictly inside the box, where the first-order condition
  # is the gradient's
  if (any(p0[tpos] < lower[tpos] | p0[tpos] > upper[tpos])) {
    restore()
    return(fail("a scale or quantile coefficient is outside its bounds"))
  }
  at_bound <- function(q) {
    list(lo = tpos[q[tpos] <= lower[tpos]], hi = tpos[q[tpos] >= upper[tpos]])
  }
  hb <- at_bound(p0)
  held <- c(hb$lo, hb$hi)
  free <- setdiff(tpos, held)
  inside <- function(q) all(q[free] > lower[free] & q[free] < upper[free])
  tol <- min(conv_at_max_tol, fit$control$grad_tol %||% 1e-3)
  proved <- function(run, hb) {
    if (!is.null(run$why)) return(run$why)
    if (!(run$gain <= tol)) {
      return(paste0("a Newton step in the scale and the quantile would ",
                    "still gain ", format(run$gain, digits = 3)))
    }
    if (run$margin < -ald_margin_tol) {
      return("the vertex condition does not hold")
    }
    ald_held_ok(obj, run$par, hb$lo, hb$hi, tol,
                setdiff(tpos, c(hb$lo, hb$hi)))
  }
  run <- ald_local(fit, blocks, p0, fn, inside, held = held)
  why <- proved(run, hb)
  if (!is.null(why)) {
    # from the stop's scale and quantile: a run toward a limit ends far
    # out, where the search needs many more programs
    at <- replace(run$par, tpos, p0[tpos])
    no_max <- if (all(is.finite(run$par))) {
      ald_no_max(fit, blocks, bounds, at, tol)
    }
    restore()
    return(fail(no_max %||% why))
  }
  # the global proof
  case <- ald_global_case(fit, blocks, bounds)
  global <- FALSE
  searches <- list()
  local <- if (inherits(case, "ald_local_why")) as.vector(case)
  # a search that read the likelihood still rising toward a limit: the
  # start check (R/cert-starts.R) does not run on a fit with no maximum
  nomax <- FALSE
  advice <- attr(case, "advice")
  quantile_advice <- paste0("Fix the quantile for a quantile ",
                            "regression (bf(y ~ x, quantile = 0.5)), ",
                            "whose maximum is then the highest")
  if (is.null(local)) {
    fp <- fit
    fp$estimates <- ald_est_at(fit, run$par)
    dp <- tryCatch(eval_dpars(fp, b = NULL), error = keep_missing(NULL))
    start <- run$par
    targets <- list()
    for (cs in case$cases) {
      blk <- blocks[[cs$resp]]
      p_fix <- if (is.null(cs$q)) {
        qv <- as.numeric(dp[[cs$resp]][["quantile"]])
        unique(if (length(qv) == 1L) qv else qv[blk[["rows"]]])
      }
      if (is.null(cs$q) && !(length(p_fix) == 1L &&
                               isTRUE(p_fix > 0 && p_fix < 1))) {
        local <- "the fixed quantile could not be read"
        break
      }
      sr <- ald_case_search(cs, blk, run$par, p_fix, tol)
      if (is.null(sr)) next
      searches[[cs$resp]] <- sr$search[intersect(c("p", "g", "qa", "qb",
                                                   "value", "evals",
                                                   "proved"),
                                                 names(sr$search))]
      if (!is.null(sr$nomax_end) && identical(cs$kind, "qmodel")) {
        # the quantile model moves to the highest point it read first
        pq <- stats::plogis(c(sr$search$qa, sr$search$qb))
        nomax <- TRUE
        local <- paste0("the likelihood has no maximum: it still rises as ",
                        "the quantile of response ", cs$resp, " goes to ",
                        if (sr$nomax_end < 0) "0" else "1",
                        " at every value of the quantile model's term (the ",
                        "highest point the search found has quantiles ",
                        format(min(pq), digits = 3), " to ",
                        format(max(pq), digits = 3), ")")
      } else if (!is.null(sr$nomax_end)) {
        nomax <- TRUE
        local <- paste0("the likelihood has no maximum: it still rises as the ",
                        "quantile of response ", cs$resp, " goes to ",
                        if (sr$nomax_end < 0) "0" else "1",
                        " (the highest point the search found is at ",
                        "quantile ", format(sr$search$p, digits = 3), ")")
        break
      } else if (!isTRUE(sr$search$proved)) {
        what <- paste0("the search over ", if (cs$kind == "qmodel") {
          "the quantile model"
        } else if (cs$kind == "scale") {
          "the scale model"
        } else "the quantile", " of response ", cs$resp)
        nomax <- isTRUE(sr$search$nomax)
        local <- if (nomax) {
          paste0("the likelihood has no maximum: the location fits every ",
                 "row on one side of the scale model's term exactly, so ",
                 "sigma can go to 0 there while the likelihood grows")
        } else if (isTRUE(sr$search$capped)) {
          paste0(what, " reached its work cap before it settled (",
                 format(ald_scale_work_limit(), digits = 3), " linear ",
                 "programs times rows; options(frmtmb.ald_scale_work = ) ",
                 "raises it, and the time with it)")
        } else paste0(what, " did not settle")
      }
      if (!is.null(sr$start)) {
        idx <- c(blk[["pos"]], cs$sig, cs$q)
        start[idx] <- sr$start[idx]
        searches[[cs$resp]]$moved_from <- sr$p
        targets[[cs$resp]] <- list(cs = cs, value = sr$search$value,
                                   p_fix = p_fix, search = sr$search)
      }
      if (!is.null(local)) break
    }
    if (is.null(local) && !length(targets)) global <- TRUE
    # a higher point moves the fit there; it is the highest maximum only
    # where every search settled (a quantile model's search that did not
    # settle still returns the best point it read)
    if (length(targets)) {
      # a higher maximum elsewhere: start there, in the box (a quantile
      # at the end of the searched range comes back through its link)
      start[tpos] <- pmin(pmax(start[tpos], lower[tpos]), upper[tpos])
      hb2 <- at_bound(start)
      free2 <- setdiff(tpos, c(hb2$lo, hb2$hi))
      inside2 <- function(q) {
        all(q[free2] > lower[free2] & q[free2] < upper[free2])
      }
      run2 <- ald_local(fit, blocks, start, fn, inside2,
                        held = c(hb2$lo, hb2$hi))
      reached <- is.null(proved(run2, hb2)) && inside2(run2$par) &&
        all(vapply(targets, function(tg) {
          v2 <- ald_case_value(tg$cs, blocks[[tg$cs$resp]], run2$par,
                               tg$p_fix)$value
          isTRUE(v2 >= tg$value - tol)
        }, NA)) && isTRUE(fn(run2$par) < fn(run$par))
      if (reached) {
        run <- run2
        hb <- hb2
        global <- is.null(local)
      } else if (is.null(local)) {
        tg <- targets[[1L]]
        p_t <- searches[[tg$cs$resp]]$p
        above <- tg$value - ald_case_value(tg$cs, blocks[[tg$cs$resp]],
                                           run$par, tg$p_fix)$value
        local <- if (!is.null(tg$cs$q) && length(p_t) == 1L &&
                       min(p_t, 1 - p_t) < 0.01) {
          paste0("the likelihood is higher, ", format(above, digits = 3),
                 " above the fit, at quantile ", format(p_t, digits = 3),
                 ", toward the end of its range, where it need not have a ",
                 "maximum")
        } else {
          # a point where sigma on some rows is below the rounding of
          # their residuals (a spike) is real in exact arithmetic only, so
          # no run in doubles reaches it (heavy-tailed z, seed 3: sigma
          # about 3e-17 on the two basis rows)
          blk_t <- blocks[[tg$cs$resp]]
          st <- tg$search
          sig <- if (!is.null(st$S) && !is.null(tg$cs$dir)) {
            exp(log(st$S / sum(blk_t[["w"]])) + (st$g %||% 0) * tg$cs$dir$z)
          }
          spike <- !is.null(sig) &&
            any(sig < 64 * .Machine$double.eps * (1 + abs(blk_t[["y"]])))
          paste0("the likelihood is ", format(above, digits = 3),
                 " higher at a point the search found, ",
                 if (spike) {
                   paste0("where sigma is below the rounding of the ",
                          "residuals on some rows (a spike that ",
                          "floating-point arithmetic cannot reach)")
                 } else "but the run from it did not reach that point")
        }
      }
    }
  }
  par <- run$par
  f1 <- fn(par)
  if (!(is.finite(f1) && f1 <= f0 + 1e-12 * max(1, abs(f0)))) {
    restore()
    return(fail(paste0("the exact solution's objective is not below the ",
                       "stop's (a term the proof does not read)")))
  }
  # the highest maximum inside the box, not the likelihood's own, where a
  # bound holds a parameter or limits a search (a concave maximum inside
  # a box on sigma is the likelihood's own)
  bound_held <- length(c(hb$lo, hb$hi)) > 0L ||
    (!inherits(case, "ald_local_why") &&
       any(vapply(case$cases, function(cs) {
         !identical(cs$p_range, c(0, 1)) || !identical(cs$s_range, c(0, Inf))
       }, NA)))
  new <- opt
  new$par[] <- par
  new$objective <- f1
  if (global) {
    new$convergence <- 0L
    new$message <- paste0("the exact quantile regression solution, the ",
                          "maximum of the likelihood",
                          if (bound_held) " inside the bounds",
                          " (asym_laplace())")
  } else {
    # code 0 says the maximum is found, which only the global proof says
    new$convergence <- 1L
    new$message <- paste0("the exact quantile regression solution, a ",
                          "local maximum of the likelihood ",
                          "(asym_laplace())")
  }
  if (!global && is.null(advice)) advice <- quantile_advice
  new$ald_cert <- list(ok = TRUE, global = global, local = local,
                       nomax = nomax, advice = advice, bound = bound_held,
                       code = opt$convergence, message = opt$message,
                       gain = run$gain, margin = run$margin, gap = f0 - f1,
                       moved = max(abs(par - p0)), rounds = run$rounds,
                       search = if (length(searches) == 1L) {
                         searches[[1L]]
                       } else if (length(searches)) searches)
  obj_settle(obj, opt, new, saved)
  new
}

#' The warning of a fit proved only a local maximum, class
#' `frmtmb_cert_short`: why the proof is local, and the remedy.
#'
#' @noRd
ald_local_message <- function(fit) {
  cert <- fit$opt$ald_cert
  why <- cert$local %||% "its shape was not read"
  paste0("The ", paste(ald_family_names(fit), collapse = " and "),
         " fit is the exact quantile regression solution at the fitted ",
         "sigma and quantile, and a local maximum of the likelihood, but ",
         "it is not proved the highest: ", why, ". Such a likelihood can ",
         "have several local maxima (with a quantile model, 17 of 40 ",
         "simulated fits stopped up to 1.89 below the highest). ",
         cert$advice %||% "Fix the quantile for a quantile regression")
}

# Every row censored on one side ----------------------------------------

#' An asym_laplace() fit whose every row is censored on the same side, in
#' the form separation_check() returns (`list(message, pars, named)`),
#' or NULL. Its maximum likelihood estimate does not exist, as for a
#' gaussian response, which the limit rule of the
#' standard-error check names.
#'
#' The proof reads the data alone. A right-censored row reads
#' `P(Y > c)`, below 1 at every finite parameter value and rising to 1 as
#' mu grows, whatever sigma and the quantile are; a left-censored row the
#' same as mu falls. With every row on one side and an intercept in mu on
#' the identity link, free that way, the likelihood rises toward 1 along
#' the intercept and never reaches it. With random effects in mu the
#' same holds for the marginal (each row's probability goes to 1 for
#' every value of the effects) and for its Laplace approximation, which
#' is below 1 everywhere, since each row's log probability is concave in
#' mu (the asymmetric Laplace density is log-concave) so the data only
#' add curvature, and goes to 1 along the same path. A prior density, a
#' block that is not gaussian, a nonlinear or another link, truncation
#' or an exact row leave the fit to the usual checks, except the case of
#' ald_cens_unbounded().
#'
#' The limit rule does not reach this stop itself: the optimizer runs
#' until every probability is 1 in double precision (on data with every
#' row censored, the quantile at 3.4e-217 without the
#' group term, sigma at exp(-38.6) with it), where every direction it
#' probes is level, so it calls the parameters flat.
#'
#' @noRd
ald_cens_sep <- function(fit) {
  rs <- names(fit$spec$responses)
  if (length(rs) != 1L || !length(fit$opt$par) ||
        !identical(fit$spec$responses[[rs]]$family[["family"]],
                   "asym_laplace") ||
        isTRUE(tryCatch(fit_prior_density(fit), error = function(e) TRUE))) {
    return(NULL)
  }
  fr <- fit$frame
  key <- linpred_key(rs, "mu")
  for (bk in fr[["re_blocks"]] %||% list()) {
    keys <- vapply(bk[["components"]] %||% list(), function(cp) {
      cp[["lp_key"]] %||% ""
    }, "")
    if (!all(keys == key) ||
          !identical(bk[["covstruct_package"]] %||% "frmtmb", "frmtmb") ||
          !is.null(bk[["dist_nu"]]) || !is.null(bk[["t_share"]]) ||
          bk[["covstruct"]] %in% c("us_t", "diag_t")) {
      return(NULL)
    }
  }
  av <- fr[["aterm_values"]][[rs]]
  if (!is.null(av[["trunc_lb"]]) || !is.null(av[["trunc_ub"]])) return(NULL)
  y <- as.numeric(fr[["y"]][[rs]])
  w <- rep_len(as.numeric(av[["weights"]] %||% 1), length(y))
  w[fr[["mi_map"]][[rs]][["unread"]]] <- 0
  cens <- rep_len(av[["cens"]] %||% 0, length(y))[is.finite(y) & w > 0]
  side <- if (length(cens) && all(cens == 1)) 1 else
    if (length(cens) && all(cens == -1)) -1 else 0
  lp <- fr[["linpreds"]][[key]]
  if (side == 0) return(ald_cens_unbounded(fit, rs, y, w, av, lp))
  if (is.null(lp) || !is.null(lp[["nl_body"]]) ||
        length(lp[["mo"]] %||% list()) ||
        !identical(lp[["link"]][["name"]] %||% "", "identity") ||
        !identical(lp[["par"]], "beta") || !NCOL(lp[["X"]])) {
    return(NULL)
  }
  X <- as.matrix(lp[["X"]])
  j <- which(apply(X, 2L, function(v) all(v == v[1L]) && v[1L] > 0))
  pos <- ald_lp_pos(fit, lp, outer_par_map(fit))[j]
  box <- fit_outer_box(fit)
  np <- length(fit$opt$par)
  end <- if (side > 0) rep_len(box$upper %||% Inf, np)[pos] else
    rep_len(box$lower %||% -Inf, np)[pos]
  if (!length(j) || anyNA(pos) || !any(is.infinite(end))) return(NULL)
  nm <- outer_par_names(fit)
  msg <- paste0(
    "Every row of the asym_laplace() response is ",
    if (side > 0) "right" else "left", " censored, so ",
    if (side > 0) "a larger" else "a smaller", " intercept of mu raises ",
    "every row's probability toward 1, which no finite value reaches: ",
    "the likelihood has no maximum, and the maximum likelihood ",
    "estimates do not exist. The reported values are where the ",
    "optimizer stopped, and no parameter has a standard error. Exact ",
    "rows, or a prior on the intercept (set_prior()), give the model an ",
    "estimate")
  list(message = msg, pars = nm, named = nm)
}

#' An asym_laplace() fit without random effects whose exact rows the
#' location can pass through while every censored row lies on its
#' censored side, in the form of ald_cens_sep(), or
#' NULL.
#'
#' The proof is a construction: the location coefficients nearest the
#' stop that put mu on every exact row (the least change that does), at
#' which every right-censored row has mu above its point, every
#' left-censored one below, and every interval-censored one inside. With
#' that location held and sigma's intercept going down (sigma to 0 on
#' every row), each exact row's log density `log p(1 - p) - log sigma`
#' grows without bound and each censored row's probability goes to 1, so
#' the likelihood has no maximum. It needs no bound on a location
#' coefficient, which could hold the location off the exact rows.
#' When the
#' construction fails, nothing is claimed: the fit keeps the usual
#' checks.
#'
#' @noRd
ald_cens_unbounded <- function(fit, r, y, w, av, lp) {
  fr <- fit$frame
  if (length(fr[["re_blocks"]] %||% list()) ||
        length(fit$obj$env$random) || is.null(lp) ||
        !is.null(lp[["nl_body"]]) || length(lp[["mo"]] %||% list()) ||
        !identical(lp[["link"]][["name"]] %||% "", "identity") ||
        !identical(lp[["par"]], "beta") || !NCOL(lp[["X"]]) ||
        !is.null(av[["trunc_lb"]]) || !is.null(av[["trunc_ub"]])) {
    return(NULL)
  }
  n <- length(y)
  cens <- rep_len(av[["cens"]] %||% 0, n)
  y2 <- rep_len(as.numeric(av[["cens_y2"]] %||% NA_real_), n)
  ok <- is.finite(y) & w > 0
  E <- which(ok & cens == 0)
  C <- which(ok & cens != 0)
  if (!length(E) || !length(C)) return(NULL)
  # sigma reaches 0 on every row along a constant column of its model
  ls <- fr[["linpreds"]][[linpred_key(r, "sigma")]]
  if (is.null(ls) || !is.null(ls[["Z"]]) || !is.null(ls[["nl_body"]]) ||
        !identical(ls[["par"]], "betad") ||
        !((ls[["link"]][["name"]] %||% "") %in%
            c("log", "softplus", "squareplus"))) {
    return(NULL)
  }
  om <- outer_par_map(fit)
  Xs <- as.matrix(ls[["X"]])
  js <- which(apply(Xs, 2L, function(v) all(v == v[1L]) && v[1L] > 0))
  ps <- ald_lp_pos(fit, ls, om)[js]
  box <- fit_outer_box(fit)
  lower <- rep_len(box$lower %||% -Inf, length(fit$opt$par))
  if (!length(ps) || anyNA(ps) || !any(is.infinite(lower[ps]))) {
    return(NULL)
  }
  X <- as.matrix(lp[["X"]])
  off <- rep_len(lp[["offset"]] %||% 0, n)
  pos <- ald_lp_pos(fit, lp, om)
  # a bound on a location coefficient can keep the location off the exact
  # rows, where the likelihood has a maximum: the construction claims
  # nothing then
  upper <- rep_len(box$upper %||% Inf, length(fit$opt$par))
  if (anyNA(pos) || length(pos) != ncol(X) ||
        any(is.finite(lower[pos]) | is.finite(upper[pos]))) {
    return(NULL)
  }
  b0 <- fit$opt$par[pos]
  XE <- X[E, , drop = FALSE]
  res <- y[E] - off[E] - drop(XE %*% b0)
  db <- tryCatch(drop(crossprod(XE, solve(tcrossprod(XE), res))),
                 error = function(e) NULL)
  if (is.null(db)) return(NULL)
  b <- b0 + db
  scale <- 1 + max(abs(y[ok]), abs(y2[ok & cens == 2]), na.rm = TRUE)
  mu <- drop(X %*% b) + off
  if (max(abs(mu[E] - y[E])) > 1e-10 * scale) return(NULL)
  m <- ifelse(cens[C] == 1, mu[C] - y[C],
              ifelse(cens[C] == -1, y[C] - mu[C],
                     pmin(mu[C] - y[C], y2[C] - mu[C])))
  if (!all(is.finite(m) & m > 1e-10 * scale)) return(NULL)
  nm <- outer_par_names(fit)
  msg <- paste0(
    "The location of the asym_laplace() response can pass through ",
    if (length(E) == 1L) "its one exact row" else
      paste0("all ", length(E), " of its exact rows"),
    " while every censored row lies on its censored side, so as sigma ",
    "goes to 0 there the exact rows' density grows without bound and ",
    "every censored row's probability goes to 1: the likelihood has no ",
    "maximum, and the maximum likelihood estimates do not exist. The ",
    "reported values are where the optimizer stopped, and no parameter ",
    "has a standard error. More exact rows, or a prior on sigma ",
    "(set_prior()), give the model an estimate")
  list(message = msg, pars = nm, named = nm)
}

#' Why confint(method = "profile") gives no interval for the location of
#' an asym_laplace() response (`fams`, as ald_kink_names() writes them)
#' on a fit the refusal by name does not reach.
#'
#' @noRd
ald_profile_why <- function(fams) {
  paste0("the ", paste(fams, collapse = " and "), " log density is linear ",
         "in mu on each side of its mode, so a likelihood interval for the ",
         "location reads that working likelihood, which holds only where ",
         "the data are asymmetric Laplace, and the profile's inner fits stop ",
         "on its kinks. For intervals use ",
         paste(ald_se_routes, collapse = "; or "))
}

#' The warning of a profile interval whose inner fits met the kinks of an
#' asym_laplace() location: `said`, TMB's warnings, named by parameter.
#'
#' @noRd
ald_profile_kink_message <- function(kn, said) {
  paste0("The profile of ", paste(unique(names(said)), collapse = ", "),
         " re-optimizes the location of the ",
         paste(unique(kn), collapse = " and "), " response, whose log ",
         "density has kinks, so its inner fits can stop short of the ",
         "profile (TMB said: ", paste(unique(unname(said)), collapse = "; "),
         "). The interval is approximate, and an end the profile could not ",
         "read is NA")
}
