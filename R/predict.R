# Prediction, fitted values, residuals, and simulation.
#
# Every linear predictor's Z spans the full b vector, so Z column indices
# equal b indices; |ID|-merged blocks need no special casing on the
# in-sample path. For newdata, each block contribution is rebuilt from the
# block's components (one component per contributing linear predictor).

#' Memoized joint covariance of all estimated parameters (fixed + random),
#' with row/col component names. Cached in `fit$cache`. On a fit with a
#' latent residual it is held sparse (jcs_joint_cov()); where that route does
#' not apply, `dense = FALSE` returns `NULL` instead of forming it dense. A
#' REML fit on a whitened design above joint_root_limit() is held sparse
#' too (jcs_white_wanted()), and so is a fit with a centered random slope
#' that keeps no dense factor or whose outer covariance was repaired
#' (jcs_center_wanted()).
#'
#' @noRd
get_joint_cov <- function(fit, dense = TRUE) {
  cache <- fit$cache
  if (!is.null(cache$Vjoint)) return(cache$Vjoint)
  if (length(frame_latres(fit$frame)) || jcs_white_wanted(fit) ||
        jcs_center_wanted(fit)) {
    # a latent per row makes V (n + p)^2 dense; held sparse, a reader pays
    # for the block it reads (R/joint-sparse.R)
    sp <- jcs_joint_cov(fit)
    if (!is.null(sp)) {
      # a centered fit is held here, not on the dense route below, and
      # its exact alias of group terms is a lost direction all the same
      sp$null <- joint_null_add(sp$null, tryCatch(
        re_alias_null(fit), error = keep_missing(NULL)))
      cache$Vjoint <- sp
      return(cache$Vjoint)
    }
  }
  if (length(frame_latres(fit$frame))) {
    if (!dense) return(NULL)
    m <- fit$frame[["n_obs"]]
    lim <- getOption("frmtmb.latres_dense_rows", 20000L)
    if (m > lim) {
      frm_stop("This standard error reads the whole joint covariance of a ",
               "latent residual as a dense matrix, about ",
               format(16 * m^2 / 1e9, digits = 2), " GB at ", m, " rows. ",
               "options(frmtmb.latres_dense_rows = ) moves the limit of ",
               lim, " rows; frm_linpred(), fitted() on new rows, emmeans() ",
               "and predict() do not read it", call. = FALSE,
               class = "frmtmb_latres_dense")
    }
  }
  Q <- joint_precision(fit)
  # a centered fit is here with a dense factor, or where the sparse route
  # in its centered coordinates failed; a reader that then inverts the
  # mapped precision is measured (joint_reader_check())
  if (!is.null(Q)) joint_reader_check(fit, sdr_joint_of(fit), Q)
  null <- NULL
  flat <- NULL
  units <- NULL
  lost_pos <- integer(0)
  lost_why <- character(0)
  limit_range <- NULL
  root <- NULL
  Vrest <- NULL
  rep <- NULL
  if (is.null(Q)) {
    # a parameter without a standard error is NaN in cov.fixed, which a
    # product would spread to every prediction; the finite covariance
    # sdr_rescue() keeps gives the right variance to a prediction that
    # does not move along the lost directions, and `null` spans them so
    # that one that does gets NaN instead (jc_nonest())
    sdr <- sdr_of(fit)
    V <- sdr$cov_fixed_prop %||% sdr$cov.fixed
    rn <- rownames(sdr$cov.fixed)
    null <- sdr$se_null
    flat <- sdr$se_null_flat
    if (!is.null(null)) units <- fit$par_units
    lost_pos <- match(names(sdr$se_lost), outer_par_names(fit))
    lost_why <- se_lost_why(fit, sdr)
    limit_range <- se_limit_ranges_of(fit, sdr)
    root <- sdr$cov_fixed_root
  } else {
    rep <- joint_cov_repair(fit, Q, sdr_of(fit))
    if (!is.null(rep)) {
      V <- rep$V
      null <- rep$null
      flat <- rep$flat
      units <- rep$units
      lost_pos <- rep$lost_pos
      lost_why <- rep$lost_why
      limit_range <- rep$limit_range
      root <- rep$root
      Vrest <- rep$Vrest
    } else {
      # same degradation vcov() uses: a singular joint precision gives
      # NaN standard errors and one warning naming diagnose(), not a raw
      # LAPACK message from deep inside predict()
      jw <- joint_cov_inverse(fit, Q)
      V <- as.matrix(jw$V)
      root <- jw$root
      sdr <- sdr_of(fit)
      f <- setdiff(seq_len(nrow(Q)), fit$obj$env$random)
      # the lost parameters, so that a prediction that reads one where
      # this inverse is not finite says why: a REML fit that stopped
      # with every outer parameter lost gave fitted() NaN in 900 of 900
      # entries with no warning
      if (length(f) == length(outer_par_names(fit))) {
        lost_pos <- f[match(names(sdr$se_lost), outer_par_names(fit))]
        lost_why <- se_lost_why(fit, sdr)
      }
      Vf <- sdr$cov_fixed_prop
      if (!is.null(Vf)) {
        # The check changed the outer covariance and joint_cov_repair()
        # could not carry the change into the inner block, so this
        # inverse still holds the Hessian the check replaced. The outer
        # block is the check's; every inner row has no standard error
        # (reason "repair"), where it gave sdreport()'s values under a
        # warning that promised the check's
        r <- fit$obj$env$random
        V[r, ] <- NaN
        V[, r] <- NaN
        if (length(f) == NROW(Vf)) {
          V[f, f] <- Vf
        } else {
          V[f, ] <- NaN
          V[, f] <- NaN
        }
        root <- NULL
        lost_why <- c(if (length(lost_why) == length(lost_pos)) lost_why else
          rep(NA_character_, length(lost_pos)), rep("repair", length(r)))
        lost_pos <- c(lost_pos, r)
        # `repaired` below then says this is the check's covariance and not
        # the joint precision's inverse, which joint_cov_held() serves to
        # vcov() and summary(); the repair itself failed
        rep <- list(repair_failed = TRUE)
      }
    }
    rn <- rownames(Q)
  }
  # an exact alias of group terms is a lost direction whatever the SE
  # check found on this fit (re_alias_null())
  al <- if (!is.null(Q)) {
    tryCatch(re_alias_null(fit), error = keep_missing(NULL))
  }
  null <- joint_null_add(null, al)
  # the reasons beside the positions, which the prediction warning reads
  # (se_pred_warn())
  lost_why <- if (length(lost_why) == length(lost_pos)) {
    lost_why[!is.na(lost_pos)]
  }
  cache$Vjoint <- list(V = V, names = rn, null = null, flat = flat,
                       units = units, lost_pos = lost_pos[!is.na(lost_pos)],
                       root = root, Vrest = Vrest, lost_why = lost_why,
                       limit_range = limit_range,
                       repaired = !is.null(rep))
  cache$Vjoint
}

#' A lost direction of the outer parameters, moved so that it holds an exact
#' `gp()`'s field and not its z.
#'
#' A lost `sdgp` says the data do not fix the scale, while the field they fit
#' stays where it is, so a prediction through the field does not move along
#' the direction. Holding z instead read every such row as lost: 60 of 60
#' standard errors NaN on a bernoulli fit with its sdgp at zero, finite on a
#' centered field. So z moves by `-u dtheta`, with `sd L u = d f / d theta`.
#'
#' @noRd
gp_null_at_field <- function(fit, null, r, f) {
  bks <- Filter(function(bk) identical(bk[["covstruct"]], "gp"),
                fit$frame[["re_blocks"]] %||% list())
  if (!length(bks)) return(null)
  onames <- names(fit$obj$par)
  th_f <- f[onames == "theta"]
  if (length(th_f) != length(fit$estimates[["theta"]])) return(null)
  rn <- names(fit$obj$env$par)[r]
  b_r <- r[rn == "b"]
  for (bk in bks) {
    th <- fit$estimates[["theta"]][bk[["theta_idx"]]]
    u <- gp_field_dtheta(fit$estimates[["b"]][bk[["b_idx"]]], th, bk)
    null[b_r[bk[["b_idx"]]], ] <-
      -u %*% null[th_f[bk[["theta_idx"]]], , drop = FALSE]
  }
  null
}

#' The joint covariance of a fit with random effects whose outer Hessian
#' lost standard errors or was repaired otherwise (sdr_rescue()), or
#' `NULL` when the check kept sdreport()'s own inverse.
#'
#' The joint precision `Q` that sdreport() returns is built so that its
#' inverse carries the inverse outer Hessian `H^-1` as the covariance of
#' the outer parameters, and propagates it into the random effects:
#'
#'     V = [Qrr^-1 + J Vf J'   J Vf]      J = -Qrr^-1 Qrf,  Vf = H^-1
#'         [Vf J'              Vf  ]
#'
#' When a parameter's standard error is lost, `H` is singular or
#' indefinite along it, so `Q` is too, and `solve(Q)` is not a
#' covariance. On `y ~ fac + s(x, by = fac) + gp(x)` with both smoothing
#' sds run to zero it gave grid rows coefficient variances down to
#' -0.10 (OpenBLAS, n = 120, seed 14), and frm_linpred(se.fit = TRUE) a
#' standard error of 0.00076, the kriging part alone, on a row whose
#' standard error is at least 0.064 (n = 100, seed 21).
#' The formula above with `Vf` the covariance
#' the rescue keeps, the pseudo-inverse over the directions the data
#' determine and zero along the lost ones, is the same covariance the
#' no-random-effect branch uses: the random block is the inner one plus
#' the propagated part along the determined directions. That is
#' conditional on the lost DIRECTIONS. When each lost parameter is a
#' direction of its own it is the covariance with them held at their
#' estimates, as mgcv reports a smooth at a fitted smoothing parameter;
#' when one lost direction mixes several parameters, a combination
#' orthogonal to it keeps its variance (a gr(g, by = f) slope effect:
#' 7.1e-4 here, 1.7e-6 with both sds held; prediction standard errors
#' within 0.4 percent). `Qrr` and
#' `Qrf` are the inner Hessian's blocks and do not depend on `H`. A
#' prediction that loads a lost parameter directly moves along `null`
#' and gets NaN (jc_nonest()).
#'
#' @noRd
joint_cov_repair <- function(fit, Q, sdr) {
  Vf <- sdr$cov_fixed_prop
  # with nothing lost the repaired covariance still differs from the
  # inverse of the outer Hessian when a span was re-measured
  # (se_span_remeasure()): a degree-7 polynomial with (1 | g) in optimizer
  # units gave a prediction SE of 0 from solve(Q)
  if (is.null(Vf)) return(NULL)
  p <- nrow(Q)
  r <- fit$obj$env$random
  f <- setdiff(seq_len(p), r)
  if (!length(r) || length(f) != nrow(Vf) ||
        length(f) != length(outer_par_names(fit))) {
    return(NULL)
  }
  wi <- joint_cov_white_inner(fit, sdr, r, f)
  if (!is.null(wi$Wrr)) {
    Wrr <- wi$Wrr
    J <- wi$J
  } else {
    Qrr <- Q[r, r, drop = FALSE]
    Wrr <- tryCatch(as.matrix(Matrix::solve(Qrr)), error = function(e) NULL)
    if (is.null(Wrr) || !all(is.finite(Wrr))) return(NULL)
    J <- -Wrr %*% as.matrix(Q[r, f, drop = FALSE])
  }
  # through the factor where there is one (se_reparam_cov()): J Vf J'
  # with Vf whole loses every digit of a group effect's variance on an
  # ill-conditioned design, as a prediction would
  Lf <- sdr$cov_fixed_root
  if (!is.null(Lf) && nrow(Lf) != length(f)) Lf <- NULL
  # the curvature the objective measures along a lost direction, which
  # the held covariance leaves out (joint_cov_marginal())
  mg <- joint_cov_marginal(fit, sdr, Vf, Lf)
  Vf <- mg$Vf
  Lf <- mg$Lf
  JL <- if (!is.null(Lf)) J %*% Lf
  JV <- if (is.null(Lf)) J %*% Vf else tcrossprod(JL, Lf)
  V <- matrix(0, p, p, dimnames = list(rownames(Q), rownames(Q)))
  V[r, r] <- Wrr + if (is.null(Lf)) tcrossprod(JV, J) else tcrossprod(JL)
  V[r, f] <- JV
  V[f, r] <- t(JV)
  V[f, f] <- Vf
  jb <- which(rownames(Q) == "beta")
  meta <- joint_cov_repair_meta(fit, sdr, p, r, f,
                                Jb = J[match(jb, r), , drop = FALSE], jb = jb,
                                J = J)
  # the factor of the covariance (se_reparam_cov()) carried into the
  # group effects as the propagated part is: V = Vrest + root root'
  root <- NULL
  Vrest <- NULL
  if (!is.null(wi$K)) {
    # the whole covariance as a factor (joint_cov_white_inner()); `Vf`
    # through its own factor, or its eigenvectors where it has none
    if (is.null(Lf)) {
      e <- eigen((Vf + t(Vf)) / 2, symmetric = TRUE)
      Lf <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(f))
    }
    root <- matrix(0, p, length(r) + ncol(Lf),
                   dimnames = list(rownames(Q), NULL))
    root[r, seq_along(r)] <- wi$K
    root[r, length(r) + seq_len(ncol(Lf))] <- J %*% Lf
    root[f, length(r) + seq_len(ncol(Lf))] <- Lf
  } else if (!is.null(Lf)) {
    root <- matrix(0, p, ncol(Lf), dimnames = list(rownames(Q), NULL))
    root[f, ] <- Lf
    root[r, ] <- JL
    Vrest <- matrix(0, p, p, dimnames = dimnames(V))
    Vrest[r, r] <- Wrr
  }
  lost_pos <- meta$lost_pos
  lost_why <- meta$lost_why
  if (length(wi$too_big)) {
    # Above joint_root_limit() the sparse route in the whitened
    # coordinates (jcs_joint_cov()) did not factor, and the natural
    # inverse gave a REML fit's coefficients standard errors of exactly 0
    # (4510 joint parameters, degree 7, sd lost, seed 2) or 7 percent
    # high (seed 3), with no warning.
    # Their rows are NaN, lost for "size" (se_pred_warn()).
    jb <- wi$too_big
    V[jb, ] <- NaN
    V[, jb] <- NaN
    root <- NULL
    Vrest <- NULL
    lost_pos <- c(lost_pos, jb)
    lost_why <- c(if (length(lost_why) == length(meta$lost_pos)) {
      lost_why
    } else rep(NA_character_, length(meta$lost_pos)),
    rep("size", length(jb)))
  }
  list(V = V, null = meta$null, flat = meta$flat, units = meta$units,
       root = root, Vrest = Vrest, lost_pos = lost_pos,
       lost_why = lost_why, limit_range = meta$limit_range)
}

#' The most joint parameters for which a REML fit on a whitened design
#' forms its covariance as a dense factor (sdr_unwhiten(),
#' joint_cov_white_inner()); above it the covariance is read by sparse
#' solves in the whitened coordinates (jcs_joint_cov()):
#' `options(frmtmb.joint_root_max = )`, default `joint_root_max`.
#'
#' @noRd
joint_root_limit <- function() {
  v <- getOption("frmtmb.joint_root_max", joint_root_max)
  if (!is.numeric(v) || length(v) != 1L || is.na(v)) joint_root_max else v
}

#' joint_cov_repair()'s `Qrr^-1` and `J = -Qrr^-1 Qrf` taken in the
#' coordinates of beta_whitener(), or NULL where the fit has none.
#'
#' Under REML `beta` is inner, and in natural coordinates its block of
#' `Qrr` carries the design's condition number squared. On a raw
#' polynomial with `(1 | g)` whose sd ran to 0 (lost, so the repair runs)
#' `Qrr` had a condition number of 1e16 and an eigenvalue below 0 in
#' double precision at degree 6, and fitted(re_formula = NA) read
#' standard errors up to 1.1e-4 off the exact ones at degree 6 and 3.2
#' percent off at degree 7, with no warning, where vcov() of the same fit
#' was within 1e-9. With
#' `beta = T gamma` on the inner positions, `Qrr = Wr^-T Qg_rr Wr^-1`, so
#' `Qrr^-1 = Wr Qg_rr^-1 Wr'` and `J = Wr Jg`; `Qg` is the precision
#' sdr_unwhiten() was handed. `K = Wr Lg`, with `Qg_rr^-1 = Lg Lg'`, is
#' returned as the factor joint_cov_repair() keeps: within 2e-9 at
#' degree 7.
#'
#' @noRd
joint_cov_white_inner <- function(fit, sdr, r, f) {
  bw <- fit$beta_whiten
  Qg <- sdr$joint_precision_white
  if (is.null(bw) || is.null(Qg) || nrow(Qg) != length(r) + length(f)) {
    return(NULL)
  }
  jb <- which(rownames(Qg) == "beta")
  ib <- match(jb, r)
  if (length(jb) != length(fit$frame[["par_template"]][["beta"]]) ||
        anyNA(ib)) {
    return(NULL)
  }
  # the factor is dense over the inner positions, as sdr_unwhiten()'s is;
  # where the sparse route was asked for, it failed to factor the same
  # block, and the natural-coordinate inverse is no answer either
  # (joint_cov_repair())
  if (jcs_white_wanted(fit)) return(list(too_big = jb))
  Qgr <- Matrix::forceSymmetric(methods::as(Qg[r, r, drop = FALSE],
                                            "CsparseMatrix"))
  ch <- tryCatch(suppressWarnings(Matrix::Cholesky(Qgr, perm = TRUE,
                                                   LDL = FALSE)),
                 error = function(e) NULL)
  if (is.null(ch)) return(NULL)
  nr <- length(r)
  I <- Matrix::Diagonal(nr)
  # Qg_rr = P' L L' P, so Qg_rr^-1 = Lg Lg' with Lg = P' L^-T
  Lg <- tryCatch(as.matrix(Matrix::solve(ch, Matrix::solve(ch, I,
                                                           system = "Lt"),
                                         system = "Pt")),
                 error = function(e) NULL)
  Wg <- tryCatch(as.matrix(Matrix::solve(ch, I)), error = function(e) NULL)
  Jg <- tryCatch(-as.matrix(Matrix::solve(ch, as.matrix(Qg[r, f, drop = FALSE]))),
                 error = function(e) NULL)
  if (is.null(Lg) || is.null(Wg) || is.null(Jg) ||
        !all(is.finite(Lg)) || !all(is.finite(Wg)) || !all(is.finite(Jg))) {
    return(NULL)
  }
  # `T` acts on the beta rows alone (beta = T gamma)
  for (blk in bw[["blocks"]]) {
    k <- ib[blk[["idx"]]]
    Tb <- blk[["T"]]
    Lg[k, ] <- Tb %*% Lg[k, , drop = FALSE]
    Jg[k, ] <- Tb %*% Jg[k, , drop = FALSE]
    Wg[k, ] <- Tb %*% Wg[k, , drop = FALSE]
    Wg[, k] <- Wg[, k, drop = FALSE] %*% t(Tb)
  }
  # `Qrr^-1` is kept as its factor `K`: formed whole in natural
  # coordinates, a prediction's `a' Qrr^-1 a` cancels the digits the
  # whitener kept (at degree 7, 3.8e-3 off)
  list(Wrr = Wg, J = Jg, K = Lg)
}

#' What joint_cov_repair() carries beside `V`, at joint positions: the lost
#' directions, the flat subspace's scaling, the optimizer's units and the
#' lost parameters. The sparse route (jcs_joint_cov()) reads the same.
#'
#' Under REML or `profile = TRUE` the coefficients are inner, and a lost
#' direction of the outer parameters moves their mode by `J = -Qrr^-1 Qrf`:
#' `Jb`, the rows of `J` at the coefficients' joint positions `jb`, in
#' natural coordinates, lifts it there (joint_cov_lift()). `J` whole, over
#' every inner position `r`, lifts an alias of group terms into the group
#' effects (joint_cov_lift_alias()).
#'
#' @noRd
joint_cov_repair_meta <- function(fit, sdr, p, r, f, Jb = NULL,
                                  jb = integer(0), J = NULL) {
  null <- NULL
  if (NCOL(sdr$se_null)) {
    null <- matrix(0, p, NCOL(sdr$se_null))
    null[f, ] <- sdr$se_null
    null <- gp_null_at_field(fit, null, r, f)
    # which columns are a limit's (se_null_drop_held(), jc_nonest())
    lim <- attr(sdr$se_null, "limit")
    if (length(lim) == NCOL(null)) attr(null, "limit") <- lim
    # and which are a run-off's that decays (sdr_runoff_lost())
    ro <- attr(sdr$se_null, "runoff")
    if (length(ro) == NCOL(null)) attr(null, "runoff") <- ro
  }
  units <- rep(1, p)
  units[f] <- fit$par_units %||% 1
  # the flat subspace's scaling, moved to the joint positions as `null`
  flat <- sdr$se_null_flat
  if (!is.null(flat)) {
    sc <- rep(NA_real_, p)
    sc[f] <- flat$scale
    flat$scale <- sc
    if (length(flat$dscale)) {
      ds <- rep(NA_real_, p)
      ds[f] <- flat$dscale
      flat$dscale <- ds
    }
  }
  lift <- joint_cov_lift(fit, sdr, null, flat, units, Jb, jb)
  lift <- joint_cov_lift_alias(fit, sdr, lift, J, r)
  null <- lift$null
  flat <- lift$flat
  units <- lift$units
  list(null = null, flat = flat, units = units,
       lost_pos = f[match(names(sdr$se_lost), outer_par_names(fit))],
       lost_why = se_lost_why(fit, sdr),
       limit_range = jc_limit_range_at(se_limit_ranges_of(fit, sdr), f))
}

#' The lost directions of a REML or `profile = TRUE` fit lifted into the
#' coefficients: `null[jb, ] = Jb null[f, ]`, the move of the
#' coefficients' mode along each direction, so that a coefficient, or a
#' prediction, that the direction moves is asked about it (jc_nonest()).
#' Held at the outer positions alone, the direction left every
#' coefficient its conditional variance: on a cumulative REML fit of
#' x..x^7 with `(1 | g)` whose first threshold was lost, summary() and
#' vcov() gave x1 a standard error of 3256 where the marginal one is
#' 134940, 6 to 41 times too small, with no warning.
#' The coefficients are measured in the unit-diagonal metric
#' of the joint precision, as the outer parameters are in that of their
#' Hessian. The group effects keep their rows: they are held at their
#' modes, as on an ML fit, except along an alias of group terms
#' (joint_cov_lift_alias()). `list(null, flat, units)`, unchanged where
#' there is nothing to lift.
#'
#' @noRd
joint_cov_lift <- function(fit, sdr, null, flat, units, Jb, jb) {
  keep <- list(null = null, flat = flat, units = units)
  if (!needs_jp(fit) || !NCOL(null) || !length(jb) || is.null(Jb) ||
        nrow(Jb) != length(jb) || !all(is.finite(Jb))) {
    return(keep)
  }
  N <- Jb %*% sdr$se_null
  # a variance component at its boundary is held there, as the boundary
  # message says and as an ML fit holds it, with the coefficients
  # conditional on it: lifted, a correlation at +1 took every
  # coefficient of a gaussian `(1 + x1 | g)` fit, whose ML fit keeps them
  bnd <- se_null_boundary(fit, sdr)
  if (length(bnd) == NCOL(N)) N[, bnd] <- 0
  if (!any(N != 0)) return(keep)
  Qn <- sdr$jointPrecision
  sb <- sqrt(abs(as.numeric(Matrix::diag(Qn))[jb]))
  if (length(sb) != length(jb) || !all(is.finite(sb) & sb > 0)) {
    return(keep)
  }
  null[jb, ] <- N
  units[jb] <- 1 / sb
  if (!is.null(flat)) {
    flat$scale[jb] <- sb
    if (length(flat$dscale)) flat$dscale[jb] <- sb
  }
  list(null = null, flat = flat, units = units)
}

#' The lost directions along which the group effects' modes move and no
#' fitted linear predictor does, lifted into the group effects: an alias
#' of group terms. With `(1 | g) + (1 | g2)` and g2 a relabeled g, only
#' `sd_g^2 + sd_g2^2` is identified; along the lost split each level's
#' `b_g` moved by 0.19 to 0.43 per unit and `b_g + b_g2` by at most
#' 1.4e-14 (eight seeds, ML and REML). Held at their modes, as
#' joint_cov_lift() holds the group effects, a prediction through
#' `(1 | g)` alone kept a finite standard error of 0.29 to 0.40 for a
#' split the data do not identify. Lifted, it reads NaN with the
#' warning, and a prediction through both terms keeps its standard
#' error. A direction that moves a fitted predictor is the likelihood's
#' own lost direction, and its group effects stay held. `lift` is
#' joint_cov_lift()'s result; `J` the move of every inner position `r`.
#'
#' @noRd
joint_cov_lift_alias <- function(fit, sdr, lift, J, r) {
  null <- lift$null
  U <- sdr$se_null
  pn <- names(fit$obj$env$par)
  f <- setdiff(seq_along(pn), r)
  if (!NCOL(null) || is.null(J) || nrow(J) != length(r) ||
        NROW(U) != length(f) || ncol(J) != length(f) || !all(is.finite(J)) ||
        isTRUE(fit$frame[["has_expand"]])) {
    return(lift)
  }
  ib <- which(pn[r] == "b")
  if (!length(ib)) return(lift)
  # the move of every joint position along each lost direction: the outer
  # ones by the direction itself, the inner ones by their modes
  M <- matrix(0, length(pn), NCOL(U))
  M[f, ] <- U
  M[r, ] <- J %*% U
  bnd <- se_null_boundary(fit, sdr)
  if (length(bnd) == NCOL(M)) M[, bnd] <- 0
  alias <- vapply(seq_len(NCOL(M)), function(k) {
    joint_move_aliases(fit, M[, k])
  }, NA)
  if (!any(alias)) return(lift)
  Mb <- M[r[ib], , drop = FALSE]
  # an ML fit keeps its joint precision apart from the sdreport
  Qn <- joint_precision(fit)
  sb <- if (!is.null(Qn)) sqrt(abs(as.numeric(Matrix::diag(Qn))[r[ib]]))
  if (length(sb) != length(ib) || !all(is.finite(sb) & sb > 0)) {
    return(lift)
  }
  for (k in which(alias)) {
    # a gp() field's rows are its own (gp_null_at_field())
    free <- null[r[ib], k] == 0
    null[r[ib][free], k] <- Mb[free, k]
  }
  lift$null <- null
  # a flat subspace reads only the rows it has a scale for (jc_nonest());
  # the units of the other columns' cosines stay as they were
  if (!is.null(lift$flat)) lift$flat$scale[r[ib]] <- sb
  lift
}

#' Whether a move `m` of every joint position (in `names(fit$obj$env$par)`
#' order) moves the group effects and no fitted linear predictor, read
#' on the fit's own designs: `max |X m_par + Z m_b| <= sqrt(eps) max
#' |m_b|`. Along an alias of group terms the measured ratio is below
#' 1e-13; FALSE where the positions do not line up with the template.
#'
#' @noRd
joint_move_aliases <- function(fit, m) {
  pn <- names(fit$obj$env$par)
  est <- fit$estimates
  # component `cp`'s move at the template's positions
  comp_move <- function(cp) {
    pos <- which(pn == cp)
    v <- numeric(length(est[[cp]]))
    idx <- seq_along(v)
    if (identical(cp, "betad") && length(fit$frame[["betad_fixed_idx"]])) {
      idx <- setdiff(idx, fit$frame[["betad_fixed_idx"]])
    }
    if (length(idx) != length(pos)) return(NULL)
    v[idx] <- m[pos]
    v
  }
  mb <- comp_move("b")
  if (is.null(mb) || !any(mb != 0) || !all(is.finite(m))) return(FALSE)
  me <- 0
  # a re_formula view masks columns of Z (re_view())
  for (lp in fit$frame[["linpreds_fit"]] %||% fit$frame[["linpreds"]]) {
    e <- 0
    if (!is.null(lp[["Z"]])) e <- lp_Z(fit, lp) %*% mb
    if (!is.null(lp[["X"]]) && ncol(lp[["X"]]) && !is.null(lp[["par"]])) {
      mp <- comp_move(lp[["par"]])
      if (is.null(mp)) return(FALSE)
      e <- e + patch_mo_cols(fit, lp, lp[["X"]]) %*% mp[lp[["idx"]]]
    }
    me <- max(me, abs(as.numeric(e)))
  }
  me <= sqrt(.Machine$double.eps) * max(abs(mb))
}

#' The directions of an exact alias of group terms, read off the design,
#' as columns over the joint positions for `jc$null` (jc_nonest()), or
#' NULL. Two blocks alias when they share columns of the design, level for
#' level, as `(1 | g)` and `(1 | g2)` are with g2 a relabeled g, or
#' `(1 | g2)` and the intercept of `(1 + x | g)`: the likelihood then
#' reads `G_a + G_b` only, at every parameter value, so the split between
#' them is never identified. The SE check finds the split from the Hessian on some
#' fits and not on others: of eight seeds of that design, three passed
#' its first tier with the split's curvature at 6.4e-7 to 2.7e-6 and a
#' prediction through `(1 | g)` alone read a finite standard error of
#' 0.57 to 1231 with no warning. A direction here changes `theta` within
#' the two blocks so that `G_a + G_b` does not move (re_alias_dirs()),
#' and moves one block's effects by exactly what the other's lose, so no
#' fitted predictor moves. A near alias (one row of another level) has
#' other columns and is not read. The names of the aliased terms go to
#' `fit$cache$re_alias_terms` for the prediction warning.
#'
#' @noRd
re_alias_null <- function(fit) {
  pn <- names(fit$obj$env$par)
  thpos <- setdiff(which(pn == "theta"), fit$obj$env$random)
  bpos <- which(pn == "b")
  if (length(thpos) != length(fit$estimates[["theta"]]) ||
        length(bpos) != length(fit$estimates[["b"]])) {
    return(NULL)
  }
  out <- NULL
  terms <- character(0)
  for (pr in re_alias_pairs(fit)) {
    keep <- colSums(pr$B != 0) > 0
    if (!any(keep)) next
    M <- matrix(0, length(pn), sum(keep))
    M[thpos, ] <- pr$U[, keep]
    M[bpos[pr$ba], ] <- pr$B[, keep]
    M[bpos[pr$bb], ] <- -pr$B[, keep]
    out <- cbind(out, M)
    terms <- c(terms, pr$term)
  }
  if (is.null(out)) return(NULL)
  if (is.environment(fit$cache)) fit$cache$re_alias_terms <- terms
  out
}

#' The alias null of group terms (re_alias_null()) in the outer
#' parameters (outer_par_map()), one column per direction, or NULL: the
#' `theta` part alone, which is all the SE check reads
#' (se_lost_undetermined()). The keys prove the likelihood reads only
#' `G_a + G_b`, so a direction here is exactly flat.
#'
#' @noRd
re_alias_outer <- function(fit) {
  pairs <- re_alias_pairs(fit)
  if (!length(pairs)) return(NULL)
  om <- outer_par_map(fit)
  thr <- which(om$comp == "theta")
  if (length(thr) != length(fit$estimates[["theta"]])) return(NULL)
  U <- do.call(cbind, lapply(pairs, `[[`, "U"))
  out <- matrix(0, length(om$names), ncol(U),
                dimnames = list(om$names, NULL))
  out[thr, ] <- U
  out
}

#' The pairs of group terms whose blocks share columns of the design
#' (re_alias_null()): list of `list(U, B, ba, bb, term)`, `U` the alias
#' directions over all of `theta` and `B` the moves of the shared effects
#' `ba` along them, which the effects `bb` lose (re_alias_dirs()), and
#' `term` the two terms for the message; empty when there is none.
#'
#' A block has a key only where its levels are independent gaussians
#' with the covariance its structure's `vcov` gives, so that two blocks
#' on the same columns enter the likelihood through `G_a + G_b` alone:
#' frmtmb's own structures other than the smooth, gp, hsgp and latres
#' terms and those whose levels a fixed matrix couples. A Student-t
#' block (`gr(g, dist = "student")`, its `us_t` and `diag_t`, a shared
#' `t_share` scale) has no key: a sum of a t latent and a gaussian one
#' is not the gaussian of the summed covariance, and along the curve
#' `G_a + G_b` fixed the objective of `(1 | gr(g, dist = "student")) +
#' (1 | g2)`, g2 a relabeled g, moved 0.153 and 0.031 on two seeds.
#' Nor has another package's structure: its density is its own, and its
#' `vcov` need not determine it. Read once per fit.
#'
#' @noRd
re_alias_pairs <- function(fit) {
  cache <- fit$cache
  if (!is.environment(cache)) return(re_alias_pairs0(fit))
  if (is.null(cache$re_alias_pairs)) {
    cache$re_alias_pairs <- re_alias_pairs0(fit)
  }
  cache$re_alias_pairs
}

#' @noRd
re_alias_pairs0 <- function(fit) {
  blocks <- fit$frame[["re_blocks_fit"]] %||% fit$frame[["re_blocks"]]
  lps <- fit$frame[["linpreds_fit"]] %||% fit$frame[["linpreds"]]
  th <- fit$estimates[["theta"]]
  if (length(blocks) < 2L || !length(th) ||
        isTRUE(fit$frame[["has_expand"]])) {
    return(list())
  }
  # a prior on a block's covariance curves the objective along the split,
  # which then has a maximum and a standard error
  ent <- tryCatch(fit_prior_entries(fit), error = keep_missing(NULL))
  if (is.null(ent)) return(list())
  pth <- unlist(lapply(Filter(function(e) {
    identical(e[["comp"]], "theta") && !prior_entry_constant(e)
  }, ent), `[[`, "idx"))
  # each column of a block by its sum over the rows with weights that tell
  # rows apart, which equal columns share to the bit; a string of every
  # value took 9 percent of a fit on 1e5 rows. A match is read again below
  # on the values
  keys <- lapply(blocks, function(bk) {
    if (bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres",
                                 "us_t", "diag_t") ||
          is_student_block(bk) || !is.null(bk[["t_share"]]) ||
          !identical(bk[["covstruct_package"]] %||% "frmtmb", "frmtmb") ||
          cs_levels_coupled(bk) || any(bk[["theta_idx"]] %in% pth) ||
          !identical(bk[["b_idx"]], bk[["c_idx"]])) {
      return(NULL)
    }
    D <- bk[["dim"]]
    nlev <- length(bk[["c_idx"]]) %/% D
    comp_lp <- character(D)
    for (cp in bk[["components"]]) {
      comp_lp[cp[["offset"]] + seq_len(cp[["dim"]])] <- cp[["lp_key"]]
    }
    if (any(!nzchar(comp_lp))) return(NULL)
    Zs <- lapply(seq_len(D), function(cc) {
      Z <- lps[[comp_lp[cc]]][["Z"]]
      if (is.null(Z)) return(NULL)
      cols <- bk[["c_idx"]][cc + (seq_len(nlev) - 1L) * D]
      methods::as(Z[, cols, drop = FALSE], "CsparseMatrix")
    })
    if (any(vapply(Zs, is.null, NA))) return(NULL)
    K <- vapply(Zs, function(Z) {
      as.numeric(Matrix::crossprod(Z, sin(seq_len(nrow(Z)))))
    }, numeric(nlev))
    list(K = matrix(K, nlev, D), Z = Zs, lp = comp_lp)
  })
  same_cols <- function(A, B) {
    identical(A@p, B@p) && identical(A@i, B@i) && identical(A@x, B@x)
  }
  out <- list()
  for (a in seq_along(blocks)) {
    for (b in seq_along(blocks)) {
      if (b <= a) next
      qa <- keys[[a]]
      qb <- keys[[b]]
      Ka <- qa$K
      Kb <- qb$K
      if (is.null(Ka) || is.null(Kb) || nrow(Ka) != nrow(Kb)) next
      # the levels, matched on one shared column whose levels all differ
      lv <- NULL
      cc <- expand.grid(a = seq_len(ncol(Ka)), b = seq_len(ncol(Kb)))
      for (k in seq_len(nrow(cc))) {
        m <- match(Ka[, cc$a[k]], Kb[, cc$b[k]])
        if (!anyNA(m) && !anyDuplicated(m)) {
          lv <- m
          break
        }
      }
      if (is.null(lv)) next
      # each component of b as a component of a, or NA
      cm <- vapply(seq_len(ncol(Kb)), function(c2) {
        hit <- which(vapply(seq_len(ncol(Ka)), function(cc) {
          qa$lp[cc] == qb$lp[c2] && identical(Ka[, cc], Kb[lv, c2]) &&
            same_cols(qa$Z[[cc]], qb$Z[[c2]][, lv, drop = FALSE])
        }, NA))
        if (length(hit)) hit[1L] else NA_integer_
      }, 0L)
      on <- which(!is.na(cm))
      if (!length(on) || anyDuplicated(cm[on])) next
      # each block's effects, components by levels, b's levels in a's order
      ba <- matrix(blocks[[a]][["b_idx"]], ncol(Ka))
      bb <- matrix(blocks[[b]][["b_idx"]], ncol(Kb))[, lv, drop = FALSE]
      be <- fit$estimates[["b"]]
      # the components of the sum: a's, and those b has alone
      cm[-on] <- ncol(Ka) + seq_len(ncol(Kb) - length(on))
      s <- matrix(0, max(ncol(Ka), cm), nrow(Ka))
      s[seq_len(ncol(Ka)), ] <- be[ba]
      s[cm, ] <- s[cm, ] + be[bb]
      dirs <- re_alias_dirs(fit, blocks[[a]], blocks[[b]], cm, s)
      if (is.null(dirs)) next
      shared <- rep(seq_len(nrow(s)), ncol(s)) %in% cm[on]
      dirs$B <- dirs$B[shared, , drop = FALSE]
      oa <- order(cm[on])
      out[[length(out) + 1L]] <- c(dirs, list(
        ba = as.vector(ba[sort(cm[on]), ]), bb = as.vector(bb[on[oa], ]),
        term = paste0(re_block_label(blocks[[a]]), " and ",
                      re_block_label(blocks[[b]]))))
    }
  }
  out
}

#' `null` with the columns `al` added, keeping the marks that cbind()
#' drops. The new columns' marks for jc_nonest_null() are FALSE, but
#' `alias`, which is TRUE for those of an exact alias (re_alias_null()).
#'
#' @noRd
joint_null_add <- function(null, al, alias = TRUE) {
  if (is.null(al)) return(null)
  k <- NCOL(null)
  old <- lapply(c(limit = "limit", runoff = "runoff", alias = "alias"),
                function(a) attr(null, a))
  null <- cbind(null, al)
  for (a in names(old)) {
    v <- if (length(old[[a]]) == k) old[[a]] else logical(k)
    new <- rep(a == "alias" && alias, ncol(al))
    if (any(v, new)) attr(null, a) <- c(v, new)
  }
  null
}

#' A block's term as a formula writes it, for a message.
#'
#' @noRd
re_block_label <- function(bk) {
  lab <- bk[["term_label"]]
  if (length(lab) == 1L && !is.na(lab) && nzchar(lab)) return(lab)
  paste0("(... | ", bk[["group_name"]] %||% "?", ")")
}

#' The directions of `theta`, over all of it, along which `G_a + G_b`
#' (over the components of the sum, block a's first and block b's at `cm`)
#' does not move and both blocks do: the null space of the Jacobian of `vec(G_a + G_b)` in the
#' two blocks' parameters, by central differences of their factors. Per
#' direction (column), `U` holds the move of `theta` and `B` that of
#' block a's effects, `dG_a (G_a + G_b)^-1 s`, with `s` (components by
#' levels) the sum of the two blocks' effects: the mode of one part of a
#' gaussian sum given the sum. NULL where there is no direction, as at a
#' block whose sd is at 0, where the null direction moves that block
#' alone.
#'
#' The Jacobian is taken where `G_a + G_b` is the identity. In the units
#' of a slope on a calendar year its singular values ran from 2.6e5 to
#' 6e-11 where three are 0 and three are not, so a cut read 4 or 5
#' directions, the alias mixed with others: a prediction through one of
#' two terms `(1 + x | g)`, x = 2000 + 3 z, kept a finite standard error
#' (0 to 101) on every default fit of ten seeds. Here the least of the others is
#' the inverse of the covariance's condition number, 2e-5 at a year with
#' sd 0.03, and the zeros are below 1e-11.
#'
#' @noRd
re_alias_dirs <- function(fit, bka, bkb, cm, s) {
  th <- fit$estimates[["theta"]]
  ia <- bka[["theta_idx"]]
  ib <- bkb[["theta_idx"]]
  idx <- c(ia, ib)
  if (!length(ia) || !length(ib)) return(NULL)
  na <- seq_along(ia)
  root <- function(bk, t) {
    e <- cs_entry(bk[["covstruct"]])
    if (is.null(e$chol_L)) return(t(chol(as.matrix(e$vcov(t, bk)))))
    as.matrix(e$chol_L(t, bk))
  }
  # M M' = G_a + G_b, each block's factor in the rows of its components
  fac <- function(t) {
    Ra <- root(bka, t[na])
    Rb <- root(bkb, t[-na])
    m <- matrix(0, nrow(s), ncol(Ra) + ncol(Rb))
    m[seq_len(nrow(Ra)), seq_len(ncol(Ra))] <- Ra
    m[cm, ncol(Ra) + seq_len(ncol(Rb))] <- Rb
    m
  }
  M <- tryCatch(fac(th[idx]), error = keep_missing(NULL))
  if (is.null(M) || !all(is.finite(M)) || !identical(nrow(M), nrow(s))) {
    return(NULL)
  }
  rs <- sqrt(rowSums(M^2))
  if (!all(rs > 0)) return(NULL)
  sv <- svd(M / rs)
  W <- t(sv$u) / pmax(sv$d, 1e-12 * sv$d[1L])
  W <- W / rep(rs, each = nrow(W))
  WM <- W %*% M
  # the move of the factor per unit of each parameter
  dM <- tryCatch(lapply(seq_along(idx), function(k) {
    h <- 1e-5 * max(1, abs(th[idx][k]))
    up <- dn <- th[idx]
    up[k] <- up[k] + h
    dn[k] <- dn[k] - h
    (fac(up) - fac(dn)) / (2 * h)
  }), error = keep_missing(NULL))
  if (is.null(dM)) return(NULL)
  A <- vapply(dM, function(m) {
    D <- tcrossprod(W %*% m, WM)
    as.vector(D + t(D))
  }, numeric(nrow(M)^2))
  A <- matrix(A, ncol = length(idx))
  if (!all(is.finite(A))) return(NULL)
  # a parameter that moves neither block, as one of a block at sd 0, is
  # no part of a split
  cn <- sqrt(colSums(A^2))
  on <- which(cn > 1e-10 * max(cn))
  if (!length(on)) return(NULL)
  sv <- svd(A[, on, drop = FALSE] / rep(cn[on], each = nrow(A)),
            nv = length(on))
  d <- c(sv$d, rep(0, length(on) - length(sv$d)))
  N <- sv$v[, d <= 1e-9 * max(d), drop = FALSE]
  a <- on %in% na
  both <- colSums(N[a, , drop = FALSE]^2) > 1e-6 &
    colSums(N[!a, , drop = FALSE]^2) > 1e-6
  if (!any(both)) return(NULL)
  N <- N[, both, drop = FALSE] / cn[on]
  N <- N / rep(sqrt(colSums(N^2)), each = nrow(N))
  U <- matrix(0, length(th), ncol(N))
  U[idx[on], ] <- N
  # (G_a + G_b)^-1 s, and block a's part of the factor
  x <- W %*% s
  ja <- seq_len(ncol(M) - ncol(root(bkb, th[ib])))
  y <- crossprod(WM[, ja, drop = FALSE], x)
  x <- crossprod(W, x)
  B <- matrix(0, length(s), ncol(N))
  for (k in which(on %in% na)) {
    m <- dM[[on[k]]][, ja, drop = FALSE]
    B <- B + tcrossprod(as.vector(m %*% y + M[, ja, drop = FALSE] %*%
                                    crossprod(m, x)), N[k, ])
  }
  list(U = U, B = B)
}

#' The repaired outer covariance `Vf` (and its factor `Lf`, where there is
#' one) of a REML or `profile = TRUE` fit with the variance the objective
#' measures along its lost directions put back: `list(Vf, Lf)`, unchanged
#' where no direction is confirmed.
#'
#' A lost direction `u` (a column of `sdr$se_null`) is confirmed where the
#' objective's second differences along it are quadratic and positive
#' (se_obj_curv(), as se_span_remeasure() takes it); a flat one, such as
#' an sd at 0, is not. On the confirmed columns `U` the fit's outer
#' Hessian `H` (`fit$cache$hessian_fixed`) takes `W = H U` measured by
#' central differences of the gradient at the steps the curvature took,
#' and `Vf` is its inverse. The fit-time Hessian reads the curvature of
#' such a direction as noise (-1.7e-8 on the degree-7 cumulative fit below
#' at seed 8, where the reference has 2.0e-9), and its cross terms with
#' the direction, which carry the direction's covariance with the other
#' parameters, were 0.2 to 43 percent off the reference's.
#' Without `H` or `W`, `U B^-1 U'` is added to
#' `Vf`, with `B` the curvature on the span of `U` (pairs by the sums of
#' columns).
#'
#' Held at its estimate, such a direction took a share of the variance of
#' predictions the lift calls estimable: on the cumulative REML fit of
#' x..x^7 whose first threshold the check lost, the objective's curvature
#' along it is 1.3069e-9, the reference's eigenvalue 1.310e-9, and the
#' held fitted() SEs were 0.79 to 1.00 of the marginal ones over eight
#' seeds. Put back, an
#' estimable prediction reads the marginal covariance; a coefficient or
#' a prediction that the direction moves keeps NaN (joint_cov_lift()).
#'
#' @noRd
joint_cov_marginal <- function(fit, sdr, Vf, Lf = NULL) {
  keep <- list(Vf = Vf, Lf = Lf)
  U <- sdr$se_null
  p <- fit$opt$par
  if (!needs_jp(fit) || !NCOL(U) || nrow(U) != length(p) ||
        nrow(Vf) != length(p)) {
    return(keep)
  }
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  cl <- lapply(seq_len(NCOL(U)), function(i) se_obj_curv(fit, p, U[, i]))
  cu <- vapply(cl, as.numeric, 0)
  st <- vapply(cl, function(x) attr(x, "step") %||% NA_real_, 0)
  # a correlation (or Cholesky row) at its limit has no curvature to put
  # back: what second differences read there is rounding, which gave a
  # REML coefficient a standard error 10 percent high with a row at 1560
  ec <- as.vector(headroom_edge_cor(fit, length(p)))
  held <- colSums(U[!ec, , drop = FALSE]^2) < 1e-12 * colSums(U^2)
  ok <- which(is.finite(cu) & cu > 0 & is.finite(st) & !held)
  if (!length(ok) || length(ok) > se_span_max) return(keep)
  U <- U[, ok, drop = FALSE]
  m <- length(ok)
  B <- diag(cu[ok], m)
  for (i in seq_len(m)) for (j in seq_len(m)) {
    if (i >= j) next
    cij <- se_obj_curv(fit, p, (U[, i] + U[, j]) / sqrt(2))
    if (!is.finite(cij) || !(cij > 0)) return(keep)
    B[i, j] <- B[j, i] <- (2 * cij - B[i, i] - B[j, j]) / 2
  }
  Bi <- tryCatch(solve(B), error = function(e) NULL)
  Li <- if (!is.null(Bi) && all(is.finite(Bi))) {
    tryCatch(t(chol((Bi + t(Bi)) / 2)), error = function(e) NULL)
  }
  if (is.null(Li)) return(keep)
  H <- if (is.environment(fit$cache)) fit$cache$hessian_fixed$H
  # H U by central differences of the gradient at the steps the
  # curvature took, where the objective is quadratic along U: the
  # Hessian's own cross terms with the lost threshold were 19 to 43
  # percent off at seed 1, and fitted() was 1.4e-2
  # off on one OpenBLAS draw that way
  gr <- function(x) {
    tryCatch(se_quiet(as.numeric(obj$gr(x))), error = function(e) NULL)
  }
  W <- matrix(NA_real_, length(p), m)
  for (i in seq_len(m)) {
    s <- st[ok[i]]
    gp <- gr(p + s * U[, i])
    gm <- gr(p - s * U[, i])
    if (length(gp) == length(p) && length(gm) == length(p)) {
      W[, i] <- (gp - gm) / (2 * s)
    }
  }
  if (is.matrix(H) && all(dim(H) == length(p)) && all(is.finite(H)) &&
        all(is.finite(W))) {
    # H2 U = W on the span of U and H elsewhere, with Uc the dual basis
    # of U and Pu = Uc U' the projector onto it
    Uc <- tryCatch(U %*% solve(crossprod(U)), error = function(e) NULL)
    if (!is.null(Uc)) {
      Bw <- crossprod(U, W)
      Bw <- (Bw + t(Bw)) / 2
      Iq <- diag(length(p)) - tcrossprod(Uc, U)
      H2 <- crossprod(Iq, H %*% Iq) + W %*% t(Uc) + Uc %*% t(W) -
        Uc %*% Bw %*% t(Uc)
      H2 <- (H2 + t(H2)) / 2
      R <- tryCatch(chol(H2), error = function(e) NULL)
      if (!is.null(R)) {
        Ri <- backsolve(R, diag(nrow(R)))
        Vm <- tcrossprod(Ri)
        dimnames(Vm) <- dimnames(Vf)
        return(list(Vf = Vm, Lf = if (!is.null(Lf)) Ri))
      }
    }
  }
  F <- unname(U %*% Li)
  list(Vf = Vf + tcrossprod(F), Lf = if (!is.null(Lf)) cbind(Lf, F))
}

#' se_limit_ranges()'s entries with their outer positions moved to the
#' joint positions `f` (jc_limit_extrap()).
#'
#' @noRd
jc_limit_range_at <- function(lr, f) {
  lapply(lr, function(e) {
    e$pos <- f[e$pos]
    e
  })
}

#' Which coefficients at joint positions `jb` of a REML or `profile =
#' TRUE` fit a lost direction moves (jc_nonest() of each coefficient
#' alone, against the lifted directions of joint_cov_lift()): their
#' standard errors are NaN in vcov(), summary(), fixef() and
#' hypothesis(), as an ML fit's coefficient on a lost direction is.
#'
#' @noRd
jc_coef_lost <- function(jc, jb) {
  if (is.null(jc) || !length(jb) ||
        (!NCOL(jc$null) && !length(jc$lost_pos))) {
    return(rep(FALSE, length(jb)))
  }
  as.vector(jc_nonest(jc, diag(1, length(jb)), jb))
}

#' A get_joint_cov() entry restricted to the joint positions `pos`, which
#' become positions `seq_along(pos)`, with `V` the covariance over them,
#' for a reader of a block that asks jc_nonest() over the block's own
#' positions (fit_draw_space(), hyp_par_cov() under REML). `boundary`
#' marks the null columns se_null_boundary() names.
#'
#' @noRd
jc_at <- function(jc, pos, V, boundary = NULL) {
  null <- jc$null
  if (NCOL(null)) {
    lim <- attr(null, "limit")
    ro <- attr(null, "runoff")
    al <- attr(null, "alias")
    null <- null[pos, , drop = FALSE]
    if (length(lim) == NCOL(null)) attr(null, "limit") <- lim
    if (length(ro) == NCOL(null)) attr(null, "runoff") <- ro
    if (length(al) == NCOL(null)) attr(null, "alias") <- al
  }
  flat <- jc$flat
  if (!is.null(flat)) {
    flat$scale <- flat$scale[pos]
    if (length(flat$dscale)) flat$dscale <- flat$dscale[pos]
  }
  lp <- match(jc$lost_pos, pos)
  why <- jc$lost_why
  list(V = V, null = null, flat = flat, units = jc$units[pos],
       lost_pos = lp[!is.na(lp)],
       lost_why = if (length(why) == length(lp)) why[!is.na(lp)],
       boundary = boundary)
}

#' The joint precision of every estimated parameter, fixed and random,
#' or `NULL` when the objective has no inner parameters. Memoized in
#' `fit$cache`: `get_joint_cov()` inverts it, and `predict()` draws the
#' group effects from its conditional blocks.
#'
#' @noRd
joint_precision <- function(fit) {
  # a fit whose joint precision could not be taken in centered
  # coordinates says so to every reader of it (joint_lossy_warn())
  # (the centered joint precision is taken here, at its first reader,
  # sdr_joint_of())
  sdr <- sdr_joint_of(fit)
  if (isTRUE(sdr$joint_lossy)) joint_lossy_warn(fit)
  # the stored sdreport's own matrix wins whenever it has one, so a
  # caller that replaces the sdreport is read, not a copy from before;
  # only the separate joint-precision sdreport an ML fit needs is kept
  Q <- sdr$jointPrecision
  # one taken on the centered tape is inverted in the centered coordinates
  # (jcs_center_wanted()); a reader that inverts it in the user's is
  # measured where it does (joint_reader_check())
  if (!is.null(Q)) return(Q)
  cache <- fit$cache
  if (!is.null(cache$Qjoint)) return(cache$Qjoint)
  if (!is.null(sdr_of(fit)$par.random) && length(sdr_of(fit)$par.random)) {
    Q <- autoscale_sdreport(fit, jp = TRUE)$jointPrecision
  }
  if (is.environment(cache)) cache$Qjoint <- Q
  Q
}

#' The three argument checks `predict()` and `frm_lp_basis()` share.
#'
#' They take the same `newdata`, `re_formula` and `resp`, and two functions
#' describing one argument two ways is how a user learns that the second
#' one is a different argument. One template each, which is also the
#' property `test-message-uniqueness.R` asserts.
#'
#' @noRd
check_re_form <- function(re_formula) {
  if (!is.null(re_formula) && !inherits(re_formula, "formula") &&
        !(length(re_formula) == 1L && is.na(re_formula))) {
    frm_stop(
      "`re_formula` must be NULL to keep every random effect, NA to drop ",
      "them all, or a one-sided formula naming the ones to keep, not ",
      arg_desc(re_formula), call. = FALSE)
  }
  invisible(NULL)
}

#' Whether `re_formula` keeps the random effects.
#'
#' `NULL` keeps them, `NA` drops them, and a one-sided formula keeps
#' them when it names at least one group-level term: `~0` and `~1` name
#' none, and brms reads both as "no group-level effects". WHICH terms a
#' formula keeps is `re_resolve()`'s question; this answers only whether
#' any are. Factored out beside the message templates for
#' the same reason those were: `predict()` and `frm_lp_basis()` take the
#' same argument, and the point is that
#' the two return the same numbers, which they can only do while they
#' read the argument the same way.
#'
#' @noRd
re_form_keeps <- function(re_formula) {
  if (is.null(re_formula)) return(TRUE)
  if (!inherits(re_formula, "formula")) return(FALSE)
  length(re_formula_bars(re_formula)) > 0L
}

#' @noRd
resp_read <- function(object, resp) {
  if (length(object$spec$responses) == 1L) NULL else resp
}

#' @noRd
stop_unknown_response <- function(object, resp) {
  frm_stop("Unknown response: '", resp, "'. Available: ",
           paste(names(object$spec$responses), collapse = ", "), call. = FALSE)
}

#' @noRd
stop_newdata_missing <- function(v) {
  frm_stop("Variable '", v, "' missing from newdata", call. = FALSE)
}

#' Refuse, by name, the two newdata faults model.frame() would otherwise
#' report in its own words: a variable the design needs that neither
#' `newdata` nor the formula environment holds, and a factor level the
#' fit never saw. brms refuses both as a brms_error.
#'
#' The lookup is model.frame()'s own, `newdata` first and then the
#' environment of `tt`, so a variable it would find is never refused.
#'
#' Returns `newdata` with the fitted factors prepared for
#' `model.frame(xlev = )`, which the caller must use. A number or a
#' logical in a column that was a factor at fit time is read as that
#' level's label, as brms's `validate_newdata()` reads it: `Trt = 0`
#' is level "0". model.frame() otherwise warned "variable 'Trt' is not a
#' factor" and model.matrix() then died with "contrasts apply only to
#' factors". A factor's own "contrasts" attribute is dropped: the
#' prediction applies the FITTED coding through `contrasts.arg`
#' whatever the new column carries, and model.frame() warned
#' "contrasts dropped from factor" on every call made with the fitted
#' data itself, which keeps the attribute.
#'
#' @noRd
check_newdata_frame <- function(tt, newdata, xlev) {
  env <- environment(tt) %||% globalenv()
  nms <- names(newdata)
  for (v in setdiff(all.vars(tt), nms)) {
    if (!exists(v, envir = env)) stop_newdata_missing(v)
  }
  for (v in intersect(names(xlev), nms)) {
    x <- newdata[[v]]
    if (is.list(newdata)) {
      if (is.numeric(x) || is.logical(x)) {
        x <- as.character(x)
        newdata[[v]] <- x
      } else if (is.factor(x) && !is.null(attr(x, "contrasts"))) {
        attr(x, "contrasts") <- NULL
        newdata[[v]] <- x
      }
    }
    if (!is.factor(x) && !is.character(x)) next
    lev <- unique(as.character(x[!is.na(x)]))
    new <- lev[!lev %in% xlev[[v]]]
    if (length(new)) {
      frm_stop("newdata has ", if (length(new) == 1L) "a level" else
                 "levels", " of `", v, "` that the fit did not see: ",
               paste0("'", new, "'", collapse = ", "), ". The fitted ",
               "levels are ", paste0("'", xlev[[v]], "'", collapse = ", "),
               ". A population-level factor cannot take a new level",
               call. = FALSE)
    }
  }
  newdata
}

#' Numeric coefficient-space vector for a fitted model (rr factors
#' expanded through the loadings; identity otherwise).
#'
#' @noRd
coef_b <- function(fit, b = fit$estimates[["b"]]) {
  if (is.null(b)) return(b)
  expand_b(fit$frame, b, fit$estimates[["theta"]])
}

#' Numeric `mo()` column values: D times the cumulative simplex at the
#' category codes, evaluated at the current simplex estimates.
#'
#' @noRd
mo_col_values <- function(fit, mi, codes = mi$codes) {
  mo_min(mi)   # refuses a frame that frmtmb 0.75.0 or earlier coded
  # the cumulative weights marginaleffects' set_coef() perturbs on a fit
  # with an empty category (interop_mo_gaps())
  cz <- fit[["mo_cum_override"]][[mi$zeta]] %||%
    cumsum(mo_simplex(fit$estimates[[mi$zeta]], mi[["chart"]]))
  cz0 <- c(0, cz)
  mi$D * cz0[codes + 1L]
}

#' The random-effect design of one linear predictor at the estimates:
#' `lp$Z`, with each group-level `mo()` column scaled by its term's
#' transform (`mo_re_zterm()` is the same on the tape). Every numeric
#' reader of the design as a design (eta, a delta-method Jacobian)
#' takes it from here; a reader of its pattern alone may take `lp$Z`.
#'
#' @noRd
lp_Z <- function(fit, lp) {
  Z <- lp[["Z"]]
  if (is.null(Z) || !length(lp[["Z_mo"]])) return(Z)
  for (zm in lp[["Z_mo"]]) {
    m <- mo_col_values(fit, lp[["mo"]][[zm$mo]])
    Z[, zm$cols] <- Matrix::Diagonal(x = m) %*%
      Z[, zm$cols, drop = FALSE]
  }
  Z
}

#' The value an integer `mo()` term codes 0: the minimum of the fitted
#' data (0 for an ordered factor, whose first level codes 0).
#'
#' A frame that frmtmb 0.75.0 or earlier built has no minimum: it coded
#' the integers themselves, which is the same model only when the data
#' start at 0. Any other such fit is refused, because its objective,
#' its predictions and its draws are of the model with the extra
#' category, not of brms's.
#'
#' @noRd
mo_min <- function(mi) {
  m <- mi[["min"]]
  if (!is.null(m)) return(m)
  codes <- mi[["codes"]]
  if (!is.null(mi[["levels"]]) || !length(codes) || min(codes) == 0L) {
    return(0L)
  }
  frm_stop("mo(", deparse1(mi[["expr"]]), ") of this fit was coded by ",
           "frmtmb 0.75.0 or earlier, from 0 rather than from the ",
           "minimum of the data (", min(codes), "). Its simplex has a ",
           "cell for each value below the minimum, so the fit is not ",
           "brms's model and its coefficients are not identified. Fit ",
           "the model again with this version of frmtmb.", call. = FALSE)
}

#' Refuse a fit or frame whose `mo()` coding is not brms's (mo_min()),
#' once for every method that reports a number of the fit: an estimate,
#' a degree of freedom, a standard error or a comparison. A 0.75.0 fit of
#' 1..4 stored the coefficients and the log-likelihood of a model with
#' one unidentified cell, with df 6 where brms's model has 5, and
#' `anova()` against its refit compared the two at one log-likelihood.
#'
#' @noRd
mo_check_fit <- function(x) {
  frame <- if (!is.null(x[["frame"]])) x[["frame"]] else x
  for (lp in frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) mo_min(mi)
  }
  invisible(TRUE)
}

#' Category codes of a `mo()` variable in new data, validated against the
#' fitted range.
#'
#' brms codes new data from the fitted data's minimum and refuses a
#' value that is not a whole number in the fitted range (its
#' validate_newdata()). Each refusal names its own cause. Through 0.75.0
#' a fractional value was rounded to the nearest category, so 0.6 and
#' 4.4 on a 1..4 fit were predicted as 1 and 4, and a finite difference
#' never left a category: marginaleffects' slope of the term was 0.
#'
#' @noRd
mo_codes <- function(fit, lp, mi, newdata) {
  env <- fit$spec$responses[[lp[["resp"]]]]$formula_env
  v <- eval(mi$expr, newdata, env)
  lab <- paste0("mo(", deparse1(mi$expr), ")")
  if (!is.null(mi$levels)) {
    v <- factor(v, levels = mi$levels, ordered = TRUE)
    if (anyNA(v)) {
      frm_stop(lab, ": new data contain unknown categories", call. = FALSE)
    }
    return(as.integer(v) - 1L)
  }
  lo <- mo_min(mi)
  hi <- lo + mi$D
  if (!is.numeric(v) || is.factor(v)) {
    frm_stop(lab, " was fitted on integers, but new data give ",
             if (is.factor(v)) "a factor" else paste0("a ", class(v)[1L],
                                                     " vector"),
             ". Give the integers ", lo, " to ", hi, call. = FALSE)
  }
  if (anyNA(v)) {
    frm_stop(lab, ": new data have missing values, and the model has ",
             "no category for them", call. = FALSE)
  }
  frac <- v != round(v)
  if (any(frac)) {
    frm_stop(lab, " is defined at whole numbers only, but new data give ",
             paste(utils::head(unique(v[frac]), 5L), collapse = ", "),
             ". Give the integers ", lo, " to ", hi, call. = FALSE)
  }
  if (any(v < lo | v > hi)) {
    frm_stop(lab, ": new data outside the fitted range ", lo, "..", hi,
             " (", paste(utils::head(unique(v[v < lo | v > hi]), 5L),
                          collapse = ", "), ")", call. = FALSE)
  }
  as.integer(v - lo)
}

#' A response as it was OBSERVED, in fitted-row space: `NA` where an
#' `mi()` response is missing.
#'
#' The frame stores the placeholder 0 at those rows, because the tape
#' reads the latent value there instead. Anything that compares the data
#' with the model after the fit must not read the placeholder as an
#' observation: `residuals()` reported `0 - mu` there, a number, where
#' brms's predictive error is `NA` (its `Y` keeps the `NA` with
#' `internal = TRUE`). Under `mi(sd = )` every row is latent and only
#' the rows with no measurement are missing.
#'
#' @noRd
frame_observed_y <- function(fit, resp) {
  y <- fit$frame[["y"]][[resp]]
  mm <- fit$frame[["mi_map"]][[resp]]
  if (is.null(mm) || is.matrix(y)) return(y)
  miss <- if (is.null(mm$obs)) mm$rows else setdiff(mm$rows, mm$obs)
  y[c(miss, mm$unread)] <- NA
  y
}

#' Observed-or-latent values of a `mi()` response at the estimates.
#'
#' @noRd
mi_values <- function(fit, vn) {
  xv <- fit$frame[["y"]][[vn]]
  mm_ <- fit$frame[["mi_map"]][[vn]]
  if (is.null(mm_)) return(xv)
  if (length(mm_$rows)) {
    xv[mm_$rows] <- mi_chart_inv(fit$estimates[["miss"]][mm_$idx], mm_$chart)
  }
  # a row that left the objective holds a placeholder for the family's valid_y,
  # no estimate of the value, so a reader's prediction there takes its mean
  if (length(mm_$unread)) {
    self <- fit
    self$frame[["mi_map"]][[vn]][["unread"]] <- NULL
    xv[mm_$unread] <- stats::fitted(self, resp = vn)[mm_$unread, "Estimate"]
  }
  xv
}

#' Fill the zero placeholder columns of a stored design matrix with the
#' `mo()`, `mi()` and `me()` values at the current estimates.
#'
#' @noRd
patch_mo_cols <- function(fit, lp, X) {
  for (mi in lp[["mo"]] %||% list()) {
    v <- mo_col_values(fit, mi)
    if (!is.null(mi$mult)) v <- v * mi$mult
    X[, mi$col] <- v
  }
  for (mt in lp[["mi"]] %||% list()) {
    v <- mi_values(fit, mt$var)
    # mi(x, idx = ): the rows of x this predictor's rows read
    if (!is.null(mt$idxl)) v <- v[mt$idxl]
    if (!is.null(mt$mult)) v <- v * mt$mult
    X[, mt$col] <- v
  }
  if (length(lp[["me"]] %||% list())) {
    vals <- me_latent(fit$frame[["me"]], fit$estimates)$values
    for (mt in lp[["me"]]) X[, mt$col] <- me_col_value(mt, vals)
  }
  X
}

#' `xlevels` restricted to the variables a terms object actually uses;
#' extra entries make `model.frame` warn. A variable is a whole term
#' variable, so a factor that only an expression reads, as `ef` in
#' `offset(log(as.numeric(ef)))`, is not one, and model.frame() would
#' warn that it "is not a factor".
#'
#' @noRd
xlev_for <- function(xlevels, tt) {
  vars <- vapply(as.list(attr(tt, "variables"))[-1L], deparse1, "")
  xlevels[intersect(names(xlevels), vars)]
}

#' The grouping factor a smooth basis is indexed by, or `NULL` when the
#' smooth is a population term.
#'
#' A smooth's wiggly part is a random-effect block in the fitted
#' objective, but that is an implementation fact, not a statement about
#' the model: `s(t)` is a population effect that happens to be penalized.
#' What separates the two is whether the basis gives every level of a
#' GROUPING factor its own exchangeable deviation. Three bases do:
#' `bs = "fs"` (one curve per level, class `fs.interaction`, which names
#' the factor in `$fterm`), `bs = "re"` (class `random.effect`, a plain
#' random intercept or slope), and a tensor product with an `re` margin
#' (`t2(t, g, bs = c("cr", "re"))`, the gamm4 spelling of the same
#' thing), which is reached by recursing into `$margin`.
#'
#' `bs = "sz"` is deliberately NOT one of them. It carries the same
#' `$fterm` field, but its level curves are contrasts against a
#' reference level, which is mgcv's spelling for a factor whose levels
#' are fixed effects, so the term stays population-level.
#'
#' The classification is asked of the smooth object itself rather than
#' of the `bs` string, so an alias or a user basis that constructs one
#' of these classes is caught too. `mf` is the fitting model frame,
#' which is what says whether a `random.effect` term is a factor (a
#' numeric term there is a single shrunken coefficient, not a group).
#'
#' @noRd
smooth_group_var <- function(sm, mf = NULL) {
  if (inherits(sm, "sz.interaction")) return(NULL)
  if (inherits(sm, "fs.interaction")) return(sm$fterm)
  if (inherits(sm, "random.effect")) {
    if (is.null(mf)) return(NULL)
    fv <- Filter(function(v) {
      !is.null(mf[[v]]) && (is.factor(mf[[v]]) || is.character(mf[[v]]))
    }, sm$term)
    return(if (length(fv)) fv[[length(fv)]] else NULL)
  }
  for (mg in sm$margin %||% list()) {
    g <- smooth_group_var(mg, mf)
    if (!is.null(g)) return(g)
  }
  NULL
}

#' The `re_blocks` indices of one linear predictor's GROUP-indexed
#' smooths.
#'
#' `re_formula` no longer reads this: `NA` keeps every smooth block, as
#' brms does. What is left of it is the question "can an unseen level of
#' this fit be invented", which `sim_re_plan()` asks: a group-indexed
#' smooth places its level through the basis, so an unseen one is not
#' simply one more fresh draw.
#'
#' @noRd
smooth_group_block_ids <- function(lp) {
  ids <- integer(0)
  for (si in lp[["smooths"]] %||% list()) {
    if (!is.null(si$group_var)) ids <- c(ids, si$block_ids)
  }
  ids
}

#' The data columns one smooth's `PredictMat()` reads. `$term` holds
#' variable names, but a basis built on an expression keeps the
#' expression, so the names come out of the parse; `$by` is the string
#' `"NA"` when there is no `by` variable.
#'
#' @noRd
smooth_pred_vars <- function(sm) {
  vs <- as.character(sm$term)
  by <- as.character(sm$by %||% "NA")
  if (length(by) == 1L && !identical(by, "NA")) vs <- c(vs, by)
  unique(unlist(lapply(vs, function(v) {
    tryCatch(all.vars(str2lang(v)), error = function(e) v)
  }), use.names = FALSE))
}

#' Refuse a `newdata` one smooth cannot be rebuilt on, before
#' `PredictMat()` reports it as an internal length mismatch.
#'
#' Two faults meet here and they have different fixes. A missing
#' GROUPING column stops the basis being rebuilt at all; any other
#' missing column is simply absent data. Neither has `re_formula = NA`
#' as a way out any more: `NA` keeps every smooth, as brms does, so a
#' smooth indexed by a grouping factor is rebuilt at every `re_formula`
#' and needs its column and a known level either way. brms refuses both
#' too, and not through its group-level machinery: the grouping factor
#' of a smooth is an ordinary predictor there, so a missing column is a
#' missing variable and an unseen level is "New factor levels are not
#' allowed", whatever `allow_new_levels` says.
#'
#' The unseen-level check restates for a factor-smooth term what the
#' ordinary random-effect blocks already promise: a level the fit never
#' saw errors unless it is allowed explicitly. mgcv's `fs` basis matches
#' levels by LABEL and returns a zero row for one it does not know, so
#' `allow_new_levels = TRUE` predicts the population curve there,
#' exactly as a new level of `(1 | g)` does. That opt-in is kept, and is
#' one place frmtmb is more permissive than brms.
#'
#' @noRd
smooth_newdata_check <- function(si, newdata, allow_new_levels) {
  gv <- si$group_var
  miss <- setdiff(smooth_pred_vars(si$sm), names(newdata))
  if (length(miss)) {
    if (!is.null(gv) && gv %in% miss) {
      frm_stop("predict(newdata = ) for the factor-smooth term ", si$label,
               " needs the grouping column `", gv, "`: the term holds one ",
               "curve per level of `", gv, "`, so every prediction from it ",
               "has to say which level each row belongs to. Add the column ",
               "to newdata. re_formula = NA does not remove the need: it ",
               "keeps every smooth, as brms does", call. = FALSE)
    }
    frm_stop("predict(newdata = ) for the smooth term ", si$label,
             " needs the column(s) ", paste0("`", miss, "`", collapse = ", "),
             ", which newdata does not have", call. = FALSE)
  }
  # fitted levels: fs smooths carry sm$flev; factor bs = "re" smooths
  # do not, so the frame records group_levels for both (older fits
  # without the field fall back to flev and keep their old behavior)
  lev <- si$group_levels %||% si$sm$flev
  if (!is.null(gv) && !is.null(lev)) {
    new <- setdiff(unique(as.character(newdata[[gv]])),
                   as.character(lev))
    if (length(new) && !allow_new_levels) {
      stop_new_levels(
        paste0("New levels in the factor-smooth term ", si$label, ": ",
               paste(new, collapse = ", ")),
        paste0("The term has no curve for them. Use allow_new_levels = ",
               "TRUE to predict them at the population level; re_formula ",
               "= NA keeps the term, as brms does, so it does not help ",
               "here"))
    }
    if (length(new) && is.null(si$sm$flev)) {
      # an fs basis zero-rows an unknown level; a factor bs = "re"
      # basis has one design column per fitted level and nothing else,
      # so there is no population row to hand back
      frm_stop("allow_new_levels = TRUE cannot predict the new level(s) ",
               paste(new, collapse = ", "), " of the smooth term ", si$label,
               ", whose basis has an `re` factor in it: its design has one ",
               "column per fitted level and no zero row for a new one. ",
               "Predict at a level the fit saw, or drop the term from the ",
               "model. re_formula = NA keeps the term, as brms does, so it ",
               "is not a way out", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' A smooth's factor variables in `newdata`, read by label against the
#' fitted levels, as brms's `validate_newdata()` reads every factor of
#' the model. A factor matrix keeps its `dim` (brms #1935): it is the
#' matrix predictor of a summed term such as `s(node, by = weight, bs =
#' "mrf")`. A character vector or matrix becomes a factor with the
#' fitted levels: mgcv's `PredictMat()` stopped on one with "'names'
#' attribute must be the same length as the vector". A level
#' that `newdata` uses and the fit did not see is refused, as brms
#' refuses it; mgcv stopped there with "subscript out of bounds" or
#' "`by' variable must be same dimension as smooth arguments". A level
#' that is only among a factor's levels is not used, and is dropped.
#' The grouping factor of an `fs` or `re` smooth keeps its new levels:
#' `smooth_newdata_check()` decides them. A character one becomes a
#' factor with the fitted levels first.
#'
#' @noRd
smooth_newdata_levels <- function(si, newdata, mf) {
  vs <- setdiff(intersect(smooth_pred_vars(si$sm), names(newdata)),
                si$group_var)
  for (v in vs) {
    old <- mf[[v]]
    x <- newdata[[v]]
    if (!is.factor(old) || !(is.factor(x) || is.character(x))) next
    lev <- levels(old)
    used <- unique(as.character(x[!is.na(x)]))
    new <- setdiff(used, lev)
    if (length(new)) {
      # the term as written: a factor `by` splits it into one basis per
      # level, whose mgcv label (`s(x):fa`) the user never wrote
      term <- tryCatch(deparse1(str2lang(si$term)),
                       error = function(e) NULL) %||% si$label
      frm_stop("newdata has ", if (length(new) == 1L) "a level" else
                 "levels", " of `", v, "` that the smooth term ", term,
               " did not see: ", paste0("'", new, "'", collapse = ", "),
               ". The fitted levels are ",
               paste0("'", lev, "'", collapse = ", "), call. = FALSE)
    }
    d <- dim(x)
    x <- factor(as.character(x), levels = lev, ordered = is.ordered(old))
    if (length(d) == 2L) dim(x) <- d
    newdata[[v]] <- x
  }
  # a character grouping column stopped mgcv's PredictMat() as above;
  # a level the fit did not see keeps a level of its own, which the fs
  # basis reads as a zero row where allow_new_levels = TRUE let it in
  gv <- si$group_var
  if (!is.null(gv) && is.character(newdata[[gv]])) {
    x <- newdata[[gv]]
    lev <- as.character(si$group_levels %||% si$sm$flev %||%
                          levels(mf[[gv]]))
    newdata[[gv]] <- factor(x, levels = union(lev, unique(x[!is.na(x)])))
  }
  newdata
}

#' The grouping columns one linear predictor's random effects need, and
#' what to do when `newdata` does not carry them.
#'
#' brms's rule, from `validate_newdata()`: "grouping factors do not need
#' to be specified by the user if new levels are allowed". It fills the
#' absent ones with `NA`, so every row is a level the fit never saw and
#' the block contributes its population value and, in an interval, its
#' marginal variance. frmtmb reached base R's
#' `eval(comp$bar[[3]], newdata, env)` instead and stopped at "object 'g'
#' not found", which names neither the argument nor the rule.
#'
#' Without `allow_new_levels` brms stops too, and on the same base R
#' error; measured on `brmsfit_example1` with `visit` removed. The
#' refusal here says which column and which argument, and is classed,
#' as every refusal frmtmb makes is.
#'
#' Only the ordinary grouping blocks are read. A factor smooth has its
#' own named refusal in `smooth_newdata_check()`, and a field whose
#' levels are its whole index set (an `spde()` block's are the mesh row
#' numbers, `levels_complete`) has no new level to mean anything; both
#' keep the behavior they had.
#'
#' @noRd
fill_new_group_vars <- function(fit, lp, newdata, allow_new_levels, env) {
  key <- linpred_key(lp[["resp"]], lp[["dpar"]])
  need <- character(0)
  for (bk in fit$frame[["re_blocks"]]) {
    if (bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres") ||
          cs_levels_complete(bk)) {
      next
    }
    for (comp in bk[["components"]]) {
      if (comp$lp_key != key) next
      need <- c(need, if (is.null(comp$mm)) all.vars(comp$bar[[3L]]) else
                        comp$mm$gvars)
    }
  }
  # the environment lookup is model.frame()'s own, the one
  # check_newdata_frame() honors, so a variable R would have found is
  # neither refused nor overwritten with NA here
  need <- setdiff(unique(need), names(newdata))
  need <- need[!vapply(need, exists, NA, envir = env)]
  if (!length(need)) return(newdata)
  if (!allow_new_levels) {
    them <- if (length(need) > 1L) "them" else "it"
    stop_new_levels(
      paste0("newdata has no column ",
             paste0("`", need, "`", collapse = ", "),
             ", the grouping factor", if (length(need) > 1L) "s" else "",
             " of a random effect"),
      paste0("Add ", them, ", or say what the prediction should do ",
             "without ", them, ": allow_new_levels = TRUE treats every row ",
             "as an unseen level (the population value, plus that block's ",
             "variance in an interval), and re_formula = NA drops the ",
             "random effects altogether"))
  }
  for (v in need) newdata[[v]] <- NA
  newdata
}

#' Rebuild the design pieces of one linear predictor for new data:
#' dense X (parametric + smooth null-space columns), per-block RE
#' component designs with level indices, and the offset.
#'
#' @noRd
pred_design <- function(fit, lp, newdata, allow_new_levels = FALSE,
                        use_re = TRUE) {
  env <- fit$spec$responses[[lp[["resp"]]]]$formula_env
  if (use_re) {
    newdata <- fill_new_group_vars(fit, lp, newdata, allow_new_levels, env)
  }
  tt <- patch_predvars(lp[["terms"]], fit$frame[["predvar_map"]])
  if (isTRUE(lp[["rsv_lower"]]) && is.null(newdata[["intercept"]])) {
    # brms's deprecated `0 + intercept` reads a column of ones, which
    # brms's validate_newdata() fills in (data_rsv_intercept())
    newdata[["intercept"]] <- rep(1, nrow(newdata))
  }
  newdata <- check_newdata_frame(tt, newdata, xlev_for(lp[["xlevels"]], tt))
  mfp <- stats::model.frame(tt, newdata, na.action = stats::na.pass,
                            xlev = xlev_for(lp[["xlevels"]], tt))
  # sparse_x fits keep newdata designs sparse too; NA rows must stay NA
  # in eta, and sparse.model.matrix silently zeroes NA factor rows, so
  # frames with NAs fall back to the dense builder
  X <- if (isTRUE(fit$frame[["sparse_x"]]) && !anyNA(mfp)) {
    sparse_mm(tt, mfp, contrasts.arg = lp[["contrasts"]])
  } else {
    stats::model.matrix(tt, mfp, contrasts.arg = lp[["contrasts"]])
  }
  # Estimability against a rank-deficient fit. A prediction is a linear
  # functional of beta, so it is identified only when the new design row
  # is orthogonal to every direction the fit could not resolve. Testing
  # the frozen null space (not merely "a dropped column is nonzero")
  # keeps rows that restate a kept column - x2 = 2 * x, or a cell whose
  # aliased indicator is implied by the kept ones - exact.
  nonest <- rep(FALSE, nrow(X))
  if (!is.null(lp[["alias_null"]])) {
    Xa <- as.matrix(X[, rownames(lp[["alias_null"]]), drop = FALSE])
    scl <- max(abs(Xa[is.finite(Xa)]), 1)
    # NA rows already predict NA; keep them out of the estimability vote
    nonest <- rowSums(abs(Xa %*% lp[["alias_null"]]) > 1e-8 * scl,
                      na.rm = TRUE) > 0
  }
  # frozen intercept-drop / rank-deficiency column set from fit time
  X <- X[, lp[["param_colnames"]], drop = FALSE]
  off <- extract_offset(tt, mfp, env)

  # Smooths: rebuild the (wiggly, fixed) split of the basis for newdata.
  # Either way the result has the wiggly columns first (in rand order)
  # and the null-space columns last, matching the fitted X layout.
  sm_parts <- list()
  for (si in lp[["smooths"]] %||% list()) {
    # Every smooth is rebuilt whatever `use_re` says, a smooth indexed
    # by a grouping factor included: brms keeps every smooth under any
    # re_formula (lp_eta_design()). So such a term still needs its
    # grouping column in newdata, and still needs a level the basis
    # knows, at re_formula = NA as much as at NULL.
    smooth_newdata_check(si, newdata, allow_new_levels)
    newdata <- smooth_newdata_levels(si, newdata, fit$frame[["data_frame"]])
    M <- smooth_basis_at(si, newdata)
    pos <- 0L
    for (r in seq_along(si$nr)) {
      Xr_new <- M[, pos + seq_len(si$nr[r]), drop = FALSE]
      pos <- pos + si$nr[r]
      sm_parts[[length(sm_parts) + 1L]] <- list(
        bk = fit$frame[["re_blocks"]][[si$block_ids[r]]],
        Xr = Xr_new
      )
    }
    if (si$nf > 0L) {
      X <- cbind(X, M[, pos + seq_len(si$nf), drop = FALSE])
    }
  }

  # mo()/mi() columns come after the smooth null-space columns, matching
  # the fitted X layout; mo values use the current simplex, mi values
  # must be supplied complete in newdata
  # gp() contributions rebuild their basis at the new positions and
  # ride the smooth-parts machinery (curve kept at population level).
  # Exact gp at unseen positions kriges: conditional-mean weights
  # K* K^-1 at the fitted kernel slot into Xr, and the conditional
  # covariance K** - K* K^-1 K*' of the unseen rows rides along in
  # `krig`, whose diagonal is `extra_var` (gp_krig_cov()). A gp(by = )
  # sub-GP reaches only the rows its multiplier is nonzero on.
  for (gi in lp[["gps"]] %||% list()) {
    Xc <- do.call(cbind, lapply(gi$exprs, function(ex) {
      as.numeric(eval(ex, newdata, env))
    }))
    bk <- fit$frame[["re_blocks"]][[gi$block_id]]
    nn <- nrow(Xc)
    w <- gp_by_mult(gi$by, newdata, env, nn)
    on <- which(w != 0)
    extra_var <- NULL
    krig <- NULL
    if (gi$type == "hsgp") {
      # dmax/center/L are the fitted scaling, so an in-sample newdata
      # row rebuilds its fitted basis row bit for bit
      Xr <- matrix(0, nn, nrow(gi$omega))
      if (length(on)) {
        Xr[on, ] <- w[on] * hsgp_basis(
          sweep(Xc[on, , drop = FALSE] / gi$dmax, 2, gi$center),
          gi$omega, gi$L)
      }
    } else {
      pos <- gi$positions
      Xr <- matrix(0, nn, nrow(pos))
      j <- match(pos_rowkey(Xc[on, , drop = FALSE]), pos_rowkey(pos))
      seen <- on[!is.na(j)]
      # an observed position is an indicator: its latent value is the
      # fitted one, with no conditional variance left
      Xr[cbind(seen, j[!is.na(j)])] <- w[seen]
      nw <- on[is.na(j)]
      if (length(nw)) {
        # in correlation units: the weights K* K^-1 do not depend on the
        # sd, and a draw whose sd underflows (a sampler's flat tail) left
        # K exactly zero and the solve singular
        th <- fit$estimates[["theta"]][bk[["theta_idx"]]]
        thc <- th
        thc[1] <- 0
        K <- unname(cs_entry("gp")$vcov(thc, bk))
        Xn <- Xc[nw, , drop = FALSE]
        # One kriging row per distinct position, copied to every row at
        # it. Rows at one position are one draw of the field, and
        # gp_krig_cov() and a difference curve rely on their weights and
        # variance being bit-identical. Computed row by row they are not
        # on an optimized BLAS: OpenBLAS's triangular solve rounds a
        # column by where it sits in the right-hand side, and a
        # difference curve stacks its two grids into one call.
        ukey <- pos_rowkey(Xn)
        uu <- which(!duplicated(ukey))
        um <- match(ukey, ukey[uu])
        Ks <- gp_cross_cov(thc, bk, Xn[uu, , drop = FALSE], pos)
        # Through K's Cholesky factor R the kriging term is P P', P = Ks
        # R^-1: the variance below, the covariance (gp_krig_cov()) and a
        # sampler's draw (gp_krig_factor()) then share one arithmetic,
        # and a pivot at a small variance does not divide one formula's
        # rounding by another's
        R <- tryCatch(gp_chol_num(K), error = function(e) NULL)
        if (!is.null(R)) {
          P <- t(backsolve(R, t(Ks), transpose = TRUE))
          Xw <- t(backsolve(R, t(P)))
          rs <- rowSums(P^2)
        } else {
          # rounding left K semi-definite, which a solve still takes
          P <- NULL
          Xw <- t(solve(K, t(Ks)))
          rs <- rowSums(Xw * Ks)
        }
        Ks <- Ks[um, , drop = FALSE]
        if (!is.null(P)) P <- P[um, , drop = FALSE]
        Xw <- Xw[um, , drop = FALSE]
        rs <- rs[um]
        Xr[nw, ] <- w[nw] * Xw
        sd2 <- exp(2 * th[1])
        reads <- gp_krig_reads(thc, bk, Xn[uu, , drop = FALSE], pos, R)
        krig <- list(rows = nw, X = Xn, w = w[nw], Xw = Xw, Ks = Ks, P = P,
                     rs = rs, theta = thc, sd2 = sd2, bk = bk,
                     reads = reads[um, , drop = FALSE])
        extra_var <- numeric(nn)
        # the clamp absorbs roundoff at a position that kriges to
        # nearly an observed one
        extra_var[nw] <- w[nw]^2 * (sd2 * pmax((1 + gp_nugget) - rs, 0))
      }
    }
    # A posterior draw evaluated here is one draw of the field: brms
    # draws the unseen positions from their joint conditional given the
    # fitted ones (brms:::.predictor_gp_new()), so a sampler sets
    # `krige_draw` and the residual is drawn jointly over the rows
    # (gp_krig_draw()).
    draw <- NULL
    if (isTRUE(fit[["krige_draw"]]) && !is.null(krig)) {
      draw <- numeric(nn)
      draw[krig$rows] <- gp_krig_draw(krig)
    }
    sm_parts[[length(sm_parts) + 1L]] <- list(
      bk = bk,
      Xr = Xr,
      extra_var = extra_var,
      krig = krig,
      draw = draw
    )
  }

  nd_mult <- function(mult_expr) {
    if (is.null(mult_expr)) return(1)
    # same type gate as fit time, so a newdata column that changed type
    # reports the type rather than a downstream all-NA column [brms#1828]
    m <- check_special_mult(eval(mult_expr, newdata, env), mult_expr, "mo/mi")
    if (anyNA(m)) {
      frm_stop("Interaction multiplier '", deparse1(mult_expr),
               "' has missing values in newdata", call. = FALSE)
    }
    m
  }
  mo_mm_nd <- NULL
  # each term's codes and multiplier at the new rows: the delta method
  # differentiates the term in its simplex as well (lp_delta_mo())
  mo_rows <- list()
  for (mi in lp[["mo"]] %||% list()) {
    m <- if (is.na(mi[["mm_col"]] %||% NA_character_)) {
      nd_mult(mi$mult_expr)
    } else {
      # a column of brms's sp model matrix, rebuilt on the new rows with
      # the fitted levels and contrasts (mo_sp_design())
      if (is.null(mo_mm_nd)) mo_mm_nd <- mo_sp_newdata(lp, newdata)
      unname(mo_mm_nd[, mi[["mm_col"]]])
    }
    cd <- mo_codes(fit, lp, mi, newdata)
    mo_rows[[length(mo_rows) + 1L]] <- list(codes = cd, m = m)
    v <- mo_col_values(fit, mi, cd) * m
    X <- cbind(X, matrix(v, ncol = 1, dimnames = list(NULL, mi$label)))
  }
  for (mt in lp[["mi"]] %||% list()) {
    v <- newdata[[mt$var]]
    # mi(x, idx = ): each row reads x on the row of newdata whose
    # index() matches its idx, among x's own rows there, as brms's
    # standata() builds idxl for new data
    if (!is.null(mt$idx_expr) && !is.null(v)) {
      v <- mi_idx_newdata(fit, mt, newdata, env)
    }
    if (is.null(v) || anyNA(v)) {
      frm_stop("mi(", mt$var, "): newdata must supply complete values",
               call. = FALSE)
    }
    X <- cbind(X, matrix(as.numeric(v) * nd_mult(mt$mult_expr),
                         ncol = 1, dimnames = list(NULL, mt$label)))
  }
  me_check_new_levels(fit, lp, newdata, allow_new_levels)
  for (mt in lp[["me"]] %||% list()) {
    v <- me_newdata_value(fit, lp, mt, newdata, env, nd_mult)
    X <- cbind(X, matrix(v, ncol = 1, dimnames = list(NULL, mt$label)))
  }
  # a draw of the latent values (`me_draw`) has the spread in eta itself
  me_parts <- if (is.null(fit[["me_draw"]])) {
    me_newdata_extra(fit, lp, newdata, env, nd_mult, nrow(X))
  }

  if (!use_re) {
    # a smooth's wiggly part is part of the curve, not a group-level
    # effect, so every smooth stays in and only the `(... | g)` blocks
    # below are left out
    return(list(X = X, off = off, re_parts = list(), sm_parts = sm_parts,
                nonest = nonest, mo_rows = mo_rows, me_parts = me_parts))
  }

  re_parts <- list()
  for (bk in fit$frame[["re_blocks"]]) {
    if (bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres")) next
    for (comp in bk[["components"]]) {
      if (comp$lp_key != linpred_key(lp[["resp"]], lp[["dpar"]])) next
      if (!is.null(comp$mm)) {
        # One re_part per MEMBER, its design already scaled by that
        # member's weight. re_eta() and re_design_matrix() both
        # accumulate over re_parts, so the weighted sum falls out with
        # no multi-membership branch of their own, and a member level
        # that is new in newdata drops to the population value the same
        # way a new level of an ordinary factor does.
        re_parts <- c(re_parts,
                      mm_newdata_parts(comp, bk, newdata, env,
                                       lp[["xlevels"]],
                      fit$frame[["predvar_map"]],
                                       allow_new_levels,
                                       fit[["new_level_pick"]]))
        next
      }
      tt2 <- stats::terms(stats::as.formula(call("~", comp$bar[[2]]),
                                            env = env))
      tt2 <- patch_predvars(tt2, fit$frame[["predvar_map"]])
      # a group-level mo() term's placeholder columns, as in the fit
      for (ph in comp$mo_re$raw) {
        for (v in intersect(strsplit(ph, ":", fixed = TRUE)[[1L]],
                            all.vars(comp$bar[[2]]))) {
          newdata[[v]] <- rep(1, nrow(newdata))
        }
      }
      newdata <- check_newdata_frame(tt2, newdata,
                                     xlev_for(lp[["xlevels"]], tt2))
      mf2 <- stats::model.frame(tt2, newdata, na.action = stats::na.pass,
                                xlev = xlev_for(lp[["xlevels"]], tt2))
      # cmc = FALSE: the term was fitted with an intercept added and
      # then removed (assemble_frame()), so it is rebuilt the same way
      if (isTRUE(comp[["cmc_intercept"]])) attr(tt2, "intercept") <- 1L
      # under the fit's contrasts, not the session's
      mm <- stats::model.matrix(
        tt2, mf2, contrasts.arg = re_contrasts_for(comp[["contrasts"]], mf2)
      )
      if (isTRUE(comp[["cmc_intercept"]])) {
        mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
      }
      # one column of an uncorrelated term over a known matrix, fitted
      # as a block of its own (gr_known_split())
      if (!is.null(comp[["col_pick"]])) {
        mm <- mm[, comp[["col_pick"]], drop = FALSE]
      }
      mo_raw <- NULL
      mo_k <- integer(0)
      if (length(comp$mo_re$cf)) {
        mo_raw <- mm * 0
        hit <- match(colnames(mm), comp$mo_re$raw)
        colnames(mm)[!is.na(hit)] <- comp$cnms[comp$mo_re$cf[hit[!is.na(hit)]]]
        # the placeholder column scaled by the term's transform at the
        # new rows' categories (lp_Z() in sample); the unscaled columns
        # are kept for the term's derivative in its simplex
        # (lp_delta_mo())
        mo_k <- integer(0)
        for (cf in comp$mo_re$cf) {
          k <- mo_re_index(lp, comp$cnms[cf])
          mo_k <- c(mo_k, k)
          mi <- lp[["mo"]][[k]]
          mo_raw[, cf] <- mm[, cf]
          mm[, cf] <- mm[, cf] *
            mo_col_values(fit, mi, mo_codes(fit, lp, mi, newdata))
        }
      }
      if (!identical(colnames(mm), comp$cnms)) {
        frm_stop("Random-effect design for `", comp$label, "` does not match ",
                 "the fitted model (columns: ",
                 paste(colnames(mm), collapse = ", "), " vs ",
                 paste(comp$cnms, collapse = ", "), ")", call. = FALSE)
      }
      # a partial re_formula keeps some columns of this term (re_view())
      if (!is.null(comp$keep_cols)) mm[, !comp$keep_cols] <- 0
      if (!is.null(comp$keep_cols) && !is.null(mo_raw)) {
        mo_raw[, !comp$keep_cols] <- 0
      }
      gvr <- group_values(comp$bar[[3]], newdata, env)
      # a field term may spell its levels itself: an spde block's are
      # mesh ROW NUMBERS, so the node has to be read as a number here
      # too, where as.character() on a double would spell node 100000
      # as "1e+05" and lose the column
      gv <- cs_levels_of(bk, gvr)
      j <- match(gv, bk[["levels"]])
      is_new <- is.na(j)
      if (!is.null(comp$by)) {
        # one by-level of a gr(g, by = f) term: a row it does not serve
        # contributes nothing here and is not an unseen level of it
        rt <- by_route_rows(bk, gv, j, newdata, env)
        mm[rt$off, ] <- 0
        if (!is.null(mo_raw)) mo_raw[rt$off, ] <- 0
        is_new <- rt$new
      }
      if (any(is_new) && !allow_new_levels) {
        # the levels as brms names them, p4_qNEW for one of g1:g2
        nl <- unique(gv[is_new])
        if (grepl(":", bk[["group_name"]] %||% "", fixed = TRUE)) {
          nb <- tryCatch(group_values_brms(comp$bar[[3]], newdata, env),
                         error = function(e) NULL)
          nl <- if (length(nb) == length(gv)) unique(nb[is_new]) else
            gsub(":", "_", nl, fixed = TRUE)
        }
        stop_new_levels(
          paste0("New levels in grouping factor `",
                 deparse1(comp$bar[[3]]), "`: ",
                 paste(nl, collapse = ", ")),
          "Use allow_new_levels = TRUE to predict them at the population level")
      }
      j <- new_level_pick_apply(fit[["new_level_pick"]], bk, gv, j, is_new)
      # new_key is the level label: two rows at the SAME unseen level
      # load one draw of its effect and two DIFFERENT unseen levels load
      # independent ones. Without it every unseen level of a block
      # shared one key, which a per-row variance cannot see and a joint
      # draw can: predict(summary = FALSE) gave three distinct new
      # groups the same effect in every replicate
      # is_new: the rows that read an unseen level of this block, which
      # a by-level's block does not share with the rows it skips
      re_parts[[length(re_parts) + 1L]] <- list(bk = bk, comp = comp,
                                                mm = mm, j = j,
                                                new_key = gv,
                                                is_new = is_new &
                                                  is.na(j),
                                                mo_raw = if (length(mo_k)) {
                                                  list(cf = comp$mo_re$cf,
                                                       k = mo_k,
                                                       M = mo_raw)
                                                })
    }
  }
  list(X = X, off = off, re_parts = re_parts, sm_parts = sm_parts,
       nonest = nonest, mo_rows = mo_rows, me_parts = me_parts)
}

#' The refusal of a grouping level the fit did not see. Classed, and the
#' level list kept apart from the remedy in `what`, because the remedy is
#' true only here: frmtmb.sample's draws methods refuse
#' `allow_new_levels = TRUE`, so they catch this and say what they can do.
#'
#' @noRd
stop_new_levels <- function(what, hint) {
  frm_stop(structure(class = c("frmtmb_new_levels", "error", "condition"),
                     list(message = paste0(what, ". ", hint), call = NULL,
                          what = what)))
}

#' Rebuild one multi-membership component's design on newdata, as one
#' `re_parts` entry per member.
#'
#' @noRd
mm_newdata_parts <- function(comp, bk, newdata, env, xlevels,
                             predvar_map, allow_new_levels, pick = NULL) {
  mms <- comp$mm
  iw <- mm_index_weights(mms, newdata, env, bk[["levels"]])
  tt2 <- stats::terms(stats::as.formula(call("~", mms$lhs), env = env))
  md <- mm_member_designs(mms, newdata, env, iw$n_members,
                          predvar_map = predvar_map,
                          xlev = xlev_for(xlevels, tt2),
                          use_model_frame = TRUE)
  # one column of an uncorrelated term over a known matrix, fitted as a
  # block of its own (gr_known_split())
  if (!is.null(comp[["col_pick"]])) {
    md$cnms <- md$cnms[comp[["col_pick"]]]
    md$designs <- lapply(md$designs, function(D) {
      D[, comp[["col_pick"]], drop = FALSE]
    })
  }
  if (!identical(md$cnms, comp$cnms)) {
    frm_stop("Multi-membership design for `", comp$label, "` does not match ",
             "the fitted model (columns: ",
             paste(md$cnms, collapse = ", "), " vs ",
             paste(comp$cnms, collapse = ", "), ")", call. = FALSE)
  }
  gv <- mm_member_values(mms, newdata, env)
  is_new <- is.na(iw$J)
  off <- NULL
  if (!is.null(comp$by)) {
    # one by-level of mm(g1, g2, by = ): a member it does not serve
    # contributes nothing here and is not an unseen level of it
    rt <- by_route_rows(bk, lapply(gv, as.character), iw$J, newdata, env)
    off <- rt$off
    is_new <- rt$new
  }
  if (any(is_new) && !allow_new_levels) {
    new <- unique(unlist(lapply(seq_along(gv), function(k) {
      as.character(gv[[k]])[is_new[, k]]
    }), use.names = FALSE))
    stop_new_levels(
      paste0("New levels in multi-membership factor `",
             mm_group_name(mms), "`: ", paste(new, collapse = ", ")),
      paste0("Use allow_new_levels = TRUE to predict those memberships ",
             "at the population level; the row's remaining members still ",
             "contribute their fitted effects"))
  }
  lapply(seq_len(iw$n_members), function(k) {
    mmk <- md$designs[[k]] * iw$W[, k]
    if (!is.null(off)) mmk[off[, k], ] <- 0
    # a partial re_formula keeps some columns of this term (re_view())
    if (!is.null(comp$keep_cols)) mmk[, !comp$keep_cols] <- 0
    # new_key names WHICH unseen level this member landed on, because a
    # row whose members carry the SAME unseen label loads one draw of
    # the block, not two independent ones (see extra_var_blocks())
    jk <- new_level_pick_apply(pick, bk, as.character(gv[[k]]),
                               iw$J[, k], is_new[, k])
    list(bk = bk, comp = comp, mm = mmk, j = jk,
         new_key = as.character(gv[[k]]),
         is_new = is_new[, k] & is.na(jk))
  })
}

#' brms's `sample_new_levels = "old_levels"` on a design: each unseen
#' level reads the seen level chosen for it, so the row takes that
#' level's fitted effect and, in a standard error, that level's
#' conditional variance instead of the block's marginal one.
#'
#' `pick` is the `old_pick` list `old_level_pick_add()` draws: the
#' chosen seen level's LABEL, keyed by grouping factor and unseen label
#' (`new_level_key()`). Keying by the grouping factor rather than by the
#' block is brms's rule: every term of `g` (`(1 | g)` in `mu` and in
#' `sigma`, both halves of `(1 + x || g)`) reads the same seen group, so
#' the new group is a group the data has. `NULL`, the usual case,
#' changes nothing.
#'
#' @noRd
new_level_pick_apply <- function(pick, bk, gv, j, is_new) {
  if (is.null(pick) || !any(is_new)) return(j)
  lab <- unlist(pick)[new_level_key(bk, gv)]
  # a label another by-level's block holds is not in this block's
  # levels, and that block does not read the row
  jj <- match(lab, as.character(bk[["levels"]]))
  hit <- is_new & !is.na(jj)
  j[hit] <- jj[hit]
  j
}

#' A grouping expression's values on some rows, as the fit's grouping
#' factor labels them. `g:h` is the INTERACTION of `g` and `h`, labeled
#' `"<g>:<h>"`, which is how the fit's `mkReTrms()` reads it; evaluated
#' as R code it is the SEQUENCE operator, and on integer or character
#' columns that gave a number sequence (with a "numerical expression has
#' 3 elements" warning) or an error, so every newdata prediction of such
#' a model failed. A row with either side missing is `NA`.
#'
#' @noRd
group_values <- function(expr, data, env) {
  if (is.call(expr) && identical(expr[[1L]], as.name(":")) &&
      length(expr) == 3L) {
    a <- as.character(group_values(expr[[2L]], data, env))
    b <- as.character(group_values(expr[[3L]], data, env))
    out <- paste(a, b, sep = ":")
    out[is.na(a) | is.na(b)] <- NA_character_
    return(out)
  }
  eval(expr, data, env)
}

#' The key of one unseen level for brms's `"old_levels"` choice: the
#' block's grouping factor and the level's label. An `NA` label (a
#' conditional-effects grid row with the group unset) is its own level
#' per row, as `extra_var_blocks()` counts it.
#'
#' @noRd
new_level_key <- function(bk, gv) {
  kv <- as.character(gv)
  na <- is.na(kv)
  kv[na] <- paste0(".na.", which(na))
  paste0(bk[["group_name"]] %||% as.character(bk[["c_idx"]][1L]), "\r",
         kv)
}

#' RE contribution to eta for one linear predictor, given the full
#' coefficient-space vector (see `coef_b`).
#'
#' @noRd
re_eta <- function(re_parts, cvec, n) {
  eta <- numeric(n)
  for (rp in re_parts) {
    bk <- rp$bk
    B <- t(matrix(cvec[bk[["c_idx"]]], nrow = bk[["dim"]]))  # levels x D
    cols <- rp$comp$offset + seq_len(rp$comp$dim)
    contrib <- rowSums(rp$mm * B[rp$j, cols, drop = FALSE])
    # only unmatched LEVELS predict at the population value; an NA in
    # the RE design data itself must propagate, not silently zero
    contrib[is.na(rp$j)] <- 0
    eta <- eta + contrib
  }
  eta
}

#' One smooth's basis at new data, in the fitted parameterization: the
#' wiggly columns first, in `rand` order, then the null-space columns.
#' Shared by prediction and conditional_smooths(), so that the curve a
#' display draws is the one the fit predicts.
#'
#' @noRd
smooth_basis_at <- function(si, newdata) {
  M <- mgcv::PredictMat(si$sm, newdata)
  if (is.null(si$U)) {
    # t2(): smooth2random() gives no rotation, only pen.ind, so the
    # split is a trans.D scaling plus the frozen column permutation
    # (see smooth_pen_order()). NULL `ord` means that identity did not
    # hold at fit time; refusing beats returning wrong numbers.
    if (is.null(si$ord)) {
      frm_stop("predict(newdata = ) is not supported for the smooth ",
               si$label, ": mgcv reported a random-effect split this ",
               "version cannot invert. In-sample fitted()/predict() work; ",
               "predict at the observed rows instead", call. = FALSE)
    }
    sweep(M, 2, si$D, `*`)[, si$ord, drop = FALSE]
  } else {
    sweep(M %*% si$U, 2, si$D, `*`)
  }
}

#' Smooth wiggly contribution to eta for one linear predictor.
#'
#' @noRd
sm_eta <- function(sm_parts, cvec) {
  eta <- 0
  for (sp in sm_parts) {
    eta <- eta + drop(sp$Xr %*% cvec[sp$bk[["c_idx"]]])
  }
  eta
}

#' @rdname frmtmb-extension-api
#' @export
eval_dpars <- function(fit, b = fit$estimates[["b"]]) {
  # the chokepoint every prediction, fitted value, residual and
  # simulated draw passes through, so one guard covers them all. A
  # posterior draw has real parameters written in and drops the marker
  # (draws_fit_at), so the draws surface is unaffected.
  require_fitted(fit, "predict() / fitted() / residuals() / simulate()")
  est <- fit$estimates
  if (!is.null(b)) b <- expand_b(fit$frame, b, est[["theta"]])
  out <- list()
  for (lp in fit$frame[["linpreds"]]) {
    if (!is.null(lp[["nl_body"]])) {
      ev <- c(out[[lp[["resp"]]]][c(lp[["nl_pars"]], lp[["nl_dpar_refs"]])],
              lp[["data_list"]], ps_env(lp, est, b))
      eta <- eval(lp[["nl_body"]], ev, ad_overload_env(lp[["nl_env"]],
        lp[["nl_body"]]))
      out[[lp[["resp"]]]][[lp[["dpar"]]]] <- lp[["link"]]$linkinv(eta)
      next
    }
    eta <- if (ncol(lp[["X"]])) {
      drop(as.matrix(patch_mo_cols(fit, lp, lp[["X"]]) %*%
                       est[[lp[["par"]]]][lp[["idx"]]]))
    } else {
      # the design's rows: a subset() response has fewer than the frame
      numeric(nrow(lp[["X"]]))
    }
    # `b = NULL` is documented to drop the random-effect contribution,
    # and dropping it means not forming the product at all: a sparse
    # matrix times NULL sends Matrix's S4 dispatch into a recursion that
    # ends in "evaluation nested too deeply", on every model with a
    # block rather than only on unusual ones
    if (!is.null(lp[["Z"]]) && !is.null(b)) {
      eta <- eta + as.numeric(lp_Z(fit, lp) %*% b)
    }
    if (!is.null(lp[["offset"]])) eta <- eta + lp[["offset"]]
    out[[lp[["resp"]]]][[lp[["dpar"]]]] <- lp[["link"]]$linkinv(eta)
  }
  for (r in names(out)) out[[r]] <- with_shared_nu(fit, r, out[[r]])
  out
}

#' The one `nu` of a Student-t `rescor` model, at the fit's estimates.
#' It is an intercept-only dpar carried by the first response
#' (`rescor_share_nu()`), or `NULL` in any other model.
#'
#' @noRd
rescor_shared_nu <- function(fit) {
  carrier <- fit$spec[["rescor_nu"]]
  if (is.null(carrier)) return(NULL)
  lp <- fit$frame[["linpreds"]][[linpred_key(carrier, "nu")]]
  as.numeric(lp[["link"]]$linkinv(fit$estimates[[lp[["par"]]]][lp[["idx"]]]))
}

#' One response's dpar values with the shared `nu` of a Student-t
#' `rescor` model filled in, for a response that does not carry it.
#' Every response's marginal is a Student-t with that same `nu`, so a
#' simulator or a moment of the response reads the shared value.
#'
#' @noRd
with_shared_nu <- function(fit, resp, dpv) {
  carrier <- fit$spec[["rescor_nu"]]
  if (is.null(carrier) || identical(resp, carrier) ||
        !is.null(dpv[["nu"]])) {
    return(dpv)
  }
  dpv[["nu"]] <- rescor_shared_nu(fit)
  dpv
}

#' Sparse RE design (`n x n_c`) for the newdata delta method, columns at
#' global coefficient-space positions.
#'
#' @noRd
re_design_matrix <- function(re_parts, n, q) {
  ii <- integer(0); jj <- integer(0); xx <- numeric(0)
  for (rp in re_parts) {
    bk <- rp$bk
    D <- bk[["dim"]]
    ok <- which(!is.na(rp$j))
    for (k in seq_len(rp$comp$dim)) {
      ii <- c(ii, ok)
      jj <- c(jj, bk[["c_idx"]][(rp$j[ok] - 1L) * D + rp$comp$offset + k])
      xx <- c(xx, rp$mm[ok, k])
    }
  }
  Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(n, q))
}

#' Jacobians of the coefficient-space expansion: `d cvec/d b` (sparse)
#' and `d cvec/d theta` for the rr loading parameters (finite
#' differences on `expand_b`).
#'
#' `d cvec/d b` is the identity for most blocks, but NOT for the two
#' whose coefficients are a function of the parameters rather than the
#' parameters themselves. An `rr` block expands through its loadings.
#' An `esicar` block is centered per connected component, so its entry
#' is the projection `P` that its structure's `expand$jacobian` builds
#' (`car_center_jacobian()`); pairing
#' `Z` with `b` through the identity there put the inert component
#' means into every standard error, exactly `con_sd^2` of variance that
#' the field the predictor sees does not have.
#'
#' An exact `gp()` block expands through `sd L(theta)`, dense in `b`, and
#' its `theta` columns are `gp_field_dtheta()`'s. A cubic in its positions
#' per call, so a fit that has one keeps the result for its estimates.
#'
#' The name is historical: rr was the first block that needed this.
#'
#' @noRd
rr_jacobians <- function(fit) {
  frame <- fit$frame
  est <- fit$estimates
  cache <- fit$cache
  memo <- if (is.environment(cache)) cache$gp_jacobians
  if (!is.null(memo) && identical(memo$theta, est[["theta"]]) &&
        identical(memo$b, est[["b"]])) {
    return(memo$val)
  }
  has_gp <- FALSE
  ii <- integer(0); jj <- integer(0); xx <- numeric(0)
  th_cols <- list()
  for (bk in frame[["re_blocks"]]) {
    if (bk[["covstruct"]] == "gp") {
      has_gp <- TRUE
      th <- est[["theta"]][bk[["theta_idx"]]]
      m <- length(bk[["b_idx"]])
      ii <- c(ii, rep(bk[["c_idx"]], times = m))
      jj <- c(jj, rep(bk[["b_idx"]], each = m))
      J <- sd_floored(th[1]) * gp_factor(th, bk)
      xx <- c(xx, as.vector(J))
      dth <- gp_field_dtheta(est[["b"]][bk[["b_idx"]]], th, bk)
      for (k in seq_along(th)) {
        dvec <- numeric(frame[["n_c"]])
        dvec[bk[["c_idx"]]] <- as.vector(J %*% dth[, k])
        th_cols[[length(th_cols) + 1L]] <- list(j = bk[["theta_idx"]][k],
                                                dvec = dvec)
      }
    } else if (bk[["covstruct"]] == "rr") {
      L <- rr_loadings(est[["theta"]][bk[["theta_idx"]]], bk[["dim"]],
        bk[["rank"]])
      for (l in seq_len(bk[["n_levels"]])) {
        rows <- bk[["c_idx"]][(l - 1L) * bk[["dim"]] + seq_len(bk[["dim"]])]
        cols <- bk[["b_idx"]][(l - 1L) * bk[["rank"]] + seq_len(bk[["rank"]])]
        ii <- c(ii, rep(rows, times = bk[["rank"]]))
        jj <- c(jj, rep(cols, each = bk[["dim"]]))
        xx <- c(xx, as.vector(L))
      }
      for (j in bk[["theta_idx"]]) {
        h <- 1e-6 * max(1, abs(est[["theta"]][j]))
        tp <- est[["theta"]]; tp[j] <- tp[j] + h
        tn <- est[["theta"]]; tn[j] <- tn[j] - h
        dvec <- (expand_b(frame, est[["b"]], tp) -
                   expand_b(frame, est[["b"]], tn)) / (2 * h)
        th_cols[[length(th_cols) + 1L]] <- list(j = j, dvec = dvec)
      }
    } else if (block_expands(bk)) {
      # d(P b)/d b = P, the structure's fixed map (per connected
      # component for esicar). The same predicate expand_b() branches
      # on, so the Jacobian cannot describe a different expansion than
      # the one it differentiates.
      ex <- cs_entry(bk[["covstruct"]])[["expand"]]
      if (isTRUE(ex[["uses_theta"]])) {
        pj <- ex[["jacobian"]](bk, est[["theta"]][bk[["theta_idx"]]])
        for (j in bk[["theta_idx"]]) {
          h <- 1e-6 * max(1, abs(est[["theta"]][j]))
          tp <- est[["theta"]]; tp[j] <- tp[j] + h
          tn <- est[["theta"]]; tn[j] <- tn[j] - h
          dvec <- (expand_b(frame, est[["b"]], tp) -
                     expand_b(frame, est[["b"]], tn)) / (2 * h)
          th_cols[[length(th_cols) + 1L]] <- list(j = j, dvec = dvec)
        }
      } else {
        pj <- ex[["jacobian"]](bk)
      }
      ii <- c(ii, bk[["c_idx"]][pj$i])
      jj <- c(jj, bk[["b_idx"]][pj$j])
      xx <- c(xx, pj$x)
    } else {
      ii <- c(ii, bk[["c_idx"]])
      jj <- c(jj, bk[["b_idx"]])
      xx <- c(xx, rep(1, length(bk[["b_idx"]])))
    }
  }
  val <- list(Jb = Matrix::sparseMatrix(i = ii, j = jj, x = xx,
                                        dims = c(frame[["n_c"]],
                                                 length(est[["b"]]))),
              th_cols = th_cols)
  if (has_gp && is.environment(cache)) {
    cache$gp_jacobians <- list(theta = est[["theta"]], b = est[["b"]],
                               val = val)
  }
  val
}

#' Rows at one unseen position, made one row again after a product.
#'
#' `Zc` holds them identical, and a product with them does not: OpenBLAS rounds
#' a row by where it sits in the matrix, and a difference curve stacks two grids
#' and relies on their cancelling exactly (`gp_krig_cov()`).
#'
#' @noRd
gp_rows_alike <- function(M, krig) {
  if (is.null(krig)) return(M)
  key <- paste(pos_rowkey(krig$X), krig$w)
  first <- krig$rows[match(key, key)]
  M[krig$rows, ] <- M[first, , drop = FALSE]
  M
}

#' How far an unseen position's law reads each length scale that no two
#' fitted positions differ along (gp_flat_scales()): one row per position in
#' `Xu`, one column per such scale, named by its place in `theta`, or NULL
#' where the block has none.
#'
#' The likelihood does not depend on such a length scale, and the law at a
#' position off the fitted plane does. As the scale runs from 0 to infinity
#' the mean there goes from 0 to the fitted field's, and the variance falls
#' by the share of it the fitted field then explains. The entry is the root
#' of that share, so it is 0 at a position on the plane, and near 0 where
#' another dimension's distance already cuts the row off from the data. A
#' derivative at the estimate does not do: ten length scales out it is 0,
#' and at a longer length scale the same row reads the data.
#'
#' @noRd
gp_krig_reads <- function(theta, blk, Xu, pos, R) {
  j <- gp_flat_scales(list(blk))
  if (!length(j)) return(NULL)
  out <- vapply(match(j, blk[["theta_idx"]]), function(k) {
    off <- if (isTRUE(blk[["gp_iso"]])) rep(TRUE, nrow(Xu)) else {
      Xu[, k - 1L] != pos[1L, k - 1L]
    }
    if (is.null(R)) return(as.numeric(off))
    theta[k] <- gp_far_log
    Ks <- gp_cross_cov(theta, blk, Xu, pos)
    off * sqrt(colSums(backsolve(R, t(Ks), transpose = TRUE)^2))
  }, numeric(nrow(Xu)))
  matrix(out, nrow(Xu), dimnames = list(NULL, j))
}

# A log length scale that stands for infinity, and its negative for 0: the
# square of its exponential is still a double.
gp_far_log <- 300

#' The length scales of gp_flat_scales() that the fit has no standard error
#' for, as positions in `theta`. A prior on the length scale determines it.
#' Where the field's own sd is at 0 the prediction does not depend on them.
#' The sd is asked and not the length scale's reason: the standard-error
#' check reads "boundary" for the length scale in both cases.
#'
#' @noRd
gp_lost_scales <- function(fit, blocks = fit$frame[["re_blocks"]]) {
  blocks <- Filter(function(bk) length(gp_flat_scales(list(bk))) > 0L,
                   blocks %||% list())
  lost <- if (length(blocks)) sdr_of(fit)$se_lost
  if (!length(lost)) return(integer(0))
  om <- outer_par_map(fit)
  why <- lost[match(om$names[om$comp == "theta"], names(lost))]
  zero <- vapply(blocks, function(bk) {
    why[bk[["theta_idx"]][1L]] %in% "boundary"
  }, NA)
  flat <- gp_flat_scales(blocks[!zero])
  flat[!is.na(why[flat])]
}

#' The delta method's columns for one block's curve, whatever `Zc` the
#' caller holds over the block's coefficients. A smooth or `hsgp()`
#' coefficient is its `b` entry. An exact `gp()` coefficient goes through
#' `d cvec / d b` and has `theta` columns of its own.
#'
#' Those columns hold the kriging weights at the fitted kernel, so a length
#' scale the data do not determine has a column of 0 at an unseen position
#' too. Its column there is how far the row's law moves with it
#' (gp_krig_reads()), and jc_nonest() finds that the row has no standard
#' error. The covariance is 0 along a lost parameter, so the column adds
#' nothing to a variance.
#'
#' @noRd
sm_delta_cols <- function(object, A, coef_pos, Zc, bk, b_pos, th_pos, rrj,
                          krig = NULL) {
  if (block_b_positionwise(bk)) {
    return(list(A = Matrix::cbind2(A, Zc),
                coef_pos = c(coef_pos, b_pos[bk[["b_idx"]]])))
  }
  rrj <- rrj %||% rr_jacobians(object)
  A <- Matrix::cbind2(A, gp_rows_alike(
    as.matrix(Zc %*% rrj$Jb[bk[["c_idx"]], bk[["b_idx"]], drop = FALSE]), krig))
  coef_pos <- c(coef_pos, b_pos[bk[["b_idx"]]])
  lost <- if (!is.null(krig$reads)) gp_lost_scales(object, list(bk))
  for (tc in rrj$th_cols) {
    if (!tc$j %in% bk[["theta_idx"]]) next
    col <- gp_rows_alike(as.matrix(Zc %*% tc$dvec[bk[["c_idx"]]]), krig)
    if (tc$j %in% lost) {
      col[krig$rows, ] <- sqrt(krig$sd2) * abs(krig$w) *
        krig$reads[, as.character(tc$j)]
    }
    A <- Matrix::cbind2(A, col)
    coef_pos <- c(coef_pos, th_pos[tc$j])
  }
  list(A = A, coef_pos = coef_pos)
}

#' @rdname frmtmb-extension-api
#' @export
single_response <- function(fit, what) {
  # pp_mixture(resp = ): one response of a multivariate mixture
  pick <- fit[["resp_pick"]]
  if (!is.null(pick)) return(fit$spec$responses[[pick]])
  if (length(fit$spec$responses) > 1) {
    frm_stop(what, " is not supported yet for multivariate fits",
             call. = FALSE)
  }
  fit$spec$responses[[1]]
}

#' Whether the family's response mean is just the mu dpar. All the
#' built-in identity-mean families spell their `mean_fn` as `dpars$mu`, so
#' the structural check is exact for them and conservative (general
#' path) for custom families.
#'
#' @noRd
mean_is_mu <- function(fam) {
  # a family that declares no mean has no mean: reading its absence as
  # "the mean is mu" reported a race model's drift as its fitted value
  # rate_mean() is mu itself when there is no rate(); a response that
  # carries one is sent through the mean by has_rate()
  mf <- fam[["post"]]$mean_fn
  # a reparameterized family (fam_reparam()) keeps the inner mean, and
  # its translation leaves mu as it is
  mf <- attr(mf, "frmtmb_inner") %||% mf
  !is.null(mf) &&
    (identical(body(mf), quote(dpars[["mu"]])) ||
       identical(body(mf), quote(rate_mean(dpars, aterms))))
}

#' Whether a response carries `trunc()` bounds, from the spec (the stored
#' expressions) rather than from evaluated values.
#'
#' @noRd
has_trunc <- function(rspec) {
  any(c("trunc_lb", "trunc_ub") %in% names(rspec$aterms))
}

#' Whether a response carries brms's `rate()`, under which the expected
#' count is `mu` times the exposure rather than `mu`.
#'
#' @noRd
has_rate <- function(rspec) {
  "rate" %in% names(rspec$aterms)
}

# Addition-term values (trials, se, trunc bounds, ...) re-evaluated on
# new data, for the expected-response prediction path. Terms the family
# mean cannot use (censoring, structural flags) are skipped; trials, se
# and the truncation bounds must evaluate because omitting them silently
# changes the mean.
#' An addition term as the user wrote it, for error messages.
#'
#' @noRd
aterm_label <- function(nm, ex) {
  switch(nm,
    trunc_lb = paste0("trunc(lb = ", deparse1(ex), ")"),
    trunc_ub = paste0("trunc(ub = ", deparse1(ex), ")"),
    cens_y2 = paste0("cens(<code>, ", deparse1(ex), ")"),
    # vint(a, b) is stored one argument per aterm as vint1, vint2, ...
    paste0(sub("[0-9]+$", "", nm), "(", deparse1(ex), ")")
  )
}

#' A custom family's `lpdf`/`mean_fn` reads its `vint()`/`vreal()` payload
#' out of aterms, so an omitted one is not a missing covariate but a
#' missing argument: the family returns a zero-length prediction.
#'
#' A term registered by another package is the same thing under another
#' name, so it is required here for the same reason.
#'
#' @noRd
is_custom_data_aterm <- function(nm) {
  grepl("^v(int|real)[0-9]+$", nm) || !is.null(registered_aterm_of(nm))
}

#' The addition terms no prediction on newdata evaluates, as brms fills
#' or ignores them in post-processing: `cens()` and `weights()` (brms's
#' `validate_newdata()` fills both), `mi()`, the `se_sigma` flag, which
#' is copied from the spec, a `thres()` count, which lives on the family
#' once the fit is made, and `subset()` and `index()`, which choose rows
#' and reach no density.
#'
#' @noRd
newdata_unread_aterms <- c("cens", "cens_y2", "se_sigma", "mi", "mi_sd",
                           "weights", "thres", row_aterms)

#' An addition term's value on rows the fit did not see, coded as the
#' frame coded it: `thres(gr = )` as the fit's group codes, a value
#' whose coding depends on its levels through the table the frame kept
#' (`aterm_code_table()`), a registered term otherwise through the
#' coercion its package registered, anything else as a number.
#'
#' A coercion handed newdata alone codes it by newdata's own levels: a
#' `dec()` factor releveled, or given as character, swapped the two
#' boundaries, and one value alone (a one-row newdata) was refused for
#' holding one level.
#'
#' @noRd
aterm_coerce <- function(nm, v, rspec) {
  if (nm == "thres_gr") return(thres_newdata_codes(rspec$family, v))
  reg_at <- registered_aterm_of(nm)
  tab <- rspec[["aterm_codes"]][[nm]]
  if (!is.null(tab) && aterm_is_labelled(v)) {
    return(aterm_code_lookup(v, tab, aterm_label(nm, rspec$aterms[[nm]])))
  }
  as.numeric(if (is.null(reg_at)) v else reg_at$coerce(v))
}

#' Whether an addition term's raw value is coded by its levels rather
#' than by its values: a factor for any term (`as.numeric()` gives level
#' codes), and a character or logical vector for a registered term,
#' whose coercion may build levels from whatever values it is handed
#' (frmtmb.eam's `ddm_coerce_dec()` does).
#'
#' @noRd
aterm_level_coded <- function(v, reg_at) {
  is.factor(v) || (!is.null(reg_at) && (is.character(v) || is.logical(v)))
}

#' Whether a value is labels (a factor, character or logical vector),
#' which a term the fit coded by its levels reads through its table
#' however newdata spells them: a factor-coded term given `"hi"` as
#' character became `NA` through `as.numeric()`.
#'
#' @noRd
aterm_is_labelled <- function(v) {
  is.factor(v) || is.character(v) || is.logical(v)
}

#' The value-to-number table of a level-coded term, from its raw values
#' and what the frame coded them as.
#'
#' @noRd
aterm_code_table <- function(raw, coded) {
  key <- as.character(raw)
  keep <- !is.na(key) & !duplicated(key)
  list(key = key[keep], value = as.numeric(coded)[keep])
}

#' A level-coded term on new rows, read through the fit's table. A value
#' the fit never saw has no code, so it is refused by name.
#'
#' @noRd
aterm_code_lookup <- function(v, tab, label) {
  key <- as.character(v)
  i <- match(key, tab$key)
  bad <- unique(key[is.na(i) & !is.na(key)])
  if (length(bad)) {
    frm_stop("Addition term ", label, " holds value(s) ",
             paste0("'", bad, "'", collapse = ", "), " the fit did not ",
             "see, so they have no code; the fit saw ",
             paste0("'", tab$key[seq_len(min(10L, length(tab$key)))], "'",
                    collapse = ", "),
             if (length(tab$key) > 10L) ", ...", call. = FALSE)
  }
  as.numeric(tab$value[i])
}

#' Whether an addition term's value `v` on `newdata` has more than one
#' element but reads no column of `newdata`, so its elements cannot be
#' newdata's rows: `vreal(rep_len(c(1, 3), 120))` on a 120-row fit.
#'
#' @noRd
aterm_rowless <- function(ex, v, newdata) {
  NROW(v) > 1L && !length(intersect(all.vars(ex), names(newdata)))
}

#' A value that reads no column of `newdata` and has one distinct
#' element is that element: `vreal(rep(2, 120))` is the constant 2 on
#' any rows, where `aterm_rowless()` would refuse it.
#'
#' @noRd
aterm_scalar <- function(ex, v, newdata) {
  if (is.null(v) || is.matrix(v) || length(v) < 2L ||
        length(intersect(all.vars(ex), names(newdata)))) {
    return(v)
  }
  if (length(unique(v)) == 1L) v[1L] else v
}

#' Re-evaluate a response's addition terms on new data. Every post-fit
#' path that hands newdata rows to a family's mean, simulator or density
#' takes its terms from here, all of them, so that none of them is left
#' to a family default. A term the family needs must evaluate, because
#' dropping it silently changes the answer; any other term is dropped
#' with a warning.
#'
#' @noRd
aterms_for_newdata <- function(rspec, newdata) {
  skip <- newdata_unread_aterms
  # rate() scales the mean, so a row without its exposure has none, as
  # brms says ("can neither be found in 'data' nor in 'data2'")
  need <- c("trials", "se", "trunc_lb", "trunc_ub", "rate")
  nd_n <- nrow(newdata)
  av <- list()
  for (nm in setdiff(names(rspec$aterms), skip)) {
    ex <- rspec$aterms[[nm]]
    if (nm == "thres_gr") {
      # the group's thresholds are what a category probability is made
      # of, so a row without its group has no prediction at all
      v <- tryCatch(eval(ex, newdata, rspec$formula_env),
                    error = function(e) NULL)
      if (is.null(v) || !length(v) %in% c(1L, nd_n %||% length(v))) {
        frm_stop("Addition term thres(gr = ", deparse1(ex), ") could not ",
                 "be evaluated on newdata: the fit has one threshold ",
                 "vector per level of ", deparse1(ex), ", so newdata ",
                 "needs that variable", call. = FALSE)
      }
      av[[nm]] <- rep_len(thres_newdata_codes(rspec$family, v),
                          nd_n %||% length(v))
      next
    }
    v <- tryCatch(
      aterm_coerce(nm, eval(ex, newdata, rspec$formula_env), rspec),
      error = function(e) e
    )
    if (inherits(v, "error")) {
      # with every variable present the failure is the value's own (a
      # coercion's refusal, a value the fit never saw), and its message
      # is the one that says what is wrong
      if (!length(setdiff(all.vars(ex), names(newdata)))) {
        msg <- conditionMessage(v)
        lead <- paste0("Addition term ", aterm_label(nm, ex))
        # the table lookup already names the term; say it once
        frm_stop(if (startsWith(msg, lead)) msg else {
          paste0(lead, " on newdata: ", msg)
        }, call. = FALSE)
      }
      v <- NULL
    }
    v <- aterm_scalar(ex, v, newdata)
    # a bound the model frame supplied but newdata did not can still
    # resolve in the formula environment, to the FITTED rows; the length
    # check catches that rather than silently pairing the wrong bounds
    if (!is.null(v) && !is.null(nd_n) && !length(v) %in% c(1L, nd_n)) {
      v <- NULL
    }
    # a value that reads no column of newdata cannot follow its rows: it
    # is the fitted rows' values, and a length that matches newdata's is
    # a coincidence
    rowless <- !is.null(v) && aterm_rowless(ex, v, newdata)
    if (rowless) v <- NULL
    # an addition term reads newdata alone, as it read the data alone at
    # the fit: a variable newdata lacks must not resolve in the formula
    # environment (check_aterm_data_vars())
    if (length(setdiff(all.vars(ex), names(newdata)))) v <- NULL
    if (is.null(v)) {
      label <- aterm_label(nm, ex)
      missed <- setdiff(all.vars(ex), names(newdata))
      if (nm %in% need || is_custom_data_aterm(nm)) {
        frm_stop("Addition term ", label, " could not be evaluated on ",
                 "newdata",
                 if (length(missed)) {
                   paste0(": newdata has no column ",
                          paste(missed, collapse = ", "))
                 } else if (rowless) {
                   paste0(": it reads no column of newdata, so its values ",
                          "are the fitted rows' and not newdata's, even ",
                          "when newdata is the fitted data. Leave newdata ",
                          "out to predict the fitted rows, or write the ",
                          "term as a column of the data")
                 } else "",
                 if (!rowless || length(missed)) "; supply the variable",
                 call. = FALSE)
      }
      # anything else is dropped, but never silently: an aterm the
      # family reads and this function omits is a wrong prediction
      frm_warning("Addition term ", label, " could not be evaluated on ",
                  "newdata and is omitted from the prediction",
                  if (length(missed)) {
                    paste0(" (newdata has no column ",
                           paste(missed, collapse = ", "), ")")
                  } else if (rowless) {
                    " (it reads no column of newdata)"
                  } else "",
                  call. = FALSE)
    }
    # the frame's own check, repeated for newdata's exposure: a zero or
    # negative one gives a non-positive expected count, and brms
    # refuses it ("Rate denomiators should be positive.")
    if (nm == "rate" && any(v <= 0, na.rm = TRUE)) {
      frm_stop("rate(", deparse1(ex), ") on newdata: rate denominators ",
               "should be positive", call. = FALSE)
    }
    if (!is.null(v)) av[[nm]] <- v
  }
  if (!is.null(rspec$aterms[["se_sigma"]])) {
    av[["se_sigma"]] <- rspec$aterms[["se_sigma"]]
  }
  av
}

#' Every dpar of one response on the scale the DENSITY consumes, which
#' is the link inverse of its linear predictor.
#'
#' Not the same thing as `frm_linpred(type = "response", dpar = )` any more:
#' a family may declare a REPORTING scale for a dpar (a mixture's
#' mixing weights are a softmax over the component predictors, and the
#' predictor itself is not a probability), and feeding a reported value
#' back to `lpdf`, `sim` or `mean_fn` would apply the transform twice.
#' Every consumer that hands dpar values to the family goes through
#' here; only the user-facing `predict()` surface reports.
#'
#' @noRd
dpars_natural <- function(fit, rspec, newdata, re_formula,
                          allow_new_levels = FALSE) {
  rn <- rspec$resp_name
  dp <- list()
  for (dnm in resp_lp_dpars(fit, rspec)) {
    lp <- fit$frame[["linpreds"]][[linpred_key(rn, dnm)]]
    eta <- frm_linpred(fit, newdata = newdata, dpar = dnm, resp = rn,
                       re_formula = re_formula, type = "link",
                       allow_new_levels = allow_new_levels)
    dp[[dnm]] <- as.vector(lp[["link"]]$linkinv(eta))
  }
  with_shared_nu(fit, rn, dp)
}

#' `y | se(s)` without `sigma = TRUE`: the residual standard deviation
#' beyond the known `s` is not in the density at all - `resid_sd()`
#' returns `s` alone and the dpar is mapped out at the link-scale zero.
#' `sigma()` has always reported that as 0; `frm_linpred(dpar = "sigma")`
#' reported the log link's inverse of the mapped-out coefficient, 1,
#' which reads as an estimate of a parameter the model does not have.
#'
#' The dpar this applies to is the one the FAMILY says `se()` replaces,
#' so a family that declares `se_dpar = "tau"` reports `tau` the same
#' way, and one that declares `se_dpar = NA` has no such dpar.
#'
#' @noRd
se_unused_sigma <- function(rspec, dpar) {
  repl <- family_se_dpar(rspec$family)
  !is.null(repl) && !is.na(repl) && identical(dpar, repl) &&
    !is.null(rspec$aterms[["se"]]) &&
    !isTRUE(rspec$aterms[["se_sigma"]])
}

#' A family's reporting transform for one dpar, or NULL when the dpar
#' reports on its own natural scale (which is every dpar of every
#' built-in family except a mixture's `theta`).
#'
#' @noRd
dpar_report_hook <- function(fam, dpar, rspec = NULL) {
  if (!is.null(rspec) && se_unused_sigma(rspec, dpar)) {
    zero <- function(dpars, dnm) 0 * dpars[[dnm]]
    return(list(dpars = dpar, value = zero, deriv = zero))
  }
  h <- fam[["post"]][["dpar_response"]]
  if (is.null(h) || !dpar %in% h[["dpars"]]) return(NULL)
  h
}

#' Expected response over all dpars: the family mean at predicted dpar
#' values (`fitted()`'s convention, extended to newdata and `re_formula`).
#'
#' @noRd
predict_mean_response <- function(fit, rspec, newdata, re_formula,
                                  allow_new_levels) {
  fam <- rspec$family
  rn <- rspec$resp_name
  if (is.null(newdata) && is.null(re_formula)) {
    # exactly fitted(): dpars at the estimates, conditional on the modes
    dp <- autocor_mean_dpars(fit, rn, eval_dpars(fit)[[rn]])
    out <- response_mean(fam, dp, fit$frame[["aterm_values"]][[rn]])
    return(napred(fit, out))
  }
  ac <- fit$frame[["autocor"]][[rn]]
  if (autocor_is_seam(ac)) {
    if (!is.null(newdata)) {
      # newdata over the rows of the term's matrix, as brms takes it:
      # the term's mean over them, at newdata's mu (a counterfactual on
      # the same units)
      acn <- autocor_seam_for_newdata(fit, ac, rspec, newdata,
                                      "A prediction")
      dp <- dpars_natural(fit, rspec, newdata, re_formula,
                          allow_new_levels)
      dp[["mu"]] <- autocor_seam_mean(acn, autocor_seam_theta(fit, ac),
                                      dp[["mu"]], dp[["sigma"]])
      return(response_mean(fam, dp, aterms_for_newdata(rspec, newdata)))
    }
    # the fitted rows under re_formula: the term's mean reads every
    # row's mu, so it is taken on the kept rows and padded after
    keep <- !is.na(napred(fit, rep(1, fit$frame[["n_obs"]])))
    dp <- lapply(dpars_natural(fit, rspec, NULL, re_formula,
                               allow_new_levels), function(v) {
      if (length(v) == length(keep)) v[keep] else v
    })
    dp <- autocor_mean_dpars(fit, rn, dp)
    return(napred(fit, response_mean(fam, dp,
                                     fit$frame[["aterm_values"]][[rn]])))
  }
  dp <- dpars_natural(fit, rspec, newdata, re_formula, allow_new_levels)
  av <- if (is.null(newdata)) {
    # in-sample dpar predictions come back napredict-ed; pad the
    # per-observation aterm values the same way (a no-op under na.omit)
    lapply(fit$frame[["aterm_values"]][[rn]], function(v) {
      if (is.numeric(v) && length(v) == fit$frame[["n_obs"]]) {
        napred(fit, v)
      } else {
        v
      }
    })
  } else {
    aterms_for_newdata(rspec, newdata)
  }
  response_mean(fam, dp, av)
}

#' Arguments `predict()` used to take, or that brms takes and a point
#' estimate cannot answer.
#'
#' The two retired spellings are named here rather than left to the
#' generic unknown-argument message because both were live in 0.57.0:
#' one of them silently changed the answer, and the other silently did
#' not.
#'
#' @noRd
predict_retired <- c(
  re.form = paste("lme4's spelling, no longer accepted. brms is the",
                  "tiebreaker on a name, so this setting is",
                  "`re_formula` here as it is in brms. Pass",
                  "re_formula ="),
  allow.new.levels = paste("lme4's spelling, no longer accepted. brms",
                           "spells it `allow_new_levels`, and so does",
                           "this. Pass allow_new_levels ="),
  ndraws = paste("frm_linpred() evaluates one parameter vector, so",
                 "there is nothing to thin. predict() SIMULATES and",
                 "takes ndraws; on posterior draws,",
                 "frmtmb.sample's posterior_linpred() takes it too"),
  draw_ids = paste("a maximum likelihood fit has no draws to index.",
                   "frmtmb.sample's posterior_linpred() takes draw_ids"),
  sort = "there is no draws dimension here to sort against",
  summary = paste("the return value is one number per row and there is",
                  "nothing behind it to summarize. fitted() is the",
                  "expected response in brms's summary shape"),
  robust = "a median over draws needs draws",
  probs = paste("quantiles of a linear predictor need draws. Use",
                "se.fit = TRUE here, or fitted() for brms's",
                "quantile columns"),
  nlpar = paste("a non-linear parameter is reached through `dpar` in",
                "this package"),
  transform = paste("the scale is chosen with `type` here:",
                    "type = \"response\" is brms's default scale and",
                    "type = \"link\" is this one's")
)

#' Predictions from a frmtmb fit
#'
#' @param object A `frmtmb_fit`.
#' @param newdata Optional data frame to predict on. Defaults to the
#'   training data.
#' @param type `"link"` for the linear predictor, `"response"` for the
#'   expected response (which equals [fitted()] on the training data;
#'   for zero-inflated, hurdle, and similar families this is the
#'   response mean, not the `mu` dpar). When `dpar` is given,
#'   `"response"` is that dpar on its natural scale. The glmmTMB
#'   spellings `"conditional"` (the `mu` dpar on its natural scale),
#'   `"zprob"`/`"zlink"` (the zero-inflation/hurdle probability on the
#'   response/link scale), and `"disp"` (the dispersion dpar) are
#'   accepted as aliases.
#' @param dpar Which distributional parameter to predict; defaults to the
#'   family's first location parameter (`"mu"` for most families).
#' @section Truncated responses:
#' For a response with `trunc()` bounds, `type = "response"` (and
#' [fitted()]) report the truncated mean `E[Y | lb <= Y <= ub]`, matching
#' the likelihood the model was fitted with. Predictions of a
#' distributional parameter (`type = "link"`, `dpar = `, or
#' `type = "conditional"`) stay **untruncated**: they are statements
#' about the latent parameter, not about the observed, truncated
#' response. Bounds are re-evaluated on `newdata` the same way `trials()`
#' and `se()` are: a literal bound carries over unchanged, and a bound
#' given as a variable must be a column of `newdata` of the right length.
#' @section Ordinal responses:
#' `cumulative()`, `sratio()`, `cratio()` and `acat()` have no mean on
#' the response scale, so `type = "response"` (and its alias
#' `type = "conditional"`) returns an `n x K` matrix of category
#' probabilities instead of a vector - the brms `fitted()` convention -
#' with the response's own factor levels as column names. The rows sum
#' to one. `cs()` category-specific terms are honored: they enter each
#' threshold separately and are re-evaluated on `newdata`.
#'
#' [fitted()] returns the same matrix, so the usual
#' `frm_linpred(type = "response") == fitted()` identity holds here too.
#'
#' `type = "link"` (the default) and `dpar = "mu"` still give the latent
#' linear predictor, which is where the fixed-effect coefficients live
#' and where `se.fit` is available. `se.fit` on the response scale is
#' refused: the prediction is a K-vector per row, not one number.
#' `emmeans` and `insight::get_predicted()` stay on that latent scale,
#' which is the `mode = "latent"` convention for `clm`-like models.
#'
#' `type = "conditional"` is glmmTMB's name for the conditional MEAN, so
#' it gives the category probabilities here too rather than the linear
#' predictor: an ordinal response has no mean, and answering a question
#' about a mean with a latent predictor is the confusion this section
#' exists to remove. Ask for the predictor by name (`type = "link"`, or
#' `dpar = "mu"`) when that is what you want.
#' @param resp For multivariate fits: which response to predict (defaults
#'   to the first).
#' @param re_formula Which group-level terms enter the prediction.
#'   `NULL` (default) keeps all of them; `NA` keeps none, which is the
#'   population-level prediction. A one-sided formula keeps the terms it
#'   names; see *A one-sided `re_formula`*. See
#'   *What `re_formula = NA` drops* for what that means when the model has
#'   smooths.
#' @section A one-sided `re_formula`:
#' A formula keeps the group-level terms it names and drops the others,
#' with brms's rule (`update_re_terms()`). A term in the formula is
#' matched to a term of the fit that has the same grouping factor and
#' whose columns include the formula term's columns. So on a fit with
#' `(1 + x | g) + (1 | h)`:
#'
#' * `~ (1 | g)` keeps the intercept of `g` and drops its slope and `h`.
#' * `~ (0 + x | g)` keeps the slope of `g` alone.
#' * `~ (1 + x | g) + (1 | h)` keeps everything, and the answer is
#'   identical to `re_formula = NULL`.
#' * `~0` and `~1` name no group-level term, so they are `NA`.
#'
#' The same term is kept in every distributional parameter that has it.
#' brms's spellings are read too: an id (`(1 | p | g)`), a `gr()`
#' wrapper, `||` and a nested group (`a/b`). A term outside the bars is
#' ignored.
#'
#' A dropped term is dropped everywhere: from the estimate, from the
#' standard error, and from `predict()`'s draws. Its grouping column is
#' not needed in `newdata`, and a level of it the fit never saw is not
#' an error.
#'
#' One case is refused: a formula term that matches no term of the fit
#' is an error that names it, because a misspelled grouping factor would
#' otherwise change the answer with nothing said; brms drops such a term
#' silently. A `car()` or `spde()` field is a group-level term named by
#' its grouping factor, `(1 | loc)`, so a formula keeps or drops it like
#' any other. A smooth is not a group-level term: it stays at every
#' `re_formula`, a partial one included, as in brms.
#' @section What `re_formula = NA` drops:
#' `re_formula = NA` (equivalently `~0` or `~1`) asks for the
#' POPULATION-level prediction. It removes the `(x | g)` group-level
#' terms and nothing else. Every SMOOTH stays in.
#'
#' Dropped:
#'
#' * `(1 | g)`, `(x | g)`, and the structured spellings of them
#'   (`gr()`, `cs()`, `ar()`, `mm()`, `car()`, `spde()`, ...).
#'
#' Kept:
#'
#' * `s(t)`, `s(t, by = x)`, `t2()` and every other smooth. A smooth's
#'   wiggly part is stored as a random-effect block because that is how a
#'   penalty is written as a mixed model, but the term is part of the
#'   formula and the population prediction is the fitted curve, not the
#'   null-space line through it.
#' * `s(t, g, bs = "fs")`, `s(g, bs = "re")`, `s(x, g, bs = "re")` and
#'   `t2(t, g, bs = c("cr", "re"))`: a smooth whose basis gives each
#'   level of a grouping factor its own curve is still a smooth. It is
#'   kept, at each row's own level.
#' * `gp()` and `hsgp()` terms.
#'
#' This is brms's rule. `brms::posterior_epred()` at `re_formula = NA`
#' is BITWISE the same as at `re_formula = NULL` on a fit whose only
#' group-indexed content is `s(g, bs = "re")`, `s(x, g, bs = "fs")` or a
#' `t2()` with an `re` margin, and differs on `s(x) + (1 | g)`.
#' Through 0.64.0 frmtmb dropped those three,
#' which answered a different model: on `y ~ s(x, g, bs = "fs")` the
#' whole fitted structure went, so `conditional_effects()` drew a FLAT
#' line and the default `pp_check()` compared the data against draws
#' whose per-row spread was 2.93 times the fitted sigma.
#'
#' The test is what the basis MEANS, not the `bs` string, because the
#' grouping factor still has to be named for `newdata` and still may not
#' be a level the fit did not see.
#'
#' In `mgcv`'s spelling the answer is `predict.gam()` with the
#' group-level intercept excluded and every smooth left in, which
#' `tests/testthat/test-smooth-population.R` asserts (the two packages'
#' independent fits agree to about 8e-7 relative).
#'
#' A kept factor-smooth term reads its grouping column from `newdata` at
#' every `re_formula`, and `re_formula = NA` is not a way around a
#' missing column or an unseen level. brms refuses both too, and not
#' through its group-level machinery: the grouping factor of a smooth is
#' an ordinary predictor there, so a missing column is a missing variable
#' and a new level is "New factor levels are not allowed" whatever
#' `allow_new_levels` says. frmtmb refuses by name, and keeps one opt-in
#' brms does not have: under `allow_new_levels = TRUE` an unseen level of
#' an `fs` term takes the population curve, because mgcv's `fs` basis
#' returns a zero row for a level it does not know. An `re` basis or
#' margin has one column per fitted level and no such row, so an unseen
#' level there is refused either way.
#'
#' Because the basis is now rebuilt at every `re_formula`, one fittable
#' term is left with no `newdata` route at all: a factor smooth that also
#' carries a `by =` factor, `s(x, g, bs = "fs", by = f)`. mgcv's
#' random-effect split of that basis is one this version cannot invert,
#' so `predict(newdata = )`, `fitted(newdata = )`,
#' `frm_linpred(newdata = )` and `conditional_effects()` all stop with
#' that named error at every `re_formula`, where `re_formula = NA` used to
#' answer by dropping the term. What it answered was the intercept at
#' every row, so the refusal replaces a flat line and not a curve.
#' In-sample `fitted()` and `frm_linpred()` on such a fit work as they
#' always did.
#'
#' `conditional_effects()` passes `re_formula = NA`, so it follows this
#' rule too: on a model with a factor-smooth term the displayed curve is
#' the curve of the grouping factor's REFERENCE level, which is where
#' the display holds every predictor it is not varying, and the grouping
#' factor is not offered as an effect to plot.
#' @param se.fit If `TRUE`, return a list with elements `fit` and `se.fit`
#'   (delta-method standard errors accounting for fixed-effect and
#'   random-effect uncertainty). Exact `gp()` terms predict unseen
#'   positions by kriging: the conditional mean at the fitted kernel,
#'   with the GP conditional variance added to the standard errors.
#' @section Standard errors of the expected response:
#' For a family whose mean is the `mu` dpar, `se.fit` on
#' A dpar whose response scale is not its own link inverse, such as a
#' `mixture()` mixing weight reporting the softmax, takes the delta
#' method through that transform with respect to every predictor it
#' reads (all the theta predictors), with their joint covariance; see
#' `?mixture`.
#'
#' `type = "response"` is the usual one-predictor delta method:
#' `|dmu/deta| * se(eta)`.
#'
#' When the mean is a function of several dpars (zero-inflated and
#' hurdle families, `lognormal`, a `trials()` binomial, or any
#' `trunc()`ed response), the delta method runs jointly over every
#' dpar's linear predictor: `se^2 = g' V g`, where row `i` of `g`
#' stacks `dm_i/deta_k` times the design row of predictor `k`, and `V`
#' is the joint covariance of all the coefficients (`vcov()`'s
#' `jointPrecision` block, so the cross-predictor covariances and the
#' shared random-effect block are included). The gradients
#' `dm/deta_k` are central differences of the family mean, taken one
#' predictor at a time with a relative step.
#'
#' The estimate is at the random-effect modes, and the standard error
#' carries their uncertainty, through the joint covariance, as `se.fit`
#' does for the linear predictor. Unseen grouping levels
#' (`allow_new_levels = TRUE`) add their block's marginal variance,
#' propagated through the same gradients.
#' @param allow_new_levels Predict unseen grouping-factor levels at the
#'   population level instead of erroring. A factor-smooth term
#'   (`bs = "fs"`) follows the same rule: a level it never saw
#'   contributes nothing, which leaves the population curve. A smooth
#'   with an `re` basis or margin cannot, because its design has one
#'   column per fitted level and no zero row, so an unseen level there
#'   is refused by name.
#'
#'   For a `(x | g)` term it also makes the grouping COLUMN optional, as
#'   it does in brms (`validate_newdata()`: "grouping factors do not need
#'   to be specified by the user if new levels are allowed"). A column
#'   `newdata` does not carry is filled with `NA`, so every row is an
#'   unseen level. Without `allow_new_levels` a missing grouping column
#'   is refused by name, and the refusal offers this argument and
#'   `re_formula = NA`, which drops the random effects instead. A SMOOTH
#'   term's grouping column is never optional: `re_formula` does not
#'   remove the term, so the basis has to be rebuilt at a named level.
#' @param ... Refused. An argument this method does not have is an
#'   error naming it, and the two lme4 spellings that were live in
#'   0.57.0 (`re.form`, `allow.new.levels`) are refused by name with
#'   the brms spelling that replaced them.
#' @details
#' When the fixed-effect design was rank deficient, the aliased columns
#' were dropped at fit time and some coefficient combinations are not
#' estimable. Rows of `newdata` that load on a dropped direction get
#' `NA` (and `NA` standard errors), with one warning naming the dropped
#' columns; every other row is unaffected. The test is the one
#' [stats::predict.lm()] uses: a row is non-estimable when it is not
#' orthogonal to the null space of the fitted design, up to a relative
#' tolerance of `1e-8`. Two limits follow. It is a numerical test, so
#' near-aliased designs sit on a threshold rather than a clean
#' yes/no. And it covers the parametric fixed-effect block only:
#' smooth null-space, `gp()`, `mo()` and `mi()` columns are appended
#' after the rank check and are never dropped.
#' @section Several predictors in one call:
#' With `type = "link"` and no `dpar`, two kinds of model have more than one
#' predictor, and `frm_linpred()` returns a matrix with one column per
#' predictor, named `eta1`, `eta2`, and so on, as brms's
#' `posterior_linpred()` returns one layer per predictor at each draw:
#'
#' * An ordinal family with a `cs()` term has one predictor per threshold,
#'   `eta + cs_k`. The term moves the predictor differently at each threshold,
#'   so the shared part `eta` alone is the predictor at no threshold of the
#'   model. `dpar = "mu"` returns that shared part, as it does in brms.
#' * A family with several location predictors (`categorical()`, the simplex
#'   families, `mixture()`) has one column per predictor, and a `mixture()`
#'   component with a `cs()` term has one per threshold of that component.
#'   `dpar = "mu1"` returns one predictor.
#'
#' With `se.fit = TRUE`, `se.fit` has the same shape.
#'
#' @section New rows of a model with me():
#' A new row has no latent value. brms draws one from `normal(x, sdx)` per draw.
#' This function reads the observed value, on `type = "response"` too, which is
#' the value of the expected response at that `x` and not its mean over the
#' draw:
#' [fitted.frmtmb_fit()] gives the mean. On `type = "link"` it is exactly the
#' mean
#' of the predictor. `se.fit` adds the draw's variance to the coefficient
#' uncertainty, as it adds the variance of a new grouping level. For a term
#' linear
#' in the call this is `(b * sdx)^2`. Thus `newdata` must have the measurement
#' SD,
#' as in brms. Under `me(gr = )`, rows at one level read one latent value.
#' [predict()] and [simulate()] draw the latent value per replicate. A row with
#' no `x` or `sdx` reads `NA`, with a warning of class `frmtmb_me_missing`, as a
#' plain predictor's row reads `NA`. brms reads `NaN` and warns.
#'
#' @return A numeric vector, or a list when `se.fit = TRUE`. For an
#'   ordinal family with `type = "response"`, an `n x K` matrix of
#'   category probabilities. For several predictors, a matrix; see the
#'   section "Several predictors in one call".
#'
#' @srrstats {G2.3,G2.3a} `type` is a univariate character parameter and
#'   is restricted with `match.arg()` to the documented set, so an
#'   unexpected value errors and names the permitted ones. `dpar` is
#'   checked against the family's own parameter names, and an unknown
#'   `resp` errors with the available responses listed.
#' @srrstats {G3.0} A computed floating-point quantity is never compared
#'   for equality. The estimability test for a rank-deficient design is
#'   a relative tolerance of `1e-8` against the null space of the fitted
#'   design, the same test [stats::predict.lm()] uses, and the
#'   documentation states the tolerance and its consequence for
#'   near-aliased designs. Exact equality is used only where the
#'   compared value is a data category and not a computed quantity:
#'   `y == 0` and `y == 1` are the structural-zero and one-inflation
#'   indicators of the zero-inflated, hurdle and zero-one-inflated
#'   families, where the point mass is defined at that exact value, and
#'   guards against a degenerate input, such as a zero standard
#'   deviation or a zero row-sum of weights, reject on the boundary
#'   rather than accept there.
#' @srrstats {RE1.3} Output structures retain the relevant aspects of the
#'   input. `frm_linpred()` and `model.frame()` carry the row names of
#'   the data they were computed from, and
#'   `tests/testthat/test-edgecases.R` asserts it, including across a
#'   row dropped for missingness. `fitted()`, `residuals()` and
#'   `predict()` are brms's summary matrices and leave their row
#'   dimnames NULL as brms does, because brms names those rows after
#'   the draws matrix's columns, which are unnamed; the same test
#'   asserts THAT, so neither convention can drift. `vcov()`,
#'   `confint()` and `fixef()` share one coefficient naming scheme, and
#'   so does `coef()`;
#'   `tests/testthat/test-methods-audit.R` asserts that
#'   `vcov(full = TRUE)` carries exactly the row names of `confint()`
#'   and that `vcov()` is its population-level sub-block, matched
#'   through `brms_coef_table()` because `vcov()` names its rows as
#'   brms does. The stored model frame keeps the input row names.
#' @srrstats {RE4.9} Modelled values of the response are returned by
#'   `fitted()`, and by `frm_linpred(type = "response")`, which is asserted
#'   to equal `fitted()` on the training data wherever both are defined:
#'   the fuzz harness checks the invariant across the family grid, and
#'   `tests/testthat/test-methods-audit.R` checks it on the cases where
#'   the two could plausibly diverge (zero-inflated, `trials()`
#'   binomial). A family with no mean on the response scale, such as
#'   `cox()`, refuses both alike. On an ordinal family the modelled
#'   response is a category
#'   distribution rather than a mean, so both return the same `n x K`
#'   matrix of category probabilities (the brms convention), which
#'   `fitted()` names `P(Y = k)` as brms does and `frm_linpred()` names
#'   by the response's own levels; the latent linear predictor stays
#'   reachable as `frm_linpred(type = "link")`.
#' @srrstats {RE4.14} Uncertainty is available away from the observed
#'   data, and in three shapes: `fitted()` reports brms's `Est.Error`
#'   and `Q` columns around the expected response,
#'   [predict.frmtmb_fit()] simulates the PREDICTIVE distribution, which
#'   is much wider because it carries the observation noise, and
#'   `se.fit = TRUE` here returns delta-method standard errors that
#'   include fixed-effect and random-effect uncertainty; unseen grouping
#'   levels add their block's marginal variance, and exact `gp()` terms
#'   add the Gaussian-process conditional (kriging) variance, so the
#'   reported error grows with distance from the observed positions.
#' @srrstats {RE4.16} New groups can be submitted here, and to
#'   `fitted()` and `predict()`. Levels
#'   of a grouping factor that were not in the training data error by
#'   default, naming the offending levels, and are predicted at the
#'   population level under `allow_new_levels = TRUE`, which is brms's
#'   spelling and the only one: lme4's `allow.new.levels` is refused
#'   and the refusal names the replacement.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rpois(100, exp(0.3 + 0.4 * dd$x + rnorm(10, 0, 0.6)[dd$g]))
#' fit <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dd)
#'
#' # the link scale by default; "response" is what fitted() estimates
#' head(frm_linpred(fit))
#' max(abs(frm_linpred(fit, type = "response") -
#'           fitted(fit)[, "Estimate"]))
#'
#' # re_formula = NA drops the random effects: the population prediction
#' nd <- data.frame(x = c(-1, 0, 1), g = factor(1, levels = levels(dd$g)))
#' frm_linpred(fit, newdata = nd, re_formula = NA, type = "response")
#'
#' # delta-method standard errors, on whichever scale was asked for
#' p <- frm_linpred(fit, newdata = nd, se.fit = TRUE)
#' cbind(fit = p$fit, se = p$se.fit)
#'
#' # a level the fit never saw errors unless it is allowed explicitly,
#' # in which case it is predicted at the population level
#' nd_new <- data.frame(x = 0, g = factor("new"))
#' try(frm_linpred(fit, newdata = nd_new))
#' frm_linpred(fit, newdata = nd_new, allow_new_levels = TRUE)
#'
#' # a distributional parameter instead of the mean
#' fit2 <- frm(bf(y ~ x, sigma ~ x) + gaussian(), data = dd)
#' head(frm_linpred(fit2, dpar = "sigma", type = "response"))
#' @seealso [fitted.frmtmb_fit()] for the same expected response in
#'   brms's four-column shape, [predict.frmtmb_fit()] for the predictive
#'   summary, and [frmtmb-scales], which states which scale every method
#'   reports. The default here is the LINK scale.
#' @export
frm_linpred <- function(object, newdata = NULL,
                        type = c("link", "response", "conditional",
                                 "zprob", "zlink", "disp"),
                        dpar = NULL, resp = NULL, re_formula = NULL,
                        se.fit = FALSE, allow_new_levels = FALSE, ...) {
  require_structure_packages(object)
  autocor_check_dpar(object, dpar)
  latres_refuse_newdata(object, newdata)
  # A warning here was not enough: `predict(fit, re_form = NA)` warned
  # and then returned the CONDITIONAL prediction, and a warning in a
  # loop or under suppressWarnings() is a wrong number with no record.
  frm_check_dots(..., .unsupported = predict_retired)
  require_fitted(object, "frm_linpred()")
  resp <- resp_read(object, resp)
  # re_formula is read three lines down as "NULL, a formula, or anything
  # else drops the random effects", so a typo used to return the
  # POPULATION prediction and say nothing. newdata that is not
  # rectangular reached the design builder and failed there on
  # "non-conformable arrays", which names neither the argument nor the
  # fault.
  check_flag(se.fit, "se.fit")
  check_flag(allow_new_levels, "allow_new_levels")
  if (!is.null(newdata) && !is.data.frame(newdata)) {
    frm_stop("`newdata` must be a data frame, or NULL to predict on the ",
             "training data, not ", arg_desc(newdata), call. = FALSE)
  }
  check_re_form(re_formula)
  type <- frm_match_arg(type)
  if (se.fit && latres_skip_se(object, newdata)) {
    v <- frm_linpred(object, newdata = newdata, type = type, dpar = dpar,
                     resp = resp, re_formula = re_formula,
                     allow_new_levels = allow_new_levels)
    return(list(fit = v, se.fit = v * NA_real_))
  }
  # the structure gate below asks whether the caller set re_formula at
  # all, which the resolution would hide by turning a partial formula
  # into NULL on a reduced design
  re_asked <- !is.null(re_formula)
  rr <- re_resolve(object, re_formula, "frm_linpred()")
  object <- rr$fit
  re_formula <- rr$re_formula
  use_re <- re_form_keeps(re_formula)

  # subset(): one response at a time, on newdata's rows where its subset
  # is TRUE, as brms asks (R/subset.R)
  subset_resp_check(object, resp %||% names(object$spec$responses),
                    "frm_linpred()")
  # no response named on a multivariate fit: every one, as brms's
  # posterior_linpred() stacks them. Through 0.78.0 this read the first in
  # silence, which is a wrong answer on an unnamed call
  if (is.null(resp) && length(object$spec$responses) > 1L) {
    return(linpred_responses(object, newdata, type, dpar, re_formula, se.fit,
                             allow_new_levels))
  }
  resp <- resp %||% names(object$spec$responses)[1]
  rspec <- object$spec$responses[[resp]]
  if (is.null(rspec)) {
    stop_unknown_response(object, resp)
  }
  newdata <- subset_newdata(object, resp, newdata)
  # An ordinal response has no mean on the response scale: what
  # "response" means there is the category distribution, one row of K
  # probabilities per observation (the brms fitted()/epred convention).
  # The mu predictor is still reachable as type = "link" or dpar = "mu".
  if (identical(rspec$family[["type"]], "ordinal") && is.null(dpar) &&
      type %in% c("response", "conditional")) {
    if (se.fit) {
      frm_stop("se.fit is not supported on the response scale for an ",
               "ordinal family: the prediction is a K-vector of category ",
               "probabilities per row, not one number, and the thresholds ",
               "enter every one of them. Use type = \"link\" for the ",
               "standard error of the latent predictor", call. = FALSE)
    }
    return(predict_ordinal(object, rspec, newdata, use_re,
                           allow_new_levels))
  }
  # A nominal response has no mean either: "response" is the K-vector of
  # category probabilities, the same convention the ordinal families and
  # brms both follow.
  if (identical(rspec$family[["type"]], "categorical") && is.null(dpar) &&
      type %in% c("response", "conditional")) {
    if (se.fit) {
      frm_stop("se.fit is not supported on the response scale for a ",
               "categorical family: the prediction is a K-vector of category ",
               "probabilities per row, not one number. Use type = \"link\" ",
               "with dpar = for the standard error of one category's latent ",
               "predictor", call. = FALSE)
    }
    return(predict_categorical(object, rspec, newdata, use_re,
                               allow_new_levels))
  }
  # A structured family's expected value may condition on the WHOLE
  # observed response rather than on the row: an HMM's is the
  # occupancy-weighted mean, sum_k P(S_t = k | y) mu_k(x_t). No per-row
  # family mean can produce that, and without this branch `type =
  # "response"` falls through to the first location dpar and reports
  # state 1's mean at every row, silently. A family whose per-row mean
  # IS rowwise (a group-level mixture) leaves `fitted_mean` empty and
  # falls through here on purpose.
  st <- fam_structure(rspec$family)
  if (!is.null(st) && is.null(dpar) &&
      type %in% c("response", "conditional")) {
    fam_ <- rspec$family
    if (se.fit) {
      structure_gate(st, "se_fit_response",
                     structure_generic(fam_, "se.fit on the response scale"))
    }
    if (!is.null(newdata)) {
      structure_gate(st, "newdata_response",
                     structure_generic(
                       fam_, "predict(newdata =, type = \"response\")"))
    }
    if (re_asked) {
      structure_gate(st, "re_form",
                     structure_generic(
                       fam_, "re_formula = on the response scale"))
    }
    fm <- st[["fitted_mean"]]
    if (!is.null(fm)) {
      return(napred(object,
                    fm(object, frame_block_of(object$frame,
                                              rspec$resp_name))))
    }
  }
  # glmmTMB type aliases resolve to a dpar plus scale
  if (type %in% c("zprob", "zlink", "disp")) {
    if (!is.null(dpar)) {
      frm_stop("type = '", type, "' selects its own dpar; drop dpar =",
               call. = FALSE)
    }
    dpar <- switch(type,
      zprob = ,
      zlink = intersect(c("zi", "hu"), names(rspec$dpars))[1],
      disp = intersect(c("sigma", "shape", "phi"),
                       names(rspec$dpars))[1]
    )
    if (is.na(dpar) && "zoi" %in% names(rspec$dpars)) {
      # glmmTMB's zprob is P(Y = 0) under one gate; zero-one inflation
      # has two gates, and P(Y = 0) = zoi * (1 - coi) is neither
      frm_stop("type = '", type, "' names one zero-inflation gate, and ",
               "family '", rspec$family[["family"]], "' has two. Use ",
               "dpar = \"zoi\" for P(Y is 0 or 1) or dpar = \"coi\" for ",
               "P(Y = 1 | Y is 0 or 1), with type = \"response\" or ",
               "\"link\"", call. = FALSE)
    }
    if (is.na(dpar)) {
      frm_stop("type = '", type, "' needs a family with a ",
               if (type == "disp") "dispersion" else "zero-inflation/hurdle",
               " parameter; family '", rspec$family[["family"]], "' has none",
               call. = FALSE)
    }
    type <- if (type == "zlink") "link" else "response"
  } else if (type == "conditional") {
    type <- "response"   # the conditional mean is the mu dpar
  } else if (type == "response" && is.null(dpar) &&
             (!mean_is_mu(rspec$family) || has_trunc(rspec) ||
                has_rate(rspec) ||
                autocor_is_seam(object$frame[["autocor"]][[resp]]))) {
    # the response mean is not the mu dpar (zi, hurdle, lognormal,
    # trials-binomial, a lag SAR term, ...), or the response is
    # truncated so the expected response is E[Y | lb <= Y <= ub]:
    # "response" means the expected response, the
    # fitted()/glmmTMB/brms-epred convention. Per-dpar values stay
    # available through dpar = or type = "conditional".
    ac_r <- object$frame[["autocor"]][[resp]]
    if (se.fit && (autocor_is_cond(ac_r) || autocor_is_seam(ac_r))) {
      # the shifted mean moves with the residuals of earlier rows, and a
      # lag SAR mean with every row's mu, which the one-predictor delta
      # method below does not see
      f <- function(fit) {
        v <- predict_mean_response(fit, rspec, newdata, re_formula,
                                   allow_new_levels)
        if (is.null(newdata)) {
          v <- v[!is.na(napred(fit, rep(1, fit$frame[["n_obs"]])))]
        }
        v
      }
      se <- autocor_cond_fd_se(object, f, use_re)
      return(list(fit = predict_mean_response(object, rspec, newdata,
                                              re_formula, allow_new_levels),
                  se.fit = if (is.null(newdata)) napred(object, se) else se))
    }
    if (se.fit) {
      return(predict_mean_se(object, rspec, newdata, use_re,
                             allow_new_levels))
    }
    return(predict_mean_response(object, rspec, newdata, re_formula,
                                 allow_new_levels))
  }
  # brms's posterior_linpred() reads every location predictor, and each
  # threshold's own predictor of a cs() term, only when no dpar is named:
  # dpar = "mu" is the shared part alone
  layers <- if (is.null(dpar) && type == "link") lp_layers(object, rspec)
  if (!is.null(layers)) {
    return(linpred_layers(object, rspec, layers, newdata, re_formula, use_re,
                          se.fit, allow_new_levels))
  }
  dpar <- dpar %||% if ("mu" %in% names(rspec$dpars)) "mu" else
    rspec$primary_dpars[1]
  key <- linpred_key(resp, dpar)
  lp <- object$frame[["linpreds"]][[key]]
  if (is.null(lp)) {
    carrier <- object$spec[["rescor_nu"]]
    frm_stop("Unknown dpar: '", dpar, "' for response '", resp,
             "'. Available: ", paste(names(rspec$dpars), collapse = ", "),
             if (identical(dpar, "nu") && !is.null(carrier)) {
               paste0(". The responses of this Student-t rescor model ",
                      "share one nu, which resp = \"", carrier,
                      "\" reports")
             },
             call. = FALSE)
  }

  if (!is.null(lp[["nl_body"]])) {
    is_cond <- autocor_is_cond(object$frame[["autocor"]][[rspec$resp_name]]) &&
      identical(dpar, "mu")
    if (se.fit && (is_cond || (type == "response" &&
                                 !is.null(dpar_report_hook(rspec$family, dpar,
                                                           rspec))))) {
      frm_stop("se.fit is not supported for the nonlinear predictor yet; ",
               "request the nonlinear parameters (dpar = '",
               rspec$nlpars[1], "', ...) instead", call. = FALSE)
    }
    # brms's cov = FALSE ARMA is part of mu itself, a body's too: below
    if (!is_cond) {
      eta <- nl_body_value(object, lp, newdata, re_formula, allow_new_levels)
      lk <- dpar_response_link(rspec, lp, dpar)
      out <- if (type == "response") lk$linkinv(eta) else eta
      if (!se.fit) return(if (is.null(newdata)) napred(object, out) else out)
      # the delta method through the body's taped Jacobian, as
      # conditional_effects() reads it; through 0.79.1 Est.Error was NA here
      lb <- lp_basis_nl(object, lp, rspec, newdata, use_re, allow_new_levels,
                        get_joint_cov(object))
      se <- sqrt(pmax(lb_rowvar(lb), 0) + lb$extra_var)
      if (any(lb$nonest)) se[lb$nonest] <- NA_real_
      se[lb$se_nonest] <- NaN
      se_pred_warn(lb$se_nonest, fit = object)
      if (type == "response") se <- se * abs(lk$mu_eta(eta))
      if (is.null(newdata)) {
        out <- napred(object, out)
        se <- napred(object, se)
      }
      return(list(fit = out, se.fit = se))
    }
  }

  # a latent term's AR part that joins mu after the inverse link: the
  # model's mean, and the link of it on the link scale
  lat_c <- frame_latres(object$frame)[[rspec$resp_name]]
  if (isTRUE(lat_c[["aux"]][["on_response"]]) && identical(dpar, "mu") &&
        is.null(newdata)) {
    val_of <- function(fit) {
      ed <- lp_eta_design(fit, lp, NULL, use_re, FALSE)
      m <- lp[["link"]]$linkinv(ed[["eta"]]) + latres_shift_of(fit, lat_c)
      if (type == "response") m else lp[["link"]]$linkfun(m)
    }
    v <- val_of(object)
    if (!se.fit) return(napred(object, v))
    return(list(fit = napred(object, v),
                se.fit = napred(object, autocor_cond_fd_se(object, val_of,
                                                           use_re))))
  }
  # brms's cov = FALSE ARMA is part of mu itself: the one-step mean
  ac_c <- object$frame[["autocor"]][[rspec$resp_name]]
  if (autocor_is_cond(ac_c) && identical(dpar, "mu")) {
    return(linpred_arma_cond(object, lp, rspec, ac_c, newdata, type,
                             use_re, se.fit, allow_new_levels))
  }
  ed <- lp_eta_design(object, lp, newdata, use_re, allow_new_levels)
  eta <- ed[["eta"]]
  n <- ed[["n"]]
  # a dpar whose RESPONSE scale is not its own link inverse: a mixture's
  # mixing weight is the softmax over the component predictors, so the
  # identity-link predictor it used to report was not a probability and
  # was not even bounded by one. The transform is the family's, and the
  # density never sees it (dpars_natural()).
  hook <- if (type == "response") {
    dpar_report_hook(rspec$family, dpar, rspec)
  }
  # dpars_natural() reads through predict(), so an in-sample value comes
  # back ALREADY padded for the rows na.action dropped, while eta and
  # its standard error are on the kept rows. The padding comes off here
  # and goes back on once at the end, rather than twice.
  hook_val <- function(what) {
    nat <- dpars_natural(object, rspec, newdata, re_formula,
                         allow_new_levels)
    v <- hook[[what]](nat, dpar)
    if (is.null(newdata) && length(v) != n) {
      v <- v[!is.na(napred(object, rep(1, n)))]
    }
    v
  }

  if (!se.fit) {
    out <- if (!is.null(hook)) {
      hook_val("value")
    } else if (type == "response") {
      dpar_response_link(rspec, lp, dpar)$linkinv(eta)
    } else {
      eta
    }
    return(if (is.null(newdata)) napred(object, out) else out)
  }

  # The delta method is written as a two-line consumer of
  # frm_lp_basis() on purpose: if predict() could not be written in
  # terms of the exported seam, the seam would be the wrong shape.
  has_rr <- isTRUE(object$frame[["has_rr"]])
  rrj <- if (has_rr) rr_jacobians(object)
  jc <- get_joint_cov(object)
  da <- lp_delta_A(object, lp, ed, newdata, use_re, jc, has_rr, rrj)
  # a design over every latent stays sparse: dense, it is n^2 numbers
  lb <- lp_basis_out(object, jc, ed[["eta"]],
                     if (jc_is_sparse(jc)) da$A else as.matrix(da$A),
                     da$coef_pos, lp_extra_var_vec(object, ed, use_re),
                     ed[["nonest"]])
  var_eta <- pmax(lb_rowvar(lb), 0) + lb$extra_var
  se_eta <- sqrt(var_eta)
  # the kept columns still have a finite variance, but it is not the
  # standard error of anything the fit estimates
  if (any(ed[["nonest"]])) se_eta[ed[["nonest"]]] <- NA_real_
  # nor is a variance along a direction the Hessian lost
  se_eta[lb$se_nonest] <- NaN
  softmax <- !is.null(hook) && isTRUE(hook[["softmax"]])
  # nor one of a row that a limit direction moves within its level range
  # (jc_limit_extrap()), asked as fitted()'s expected response asks it:
  # zi of a ZIP whose zi_x ran to its end kept standard errors of 0.05
  # to 0.20 at new rows where zi goes from 0.9 to 0 over that range
  lost <- lb$se_nonest
  if (length(jc$limit_range) && is.null(hook)) {
    lk <- dpar_response_link(rspec, lp, dpar)
    resp_scale <- type == "response"
    lim <- jc_limit_extrap(
      jc, list(list(eta = eta, A = da$A, coef_pos = da$coef_pos)),
      function(etas) if (resp_scale) lk$linkinv(etas[[1L]]) else etas[[1L]],
      if (resp_scale) abs(lk$mu_eta(eta)) * se_eta else se_eta)
    if (any(lim)) {
      lost <- structure(lost | lim, nocurv = attr(lost, "nocurv"),
                        size = attr(lost, "size"),
                        repair = attr(lost, "repair"))
      se_eta[lim] <- NaN
    }
  }
  if (!softmax) se_pred_warn(lost, fit = object)

  out <- if (softmax) {
    list(fit = hook_val("value"),
         se.fit = softmax_dpar_se(object, rspec, dpar, hook, ed, newdata,
                                  re_formula, use_re, allow_new_levels, jc,
                                  has_rr, rrj))
  } else if (!is.null(hook)) {
    # the delta method through the reporting transform, with respect to
    # this dpar's own predictor: the same one-predictor rule the link
    # inverse gets below
    list(fit = hook_val("value"),
         se.fit = abs(hook_val("deriv")) * se_eta)
  } else if (type == "response") {
    lk <- dpar_response_link(rspec, lp, dpar)
    list(fit = lk$linkinv(eta), se.fit = abs(lk$mu_eta(eta)) * se_eta)
  } else {
    list(fit = eta, se.fit = se_eta)
  }
  if (is.null(newdata)) {
    out$fit <- napred(object, out$fit)
    out$se.fit <- napred(object, out$se.fit)
  }
  out
}

#' The standard error of a mixing weight that is a softmax over several
#' predictors (a reporting hook with `softmax = TRUE`): the delta method
#' through every one of them, `d p_k / d eta_j = p_k (delta_kj - p_j)`,
#' with their joint covariance.
#'
#' The one-predictor rule, `p_k (1 - p_k)` times the standard error of
#' `eta_k`, is exact only when `eta_k` is the one predictor the weight
#' reads. Under `mixture(refcat = NA)` every weight reads all K, and the
#' predictors are almost perfectly correlated along the weakly identified
#' common shift: with a `normal(0, 5)` prior on every theta coefficient
#' the rule gave 0.759 to 1.19 where the reference-category fit of the
#' same model gives 0.030 to 0.042. With a reference component and
#' K = 3 it was 4 to 10 percent off.
#' A non-coefficient variance (a new group level) is taken over the
#' predictors jointly (extra_var_grad()), so a `|p|` block's correlation
#' across two thetas is in it.
#'
#' @noRd
softmax_dpar_se <- function(object, rspec, dpar, hook, ed, newdata,
                            re_formula, use_re, allow_new_levels, jc,
                            has_rr, rrj) {
  rn <- rspec$resp_name
  n <- ed[["n"]]
  nat <- dpars_natural(object, rspec, newdata, re_formula, allow_new_levels)
  keep <- if (is.null(newdata)) !is.na(napred(object, rep(1, n)))
  wt <- function(dnm) {
    v <- hook[["value"]](nat, dnm)
    if (!is.null(keep) && length(v) != n) v <- v[keep]
    rep_len(v, n)
  }
  pk <- wt(dpar)
  parts <- list()
  evs <- list()
  eds <- list()
  grad <- list()
  for (dj in hook[["dpars"]]) {
    lpj <- object$frame[["linpreds"]][[linpred_key(rn, dj)]]
    if (is.null(lpj) || !is.null(lpj[["constant"]])) next
    edj <- if (identical(dj, dpar)) ed else {
      lp_eta_design(object, lpj, newdata, use_re, allow_new_levels)
    }
    daj <- lp_delta_A(object, lpj, edj, newdata, use_re, jc, has_rr, rrj)
    g <- pk * (as.numeric(identical(dj, dpar)) - wt(dj))
    parts[[dj]] <- list(A = as.matrix(daj$A) * g, pos = daj$coef_pos,
                        nonest = edj[["nonest"]] %||% rep(FALSE, n))
    evs[[dj]] <- lp_extra_var(object, edj, use_re)
    eds[[dj]] <- edj
    grad[[dj]] <- g
  }
  upos <- sort(unique(unlist(lapply(parts, `[[`, "pos"))))
  A <- matrix(0, n, length(upos))
  extra <- extra_var_grad(evs, eds, grad, numeric(n))
  nonest <- rep(FALSE, n)
  for (pt in parts) {
    cols <- match(pt$pos, upos)
    for (cc in seq_along(cols)) {
      A[, cols[cc]] <- A[, cols[cc]] + pt$A[, cc]
    }
    nonest <- nonest | pt$nonest
  }
  lb <- lp_basis_out(object, jc, ed[["eta"]], A, upos, extra, nonest)
  se <- sqrt(pmax(lb_rowvar(lb), 0) + extra)
  if (any(nonest)) se[nonest] <- NA_real_
  se[lb$se_nonest] <- NaN
  se_pred_warn(lb$se_nonest, fit = object)
  se
}

#' The link a dpar reports through on the response scale. A dpar's own link
#' is the scale its predictor sits on, except an ordinal family's location,
#' whose `lp$link` is the identity because the family's link meets the
#' thresholds inside the density. brms's `posterior_epred(dpar = "mu")` and
#' `posterior_linpred(transform = TRUE)` apply that link to it (at -0.9075, the
#' logit gives 0.2875).
#'
#' @noRd
dpar_response_link <- function(rspec, lp, dpar) {
  fam <- rspec$family
  if (!identical(fam[["type"]], "ordinal")) return(lp[["link"]])
  ol <- if (identical(dpar, "mu")) {
    fam[["ord_link"]]
  } else {
    comps <- fam[["mix"]][["ord"]][["comps"]]
    k <- match(dpar, paste0("mu", seq_along(comps)))
    if (!is.na(k)) comps[[k]][["ord_link"]]
  }
  ol %||% lp[["link"]]
}

#' `frm_linpred()` of a multivariate fit with no response named: a matrix with
#' one column per response, named by it, and for a response of several columns
#' one per column, `<resp>1`, `<resp>2`, ..., as brms names them. `se.fit` has
#' the
#' same shape. Responses with different rows, under `subset()`, do not stack.
#'
#' @noRd
linpred_responses <- function(object, newdata, type, dpar, re_formula, se.fit,
                              anl) {
  rs <- names(object$spec$responses)
  each <- lapply(rs, function(r) {
    frm_linpred(object, newdata = newdata, type = type, dpar = dpar, resp = r,
                re_formula = re_formula, se.fit = se.fit,
                allow_new_levels = anl)
  })
  bind <- function(vals) {
    n <- vapply(vals, NROW, 1L)
    if (length(unique(n)) > 1L) {
      frm_stop("frm_linpred(): the responses have different numbers of rows (",
               paste0(rs, " ", n, collapse = ", "), "), so they do not stack ",
               "into one matrix. Name one response with resp =", call. = FALSE)
    }
    lab <- unlist(Map(function(r, v) {
      if (is.matrix(v) && ncol(v) > 1L) paste0(r, seq_len(ncol(v))) else r
    }, rs, vals), use.names = FALSE)
    m <- do.call(cbind, lapply(vals, as.matrix))
    dimnames(m) <- list(rownames(as.matrix(vals[[1L]])), lab)
    m
  }
  if (!se.fit) return(bind(each))
  list(fit = bind(lapply(each, `[[`, "fit")),
       se.fit = bind(lapply(each, `[[`, "se.fit")))
}

#' The predictors `frm_linpred(type = "link")` stacks when no `dpar` is
#' named, or `NULL` when there is one column to return.
#'
#' Two things make several columns, and brms's `posterior_linpred()` has
#' both: a family with several location predictors (`mu_stack_dpars()`),
#' and a `cs()` term, whose predictor is `eta + cs_k`, one column per
#' threshold, because it moves the predictor differently at each threshold
#' and the shared part alone is the predictor at no threshold of the model.
#' The densities read the same sum, `tau_k - (eta + cs_k)`. On a mixture with
#' `cs()` in `mu1` alone the layers are three for `mu1` and one for `mu2`.
#'
#' `layer_pick`, set by [frm_curve_feature()], reads one layer as if it were
#' the only one: a root is a statement about one curve.
#'
#' @noRd
lp_layers <- function(object, rspec) {
  rn <- rspec$resp_name
  dps <- mu_stack_dpars(rspec$family)
  if (length(dps) < 2L) {
    dps <- if ("mu" %in% names(rspec$dpars)) "mu" else rspec$primary_dpars[1L]
  }
  out <- list()
  for (d in dps) {
    lp <- object$frame[["linpreds"]][[linpred_key(rn, d)]]
    if (is.null(lp)) next
    k <- if (length(lp[["cs"]])) {
      length(object$estimates[[lp[["cs"]][[1L]]$par]])
    } else {
      max(1L, length(cs_group_lps(object$frame, rn, d)))
    }
    out[[length(out) + 1L]] <- list(dpar = d, lp = lp, k = k)
  }
  if (sum(vapply(out, `[[`, 1L, "k")) < 2L) NULL else out
}

#' `eta` of one layer's predictor on the rows `frm_linpred()` reports,
#' padded as it pads, one column per threshold under `cs()`.
#'
#' @noRd
layer_eta <- function(object, rspec, l, newdata, re_formula, anl) {
  v <- frm_linpred(object, newdata = newdata, type = "link", dpar = l$dpar,
                   resp = rspec$resp_name, re_formula = re_formula,
                   allow_new_levels = anl)
  if (l$k == 1L) return(matrix(v, ncol = 1L, dimnames = list(names(v), NULL)))
  n <- if (is.null(newdata)) nrow(l$lp[["X"]]) else nrow(newdata)
  rr <- re_resolve(object, re_formula, "frm_linpred()")
  CS <- ord_cs_offsets(rr$fit, l$lp, newdata, n, l$k,
                       re_form_keeps(rr$re_formula), anl) %||%
    matrix(0, n, l$k)
  if (is.null(newdata)) CS <- napred(object, CS)
  out <- as.numeric(v) + CS
  rownames(out) <- names(v)
  out
}

#' `frm_linpred(type = "link")` over the layers of `lp_layers()`: a matrix
#' with one column per layer, named `eta1`, `eta2`, ..., which is what
#' `fitted(scale = "linear")` calls them. The standard error is the stacked
#' `frm_lp_basis()` read row by row, so `se.fit` and the basis are one route.
#'
#' @noRd
linpred_layers <- function(object, rspec, layers, newdata, re_formula, use_re,
                           se.fit, anl) {
  fit <- do.call(cbind, lapply(layers, layer_eta, object = object,
                               rspec = rspec, newdata = newdata,
                               re_formula = re_formula, anl = anl))
  dimnames(fit) <- list(rownames(fit), paste0("eta", seq_len(ncol(fit))))
  pick <- object[["layer_pick"]]
  take <- function(m) if (is.null(pick)) m else m[, pick]
  if (!se.fit) return(take(fit))
  # the stacked design is dense over every latent of a latent residual
  if (latres_skip_se(object, newdata, dense = TRUE)) {
    return(list(fit = take(fit), se.fit = take(fit * NA_real_)))
  }
  for (l in layers) {
    if (!is.null(l$lp[["nl_body"]])) {
      # the refusal the predictor gives when it is named
      frm_linpred(object, newdata = newdata, dpar = l$dpar,
                  resp = rspec$resp_name, re_formula = re_formula,
                  allow_new_levels = anl, se.fit = TRUE)
    }
  }
  # the standard errors of every layer, whichever one is read
  object[["layer_pick"]] <- NULL
  lb <- lp_basis_layers(object, rspec, layers, newdata, use_re, anl, FALSE,
                        get_joint_cov(object))
  se <- sqrt(pmax(lb_rowvar(lb), 0) + lb$extra_var)
  if (any(lb$nonest)) se[lb$nonest] <- NA_real_
  se[lb$se_nonest] <- NaN
  se_pred_warn(lb$se_nonest, fit = object)
  se <- matrix(se, length(se) / ncol(fit), ncol(fit))
  # an NA-dropped row of the data has no value, as in the fitted matrix
  if (is.null(newdata)) se <- napred(object, se)
  dimnames(se) <- dimnames(fit)
  list(fit = take(fit), se.fit = take(se))
}

#' One layer of `frm_lp_basis()`: `d eta / d coef` on the grid, or, under a
#' `cs()` term, the grid once per threshold, threshold slowest. There it is
#' the shared design in every threshold's rows plus, for each `cs()` column,
#' its values in that column's own threshold.
#'
#' A coefficient no estimate moves (fixed to a constant) has no row in the
#' covariance and gets no column. A variance that is not coefficient
#' uncertainty is in the shared part, so every threshold carries it, and two
#' thresholds at one grid row covary fully through it.
#'
#' @noRd
lp_basis_layer <- function(object, l, rspec, newdata, use_re, anl, extra_cov,
                           jc) {
  lp <- l$lp
  if (!is.null(lp[["nl_body"]])) {
    out <- lp_basis_nl(object, lp, rspec, newdata, use_re, anl, jc)
    if (extra_cov && any(out$extra_var != 0)) {
      # the body carries a row's own draw at first order, and no covariance
      # of one draw across rows: a me(gr = ) level, a gp() position
      frm_stop("frm_lp_basis(extra_cov = TRUE): the nonlinear body reads ",
               "variance that is not coefficient uncertainty (an exact ",
               "gp() kriging variance, or the draw of a new row's me() ",
               "value). Its covariance across rows through a nonlinear ",
               "body is not written; extra_cov = FALSE gives each row's ",
               "variance", call. = FALSE)
    }
    if (extra_cov) out$extra_cov <- Matrix::Diagonal(x = out$extra_var)
    return(out)
  }
  ed <- lp_eta_design(object, lp, newdata, use_re, anl)
  has_rr <- isTRUE(object$frame[["has_rr"]])
  rrj <- if (has_rr) rr_jacobians(object)
  da <- lp_delta_A(object, lp, ed, newdata, use_re, jc, has_rr, rrj)
  A <- as.matrix(da$A)
  pos <- da$coef_pos
  eta <- ed[["eta"]]
  ev <- lp_extra_var_vec(object, ed, use_re)
  ne <- ed[["nonest"]]
  grp <- if (use_re) cs_group_lps(object$frame, lp[["resp"]], lp[["dpar"]])
  new_b <- list()
  if (l$k > 1L) {
    n <- ed[["n"]]
    K1 <- l$k
    A <- A[rep(seq_len(n), K1), , drop = FALSE]
    gds <- lapply(unname(grp), function(g) {
      lp_eta_design(object, g, newdata, TRUE, anl)
    })
    for (k in seq_along(gds)) {
      dg <- lp_delta_A(object, grp[[k]], gds[[k]], newdata, TRUE, jc, has_rr,
                       rrj)
      G <- as.matrix(dg$A)
      B <- matrix(0, n * K1, ncol(G))
      B[(k - 1L) * n + seq_len(n), ] <- G
      # a level's effects sit in one block, so a column of the shared
      # design may be here already
      at <- match(dg$coef_pos, pos)
      old <- which(!is.na(at))
      for (j in old) A[, at[j]] <- A[, at[j]] + B[, j]
      new <- which(is.na(at))
      A <- cbind(A, B[, new, drop = FALSE])
      pos <- c(pos, dg$coef_pos[new])
    }
    for (ct in ord_cs_values(object, lp, newdata, n)) {
      ep <- which(jc$names == ct$par)
      if (length(ep) != K1) next
      B <- matrix(0, n * K1, K1)
      for (k in seq_len(K1)) B[(k - 1L) * n + seq_len(n), k] <- ct$vals
      A <- cbind(A, B)
      pos <- c(pos, ep)
    }
    CS <- ord_cs_offsets(object, lp, newdata, n, K1, use_re, anl)
    eta <- rep_len(as.numeric(eta), n * K1) + as.numeric(CS %||% 0)
    if (length(gds)) {
      # an unseen level's effects are one draw over the thresholds, so
      # their variance is taken over the stacked rows
      new_b <- cs_layer_new_levels(object, ed, gds, n, K1)
      if (length(new_b)) {
        object[["me_no_extra"]] <- TRUE
        ev <- lp_extra_var_vec(object, ed, use_re)
      }
    }
    ev <- rep(ev, K1)
    for (B in new_b) {
      Mr <- B$M[B$rows, , drop = FALSE]
      ev[B$rows] <- ev[B$rows] + rowSums((Mr %*% B$S) * Mr)
    }
    ne <- rep(rep_len(ne, n), K1)
  }
  out <- lp_basis_out(object, jc, eta, A, pos, ev, ne)
  if (extra_cov) {
    E <- lp_extra_cov(object, ed, use_re)
    out$extra_cov <- if (l$k > 1L) {
      Matrix::kronecker(matrix(1, l$k, l$k), E)
    } else {
      E
    }
    for (B in new_b) {
      Mr <- matrix(0, length(eta), ncol(B$M))
      Mr[B$rows, ] <- B$M[B$rows, ]
      out$extra_cov <- out$extra_cov +
        Matrix::Matrix(Mr %*% B$S %*% t(Mr), sparse = TRUE)
    }
  }
  out
}

#' The unseen levels' blocks (extra_var_blocks()) of a predictor whose
#' thresholds have group-level effects, over the `n` rows stacked once
#' per threshold: `ed` is the shared predictor's design, which every
#' threshold reads, and `gds` each threshold's own.
#'
#' @noRd
cs_layer_new_levels <- function(object, ed, gds, n, K1) {
  stack <- function(d, ks) {
    lapply(lp_extra_var(object, d, TRUE)$new_levels, function(e) {
      kv <- as.character(e$new_key %||% rep(".", n))
      kv[is.na(kv)] <- paste0(".na.", which(is.na(kv)))
      M <- matrix(0, n * K1, ncol(e$mm))
      for (k in ks) M[(k - 1L) * n + seq_len(n), ] <- e$mm
      e$mm <- M
      e$nas <- as.vector(outer(e$nas, (ks - 1L) * n, `+`))
      e$new_key <- rep(kv, K1)
      e
    })
  }
  nl <- c(stack(ed, seq_len(K1)),
          unlist(Map(stack, gds, seq_along(gds)), recursive = FALSE))
  extra_var_blocks(nl, n * K1)
}

#' `frm_lp_basis()` over the layers of `lp_layers()`: the grid once per
#' layer, layer slowest, so `eta` is `as.numeric()` of the matrix
#' `frm_linpred()` returns. Two predictors' extra variances are independent
#' here, the kriging residuals of two fields; a new level's draw in a block
#' two predictors share is the one case that would covary, and a band over
#' it is read one predictor at a time with `dpar =`.
#'
#' @noRd
lp_basis_layers <- function(object, rspec, layers, newdata, use_re, anl,
                            extra_cov, jc) {
  parts <- lapply(layers, lp_basis_layer, object = object, rspec = rspec,
                  newdata = newdata, use_re = use_re, anl = anl,
                  extra_cov = extra_cov, jc = jc)
  pos <- sort(unique(unlist(lapply(parts, `[[`, "coef_pos"))))
  nr <- vapply(parts, function(p) length(p$eta), 1L)
  rows <- split(seq_len(sum(nr)), rep(seq_along(nr), nr))
  # per threshold of a layer, so a pick reads one threshold, not one dpar
  n <- nr[[1L]] / layers[[1L]]$k
  A <- matrix(0, sum(nr), length(pos))
  for (i in seq_along(parts)) {
    cols <- match(parts[[i]]$coef_pos, pos)
    Ai <- as.matrix(parts[[i]]$A)
    for (j in seq_along(cols)) {
      A[rows[[i]], cols[j]] <- A[rows[[i]], cols[j]] + Ai[, j]
    }
  }
  eta <- unlist(lapply(parts, function(p) as.numeric(p$eta)))
  ev <- unlist(lapply(parts, `[[`, "extra_var"))
  ne <- unlist(lapply(parts, function(p) rep_len(p$nonest, length(p$eta))))
  E <- if (extra_cov) Matrix::bdiag(lapply(parts, `[[`, "extra_cov"))
  L <- sum(vapply(layers, `[[`, 1L, "k"))
  pick <- object[["layer_pick"]]
  keep <- if (is.null(pick)) seq_along(eta) else (pick - 1L) * n + seq_len(n)
  out <- lp_basis_out(object, jc, eta[keep], A[keep, , drop = FALSE], pos,
                      ev[keep], ne[keep])
  if (is.null(pick)) out$layers <- paste0("eta", seq_len(L))
  if (extra_cov) out$extra_cov <- E[keep, keep, drop = FALSE]
  out
}

#' The fixed part `X b` of one linear predictor.
#'
#' A predictor with no fixed column, `disc ~ 0 + gp(x)` or
#' `disc ~ 0 + (1 | g)`, has a zero-column design, and its coefficient
#' slot may not exist at all: `betad` is absent from the estimates when
#' no `disc` or `sigma` column is estimated. `X %*% NULL` stopped
#' fitted() there with "requires numeric/complex matrix/vector
#' arguments", so the empty design is a zero vector of the design's
#' rows, as `build_objective()` forms it on the tape.
#'
#' @noRd
lp_fixed_part <- function(X, est, lp) {
  if (!ncol(X)) return(numeric(nrow(X)))
  drop(as.matrix(X %*% est[[lp[["par"]]]][lp[["idx"]]]))
}

#' eta and the design pieces of one linear predictor, in sample or on
#' newdata. Shared by `predict()` and by the joint delta method for the
#' expected response, so both see exactly the same eta.
#'
#' @noRd
lp_eta_design <- function(object, lp, newdata, use_re, allow_new_levels) {
  est <- object$estimates
  key <- linpred_key(lp[["resp"]], lp[["dpar"]])
  re_parts <- list()
  sm_parts <- list()
  me_parts <- NULL
  nonest <- FALSE
  sm_ids <- which(vapply(object$frame[["re_blocks"]], function(bk) {
    bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres") &&
      any(vapply(bk[["components"]], function(cp) cp$lp_key == key, TRUE))
  }, TRUE))
  # EVERY smooth block is kept at population level, including one whose
  # basis is indexed by a grouping factor. brms removes only the
  # `(... | g)` group-level terms under any re_formula and keeps every
  # smooth; a smooth is a penalized term of the formula rather than an
  # exchangeable group effect, so dropping it answered a different
  # model. `use_re` still
  # governs the group-level blocks below.
  sm_blocks <- object$frame[["re_blocks"]][sm_ids]

  if (is.null(newdata)) {
    X <- patch_mo_cols(object, lp, lp[["X"]])
    mo_rows <- lapply(lp[["mo"]] %||% list(), function(mi) {
      list(codes = mi[["codes"]], m = mi[["mult"]] %||% 1)
    })
    off <- lp[["offset"]]
    n <- nrow(X)   # a subset() response has fewer rows than the frame
    eta <- lp_fixed_part(X, est, lp)
    if (!is.null(lp[["Z"]])) {
      cvec <- coef_b(object)
      if (use_re) {
        eta <- eta + as.numeric(lp_Z(object, lp) %*% cvec)
      } else if (length(sm_blocks)) {
        # population-level: drop the group-level blocks, keep every
        # smooth, gp() and hsgp() curve (sm_blocks is all of them)
        for (bk in sm_blocks) {
          eta <- eta + as.numeric(lp[["Z"]][, bk[["c_idx"]], drop = FALSE] %*%
                                    cvec[bk[["c_idx"]]])
        }
      }
    }
  } else {
    pd <- pred_design(object, lp, newdata, allow_new_levels,
                      use_re = use_re)
    X <- pd$X
    off <- pd$off
    re_parts <- pd$re_parts
    sm_parts <- pd$sm_parts
    nonest <- pd$nonest
    mo_rows <- pd$mo_rows
    me_parts <- pd$me_parts
    n <- nrow(X)
    eta <- lp_fixed_part(X, est, lp)
    cvec <- coef_b(object)
    if (use_re && length(re_parts)) {
      eta <- eta + re_eta(re_parts, cvec, n)
    }
    if (length(sm_parts)) {
      eta <- eta + sm_eta(sm_parts, cvec)
      for (sp in sm_parts) if (!is.null(sp$draw)) eta <- eta + sp$draw
    }
  }
  if (!is.null(off)) eta <- eta + off
  # A non-estimable row has no defined fixed-effect part, so returning
  # the remaining (random-effect, smooth) contributions alone would look
  # like a valid prediction. One warning per call names the culprits.
  if (any(nonest)) {
    frm_warning("Rank-deficient fit: ", sum(nonest), " row(s) of newdata are ",
                "not estimable because they load on the dropped column(s) ",
                paste(lp[["dropped_colnames"]], collapse = ", "),
                "; predicting NA there", call. = FALSE)
    eta[nonest] <- NA_real_
  }
  # a finite-difference standard error moves ONE predictor's eta on every
  # row at once (fit_fd_se(), `b_chain`), which reads d output / d eta
  # off one pair of evaluations where perturbing its coefficients one at
  # a time cost a pair each
  sh <- object[["eta_shift"]]
  if (!is.null(sh) && identical(sh$key, key)) eta <- eta + sh$h
  # a node of a latent that several predictors read (me_node_value())
  if (!is.null(sh$by_key[[key]])) eta <- eta + sh$by_key[[key]]
  list(eta = eta, X = X, off = off, re_parts = re_parts,
       sm_parts = sm_parts, sm_blocks = sm_blocks, nonest = nonest, n = n,
       mo_rows = mo_rows, me_parts = me_parts)
}

#' A standard error that leaves out a variance component is only honest
#' if it says so, so this is a warning rather than a note in the docs.
#' Classed, so a caller that muffles its other warnings (fitted()'s
#' scalar route) can let this one through.
#'
#' @noRd
warn_modes_conditional_se <- function() {
  frm_warning("The fitted objective marginalizes the random effects ",
              "(quadrature = TRUE or importance =), so its covariance ",
              "carries no random-effect block: se.fit is conditional on the ",
              "conditional modes and omits random-effect uncertainty. ",
              "Refit with neither for the full delta method",
              call. = FALSE, class = "frmtmb_modes_conditional_se")
  invisible(NULL)
}

#' The delta method's columns for the `mo()` simplexes of one linear
#' predictor: `d eta / d z` for each term's coordinates `z`, with their
#' positions in the joint covariance. A term contributes
#' `c * D * cumsum(w(z))[code + 1]`, where `c` is the row's coefficient
#' (the population-level one times the multiplier, plus a group-level
#' one that varies it when `use_re`), so the column block is
#' `c * D * cumsum(dw / dz)` at the row's code.
#'
#' Through 0.75.0 the design held the term's VALUE column only, so the
#' standard error of a prediction left the simplex out: it was too small
#' wherever the simplex is uncertain, and finite at a category no row is
#' in, where the prediction moves along a direction the data do not
#' determine (se_mo_gaps()). With these columns jc_nonest() finds that
#' direction and the standard error there is NaN.
#'
#' @noRd
lp_delta_mo <- function(object, lp, ed, use_re, jc) {
  mos <- lp[["mo"]] %||% list()
  rows <- ed[["mo_rows"]]
  if (!length(mos) || length(rows) != length(mos)) return(NULL)
  est <- object$estimates
  rn <- jc$names
  n <- ed[["n"]]
  cvec <- NULL
  A <- NULL
  pos <- integer(0)
  for (k in seq_along(mos)) {
    mi <- mos[[k]]
    z <- est[[mi[["zeta"]]]]
    zpos <- which(rn == mi[["zeta"]])
    if (!length(z) || length(zpos) != length(z)) next
    cf <- rep_len(est[[lp[["par"]]]][lp[["idx"]][mi[["col"]]]] *
                    rows[[k]][["m"]], n)
    if (use_re && length(lp[["Z_mo"]]) && !length(ed[["re_parts"]]) &&
          !is.null(lp[["Z"]]) && nrow(lp[["Z"]]) == n) {
      # the fitted rows: lp$Z holds a group-level mo() column as its
      # placeholder value, so Z b is that row's coefficient
      cvec <- cvec %||% coef_b(object)
      for (zm in lp[["Z_mo"]]) {
        if (!identical(as.integer(zm$mo), k)) next
        cf <- cf + as.vector(lp[["Z"]][, zm$cols, drop = FALSE] %*%
                               cvec[zm$cols])
      }
    }
    if (use_re) {
      for (rp in ed[["re_parts"]]) {
        mr <- rp[["mo_raw"]]
        if (is.null(mr)) next
        cvec <- cvec %||% coef_b(object)
        bk <- rp$bk
        B <- t(matrix(cvec[bk[["c_idx"]]], nrow = bk[["dim"]]))
        for (i in which(mr$k == k)) {
          col <- mr$cf[i]
          v <- mr$M[, col] * B[rp$j, rp$comp$offset + col]
          v[is.na(rp$j)] <- 0
          cf <- cf + v
        }
      }
    }
    Jw <- RTMB::MakeTape(function(x) mo_simplex(x, mi[["chart"]]),
                         z)$jacobian(z)
    Jc <- rbind(0, matrix(apply(Jw, 2L, cumsum), nrow = nrow(Jw)))
    blk <- mi$D * Jc[rows[[k]][["codes"]] + 1L, , drop = FALSE] * cf
    A <- cbind(A, blk)
    pos <- c(pos, zpos)
  }
  if (is.null(A)) return(NULL)
  list(A = A, pos = pos)
}

#' Delta method: `var(eta) = A V A'` over the estimated coefficients (and b
#' when random effects are included). Returns A and the positions of its
#' columns in the joint covariance, so several linear predictors can be
#' combined.
#'
#' The Z matrices span COEFFICIENT space, so their b columns are only
#' `Z` itself while `b` IS the coefficient vector. Two block types make
#' it something else: an `rr` block expands through its loadings (whose
#' `theta` parameters then contribute columns of their own), and an
#' `esicar` block is centered per connected component. Both go through
#' `d cvec/d b` from `rr_jacobians()`, and the need for one is derived
#' from the frame the way `expand_b()` derives it, with the caller's
#' `has_rr` only as a fast path: a cached flag can go stale, and pairing
#' `Z` with `b` through the identity is silent when it is wrong.
#'
#' @noRd
lp_delta_A <- function(object, lp, ed, newdata, use_re, jc, has_rr, rrj) {
  est <- object$estimates
  rn <- jc$names
  X <- ed[["X"]]
  if (is.null(rrj) && (has_rr || frame_needs_expand(object$frame))) {
    rrj <- rr_jacobians(object)
  }
  use_jac <- !is.null(rrj)
  add_b_cols <- function(A, coef_pos, Zc, b_pos, th_pos) {
    if (use_jac) {
      A <- Matrix::cbind2(A, Zc %*% rrj$Jb)
      coef_pos <- c(coef_pos, b_pos)
      for (tc in rrj$th_cols) {
        A <- Matrix::cbind2(A, Zc %*% tc$dvec)
        coef_pos <- c(coef_pos, th_pos[tc$j])
      }
    } else {
      A <- Matrix::cbind2(A, Zc)
      coef_pos <- c(coef_pos, b_pos)
    }
    list(A = A, coef_pos = coef_pos)
  }
  if (lp[["par"]] == "beta") {
    coef_pos <- which(rn == "beta")[lp[["idx"]]]
    A <- X
  } else {
    tpl_len <- length(object$frame[["par_template"]][["betad"]])
    est_rank <- match(lp[["idx"]],
                      setdiff(seq_len(tpl_len),
                              object$frame[["betad_fixed_idx"]]))
    keep <- !is.na(est_rank)
    coef_pos <- which(rn == "betad")[est_rank[keep]]
    A <- X[, keep, drop = FALSE]
  }
  dm <- lp_delta_mo(object, lp, ed, use_re, jc)
  if (!is.null(dm)) {
    A <- if (inherits(A, "Matrix")) Matrix::cbind2(A, dm$A) else {
      cbind(A, dm$A)
    }
    coef_pos <- c(coef_pos, dm$pos)
  }
  if (length(object$frame[["re_blocks"]])) {
    b_pos <- which(rn == "b")
    th_pos <- which(rn == "theta")
    would_add <- if (is.null(newdata)) {
      !is.null(lp[["Z"]]) && (use_re || length(ed[["sm_blocks"]]) > 0L)
    } else {
      (use_re && length(ed[["re_parts"]]) > 0L) || length(ed[["sm_parts"]]) > 0L
    }
    if (!length(b_pos) && would_add) {
      # A marginalized (quadrature) objective has no b in its parameter
      # vector, so the joint covariance carries no random-effect rows to
      # pair the Z columns with. Adding them anyway made A wider than V
      # and the delta method died non-conformable. Report the standard
      # error conditional on the modes instead, and say so, but only
      # where a mode is used: at a level the fit never saw the effect is
      # not a mode, its variance comes from lp_extra_var(), and nothing
      # is left out
      seen <- is.null(newdata) || length(ed[["sm_parts"]]) > 0L ||
        any(vapply(ed[["re_parts"]], function(rp) any(!is.na(rp$j)), NA))
      if (seen) warn_modes_conditional_se()
      return(list(A = A, coef_pos = coef_pos))
    }
    if (is.null(newdata)) {
      if (use_re && !is.null(lp[["Z"]])) {
        upd <- add_b_cols(A, coef_pos, lp_Z(object, lp), b_pos, th_pos)
        A <- upd$A
        coef_pos <- upd$coef_pos
      } else if (!use_re && length(ed[["sm_blocks"]]) && !is.null(lp[["Z"]])) {
        for (bk in ed[["sm_blocks"]]) {
          upd <- sm_delta_cols(object, A, coef_pos,
                               lp[["Z"]][, bk[["c_idx"]], drop = FALSE], bk,
                               b_pos, th_pos, rrj)
          A <- upd$A
          coef_pos <- upd$coef_pos
        }
      }
    } else {
      if (use_re && length(ed[["re_parts"]])) {
        Zn <- re_design_matrix(ed[["re_parts"]], ed[["n"]],
                               object$frame[["n_c"]] %||% length(est[["b"]]))
        upd <- add_b_cols(A, coef_pos, Zn, b_pos, th_pos)
        A <- upd$A
        coef_pos <- upd$coef_pos
      }
      for (sp in ed[["sm_parts"]]) {
        upd <- sm_delta_cols(object, A, coef_pos, sp$Xr, sp$bk, b_pos, th_pos,
                             rrj, sp$krig)
        A <- upd$A
        coef_pos <- upd$coef_pos
      }
    }
  }
  list(A = A, coef_pos = coef_pos)
}

#' Variance sources that are not coefficient uncertainty. A new grouping
#' level (`allow_new_levels`) contributes its block's marginal variance,
#' the population-prediction-interval convention; for `|ID|`-merged blocks
#' that is the JOINT block's slice for this component. An exact `gp()` at
#' an unseen position contributes the GP's own conditional variance
#' (zero at observed positions).
#'
#' @noRd
lp_extra_var <- function(object, ed, use_re) {
  nl <- list()
  # a mean over the new level's effects carries their variance itself
  # (fitted_me_moments()), so the coefficient part leaves it out
  if (use_re && length(ed[["re_parts"]]) && !isTRUE(object[["me_no_extra"]])) {
    th <- object$estimates[["theta"]]
    for (rp in ed[["re_parts"]]) {
      nas <- which(is.na(rp$j))
      if (!length(nas)) next
      bk <- rp$bk
      # the levels ARE the structure there, so there is no marginal
      # variance to hand an unseen one
      if (cs_levels_coupled(bk)) next
      S <- cs_entry(bk[["covstruct"]])$vcov(th[bk[["theta_idx"]]],
        bk)
      # a Student-t block's registry vcov() is the SCALE matrix; the
      # variance an unseen level contributes is nu/(nu-2) times it. The
      # interval is still built as a gaussian one, so it is the right
      # variance around a heavier-tailed truth, not the right quantile
      if (is_student_block(bk)) S <- S * student_var_factor(bk[["dist_nu"]])
      nl[[length(nl) + 1L]] <- list(
        bk = bk,
        S = S,
        cols = rp$comp$offset + seq_len(rp$comp$dim),
        mm = rp$mm, nas = nas, new_key = rp$new_key
      )
    }
  }
  gp <- list()
  krig <- list()
  for (sp in ed[["sm_parts"]]) {
    if (!is.null(sp$extra_var)) gp[[length(gp) + 1L]] <- sp$extra_var
    if (!is.null(sp$krig)) krig[[length(krig) + 1L]] <- sp$krig
  }
  list(new_levels = nl, gp = gp, krig = krig)
}

#' The conditional covariance of an exact `gp()`'s latent field at the
#' unseen rows of one prediction, given its values at the fitted
#' positions: `w w' * (k(X, X) - Xw K Xw')`, with `K Xw' = Ks'`. Rows at
#' an observed position carry none, so only the unseen rows `krig$rows`
#' are returned. Its diagonal is the `extra_var` `pred_design()` stores,
#' and is set to it so the two cannot drift apart by a rounding.
#'
#' A 2000-row grid makes this a 32 MB matrix, and the version that formed
#' it whole held seven of them at once: `outer()` alone makes three.
#' It is filled instead in
#' column blocks of about 4 MB, the upper triangle computed and mirrored,
#' so the result is the only `n x n` beside the one over the distinct
#' positions, when rows repeat one, and is symmetric as stored; a
#' numeric `by` scales it in the same blocks. The
#' kriging term is `A A'` with `A = Ks R^-1`, `R' R = K`.
#'
#' @noRd
gp_krig_cov <- function(krig) {
  # pred_design() builds `krig` in correlation units; the diagonal is
  # scaled in the order `extra_var` is, so the two agree to the bit.
  # Rows at one position are one draw of the field, so the covariance is
  # formed over the distinct positions and each row reads its
  # position's row: two such rows covary by exactly its variance and a
  # difference between them cancels exactly, on any BLAS
  key <- pos_rowkey(krig$X)
  u <- which(!duplicated(key))
  idx <- match(key, key[u])
  X <- krig$X[u, , drop = FALSE]
  th <- krig$theta
  n <- nrow(X)
  sd2 <- krig$sd2
  w <- krig$w
  scaled <- any(w != 1)
  rho2 <- vapply(seq_len(ncol(X)), function(j) {
    2 * (if (isTRUE(krig$bk[["gp_iso"]])) exp(th[2]) else exp(th[1 + j]))^2
  }, 0)
  pq <- gp_krig_root(krig)
  P <- pq$P[u, , drop = FALSE]
  Q <- pq$Q[u, , drop = FALSE]
  S <- matrix(0, n, n)
  step <- max(1L, floor(2^19 / n))
  for (c0 in seq(1L, n, by = step)) {
    cc <- c0:min(n, c0 + step - 1L)
    r <- seq_len(max(cc))
    E <- 0
    for (j in seq_along(rho2)) {
      E <- E + outer(X[r, j], X[cc, j], "-")^2 / rho2[j]
    }
    K <- if (identical(gp_cov_of(krig$bk), "exp_quad")) exp(-E) else
      gp_kern_xy(X[r, , drop = FALSE], X[cc, , drop = FALSE], th, krig$bk)
    B <- sd2 * (K - tcrossprod(P[r, , drop = FALSE],
                               Q[cc, , drop = FALSE]))
    # the block on the diagonal is written by both assignments below, so
    # it is made symmetric first
    dd <- r >= c0
    B[dd, ] <- (B[dd, , drop = FALSE] + t(B[dd, , drop = FALSE])) / 2
    S[r, cc] <- B
    S[cc, r] <- t(B)
  }
  # written by index, because `diag<-` is a closure that copies S whole
  S[cbind(seq_len(n), seq_len(n))] <- sd2 * pmax((1 + gp_nugget) -
                                                   krig$rs[u], 0)
  if (n < length(idx)) S <- S[idx, idx, drop = FALSE]
  if (scaled) {
    # gp(x, by = <numeric>), scaled a column block at a time, because
    # `S * outer(w, w)` holds two more n x n beside S. Each entry is
    # S[i, j] * (w[i] * w[j]) as before, and a product of two doubles
    # does not depend on their order, so S stays symmetric to the bit
    # and its diagonal stays `extra_var`'s `w^2 * v`
    m <- length(w)
    step <- max(1L, floor(2^19 / m))
    for (c0 in seq(1L, m, by = step)) {
      cc <- c0:min(m, c0 + step - 1L)
      S[, cc] <- S[, cc, drop = FALSE] * outer(w, w[cc])
    }
  }
  S
}

#' The kriging term `Ks K^-1 Ks'` of `gp_krig_cov()` as `P Q'`: `P = Q =
#' Ks R^-1` with `R' R = K` as `pred_design()` formed it, so that the
#' product is symmetric; `Xw Ks'` where K's factor failed. The variance,
#' the covariance and the draw's factor (`gp_krig_factor()`) all take
#' it, with `krig$rs`, its diagonal.
#'
#' @noRd
gp_krig_root <- function(krig) {
  if (is.null(krig$P)) list(P = krig$Xw, Q = krig$Ks) else
    list(P = krig$P, Q = krig$P)
}

#' The variance that is not coefficient uncertainty as a full `n x n`
#' covariance over the rows of one prediction: every exact `gp()`
#' kriging residual and every new grouping level's draw.
#'
#' Two rows covary when they load the same draw. A kriging residual is
#' one draw of the field for every unseen row of that sub-GP, so its
#' block is `gp_krig_cov()`. A new level is one draw per (block, level)
#' key, `extra_var_blocks()`'s grouping, so its part is `M S M'` over the
#' rows that key reaches; two different unseen levels are independent
#' draws and contribute nothing off the diagonal. Its diagonal is
#' `lp_extra_var_vec()`.
#'
#' @noRd
lp_extra_cov <- function(object, ed, use_re) {
  n <- ed[["n"]]
  ev <- lp_extra_var(object, ed, use_re)
  blocks <- list()
  for (B in extra_var_blocks(ev$new_levels, n)) {
    Mr <- B$M[B$rows, , drop = FALSE]
    blocks[[length(blocks) + 1L]] <- list(rows = B$rows,
                                          C = Mr %*% B$S %*% t(Mr))
  }
  for (kg in ev$krig) {
    blocks[[length(blocks) + 1L]] <- list(rows = kg$rows,
                                          C = gp_krig_cov(kg))
  }
  # one latent value per row, or per level under me(gr = ): rows that read
  # one value covary through it, and every other pair is independent
  for (mp in ed[["me_parts"]]) {
    for (r in split(seq_len(n), mp$J)) {
      gs <- mp$g[r] * mp$sd[r]
      blocks[[length(blocks) + 1L]] <- list(rows = r, C = outer(gs, gs))
    }
  }
  # the diagonal is the vector predict() adds, to the bit, so a band
  # built from this matrix and a standard error from se.fit agree
  extra_cov_assemble(blocks, n, lp_extra_var_vec(object, ed, use_re))
}

#' Blocks `list(rows, C)` summed into one `n x n` covariance. Each source
#' is a block over the rows that share its draw, so the matrix is sparse
#' unless the blocks cover most of it, and then dense. With no block
#' nothing is allocated. `dg`, when given, replaces the diagonal.
#'
#' @noRd
extra_cov_assemble <- function(blocks, n, dg = NULL) {
  if (!length(blocks)) {
    return(Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                x = numeric(0), dims = c(n, n)))
  }
  nnz <- sum(vapply(blocks, function(b) length(b$rows)^2, 0))
  if (nnz > n^2 / 4) {
    r1 <- blocks[[1L]]$rows
    if (length(blocks) == 1L && length(r1) == n && all(r1 == seq_len(n))) {
      # the one block is the matrix. Its caller still holds it, so writing
      # the diagonal would copy it; a kriging block already has dg's
      # diagonal (gp_krig_cov()), and then nothing is written
      out <- blocks[[1L]]$C
      if (!is.null(dg) && identical(diag(out), dg)) dg <- NULL
    } else {
      out <- matrix(0, n, n)
      for (k in seq_along(blocks)) {
        r <- blocks[[k]]$rows
        out[r, r] <- if (k == 1L) blocks[[k]]$C else
          out[r, r] + blocks[[k]]$C
      }
    }
    if (!is.null(dg)) diag(out) <- dg
    return(out)
  }
  ii <- unlist(lapply(blocks, function(b) rep(b$rows, length(b$rows))))
  jj <- unlist(lapply(blocks, function(b) {
    rep(b$rows, each = length(b$rows))
  }))
  xx <- unlist(lapply(blocks, function(b) as.vector(b$C)))
  if (is.null(dg)) {
    # repeated (i, j) pairs are summed
    return(Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(n, n)))
  }
  off <- ii != jj
  # a row with no value has an NA here, which stays that row's
  on <- which(is.na(dg) | dg != 0)
  Matrix::sparseMatrix(i = c(ii[off], on), j = c(jj[off], on),
                       x = c(xx[off], dg[on]), dims = c(n, n))
}

#' One draw of an exact `gp()`'s kriging residual at the unseen rows of
#' `krig`, from its joint conditional law `gp_krig_cov()`.
#'
#' Drawn once per DISTINCT position and copied, so two rows at one
#' position carry one value exactly, then multiplied by each row's `by`
#' value. The law is the smooth conditional covariance plus the nugget,
#' `gp_nugget * sd^2`, as white noise per distinct position, which is
#' how the fit's latent values carry it.
#'
#' A sampler calls this once per posterior draw, and a dense factor of
#' the smooth part cost an `n x n` kernel and an `n^3` Cholesky per draw.
#' The smooth part is close
#' to low rank at the positions a grid asks for, so it is factored by a
#' pivoted Cholesky that builds only the kernel columns it pivots on and
#' stops once every remaining conditional variance is below
#' `gp_krig_tol` of the prior variance. What remains is added to the
#' white part, so each row's variance is still its `extra_var`; only
#' correlations below `gp_krig_tol` are dropped, a millionth of the
#' nugget.
#'
#' @noRd
gp_krig_draw <- function(krig) {
  fc <- gp_krig_factor(krig)
  v <- sqrt(fc$white) * stats::rnorm(length(fc$white))
  if (ncol(fc$L)) v <- v + as.vector(fc$L %*% stats::rnorm(ncol(fc$L)))
  krig$w * (sqrt(krig$sd2) * v)[fc$idx]
}

#' The factor `gp_krig_draw()` draws from, in correlation units: the
#' smooth part's pivoted Cholesky columns `L` and the white variance
#' `white` over the distinct positions, and `idx` from each row to its
#' position. `L L' + diag(white)`, scaled by `sd^2 w w'` at `idx`, is
#' `gp_krig_cov()`.
#'
#' @noRd
gp_krig_factor <- function(krig) {
  key <- pos_rowkey(krig$X)
  u <- !duplicated(key)
  Xu <- krig$X[u, , drop = FALSE]
  pq <- gp_krig_root(krig)
  P <- pq$P[u, , drop = FALSE]
  Qr <- pq$Q[u, , drop = FALSE]
  n <- nrow(Xu)
  th <- krig$theta
  rho2 <- vapply(seq_len(ncol(Xu)), function(j) {
    2 * (if (isTRUE(krig$bk[["gp_iso"]])) exp(th[2]) else exp(th[1 + j]))^2
  }, 0)
  # the smooth part's conditional variance, in correlation units, as
  # extra_var has it
  d <- pmax(1 - krig$rs[u], 0)
  d0 <- d
  L <- matrix(0, n, min(n, 32L))
  k <- 0L
  repeat {
    j <- which.max(d)
    if (!length(j) || d[j] <= gp_krig_tol) break
    # past about a quarter of the positions the column-at-a-time loop
    # is slower than the whole kernel and one LAPACK factor (both
    # regimes measured), so a high-rank grid takes the dense route
    if (k >= n / 4) {
      return(gp_krig_factor_dense(Xu, P, Qr, rho2, d0, key, u, krig))
    }
    k <- k + 1L
    if (k > ncol(L)) L <- cbind(L, matrix(0, n, min(n, 2L * ncol(L)) -
                                            ncol(L)))
    Q <- 0
    for (a in seq_len(ncol(Xu))) Q <- Q + (Xu[, a] - Xu[j, a])^2 / rho2[a]
    kj <- if (identical(gp_cov_of(krig$bk), "exp_quad")) exp(-Q) else
      as.vector(gp_kern_xy(Xu, Xu[j, , drop = FALSE], th, krig$bk))
    col <- kj - as.vector(P %*% Qr[j, ])
    if (k > 1L) {
      col <- col - as.vector(L[, seq_len(k - 1L), drop = FALSE] %*%
                               L[j, seq_len(k - 1L)])
    }
    col <- col / sqrt(d[j])
    # the pivot's own entry is its remaining variance's root, so that
    # variance is used up exactly and the row cannot be picked again
    col[j] <- sqrt(d[j])
    L[, k] <- col
    d <- pmax(d - col^2, 0)
    d[j] <- 0
  }
  list(L = L[, seq_len(k), drop = FALSE], white = gp_nugget + d,
       idx = match(key, key[u]))
}

#' `gp_krig_factor()`'s dense route for a high-rank grid: the smooth
#' conditional covariance over the distinct positions whole, in
#' correlation units, and LAPACK's pivoted Cholesky with the same
#' stopping rule, `gp_krig_tol`. What the factor leaves of each
#' position's variance joins the white part, as in the pivoted loop, so
#' `L L' + diag(white)` is the same law.
#'
#' @noRd
gp_krig_factor_dense <- function(Xu, P, Qr, rho2, d, key, u, krig) {
  E <- 0
  for (a in seq_len(ncol(Xu))) {
    E <- E + outer(Xu[, a], Xu[, a], "-")^2 / rho2[a]
  }
  K <- if (identical(gp_cov_of(krig$bk), "exp_quad")) exp(-E) else
    gp_kern_xy(Xu, Xu, krig$theta, krig$bk)
  C <- K - tcrossprod(P, Qr)
  C <- (C + t(C)) / 2
  # the diagonal as extra_var has it, so the two cannot drift apart
  diag(C) <- d
  R <- suppressWarnings(chol(C, pivot = TRUE, tol = gp_krig_tol))
  r <- attr(R, "rank")
  L <- t(R[seq_len(r), order(attr(R, "pivot")), drop = FALSE])
  list(L = L, white = gp_nugget + pmax(d - rowSums(L^2), 0),
       idx = match(key, key[u]))
}

# Where gp_krig_draw() stops factoring: a conditional variance this small
# against the prior's is drawn as white noise. A millionth of frmtmb's
# nugget, and below the rounding of the kriging solve that produced it.
gp_krig_tol <- 1e-12

#' Collect the new-level variance sources into INDEPENDENT DRAWS.
#'
#' Two `lp_extra_var()` entries load the SAME draw exactly when they
#' name the same block and, on that row, the same level of it. Summing
#' their design rows first and taking one quadratic form is then the
#' right answer, and it is not the same as adding the two quadratic
#' forms: the shared draw contributes `(w1 + w2)^2 S`, two distinct
#' draws contribute `w1^2 S + w2^2 S`.
#'
#' Three cases meet here, and the grouping key settles all three.
#' Components of one `|ID|`-merged block, and one block appearing in
#' several linear predictors, always name one level per row, so they
#' share a key and their cross-covariance is kept. A multi-membership
#' term is the case where one block contributes SEVERAL entries per row
#' - one per member - and whether two of them are one draw depends on
#' the data: `allow_new_levels = TRUE` on a row whose two members carry
#' the same unseen label is one draw, two different unseen labels are
#' two. `new_key` carries the label that decides it; entries without
#' one (every single-membership term) key on a constant, which
#' reproduces the one-level-per-row grouping.
#'
#' @noRd
extra_var_blocks <- function(nl, n, weights = NULL) {
  out <- list()
  for (idx in seq_along(nl)) {
    e <- nl[[idx]]
    if (!length(e$nas)) next
    kv <- e$new_key %||% rep(".", n)
    # a missing level label (conditional_effects() grids write NA for
    # "a group the fit did not see") is its own unseen level per row;
    # left NA, the row matched no key below and lost its variance
    if (anyNA(kv)) kv[is.na(kv)] <- paste0(".na.", which(is.na(kv)))
    w <- if (is.null(weights)) rep(1, n) else weights[[idx]]
    bkey <- as.character(e$bk[["c_idx"]][1L])
    for (lev in unique(kv[e$nas])) {
      rows <- e$nas[!is.na(kv[e$nas]) & kv[e$nas] == lev]
      if (!length(rows)) next
      key <- paste0(bkey, "\r", lev)
      B <- out[[key]] %||% list(S = e$S, M = matrix(0, n, e$bk[["dim"]]),
                                rows = integer(0), bk = e$bk)
      B$M[rows, e$cols] <- B$M[rows, e$cols] +
        w[rows] * e$mm[rows, , drop = FALSE]
      B$rows <- union(B$rows, rows)
      out[[key]] <- B
    }
  }
  out
}

#' The variance that is not coefficient uncertainty of a function of
#' several linear predictors, through its gradient `grad[[d]]` on each
#' (one value per row): `evs[[d]]` is predictor `d`'s `lp_extra_var()`
#' and `eds[[d]]` its design. A new level's block whose components sit in
#' several predictors enters once, through the summed gradient over its
#' own component space, so the within-block covariance across the
#' predictors is kept: added per predictor, a `|p|` block's correlation
#' was lost. One `me()` call is one latent whichever predictors read it,
#' so its terms add before the square. Added to `out`, one per row.
#'
#' @noRd
extra_var_grad <- function(evs, eds, grad, out) {
  n <- length(out)
  nl_all <- list()
  nl_grad <- list()
  for (dnm in names(evs)) {
    for (nl in evs[[dnm]]$new_levels) {
      nl_all[[length(nl_all) + 1L]] <- nl
      nl_grad[[length(nl_grad) + 1L]] <- grad[[dnm]]
    }
  }
  for (B in extra_var_blocks(nl_all, n, nl_grad)) {
    Mr <- B$M[B$rows, , drop = FALSE]
    out[B$rows] <- out[B$rows] + rowSums((Mr %*% B$S) * Mr)
  }
  for (dnm in names(evs)) {
    for (gv in evs[[dnm]]$gp) out <- out + grad[[dnm]]^2 * gv
  }
  by_call <- list()
  for (dnm in names(evs)) {
    for (e in eds[[dnm]][["me_parts"]]) {
      if (is.na(e$k)) {
        out <- out + (grad[[dnm]] * e$g * e$sd)^2
        next
      }
      key <- as.character(e$k)
      by_call[[key]] <- (by_call[[key]] %||% 0) + grad[[dnm]] * e$g * e$sd
    }
  }
  for (v in by_call) out <- out + v^2
  out
}

#' Central-difference gradient of the expected response with respect to
#' one dpar's linear predictor. Analytic gradients exist for the simple
#' `mean_fn` forms, but the family set (and the truncated means) is wide
#' enough that one differencing rule beats a table of hand derivatives;
#' every `mean_fn` is elementwise, so a whole column of the Jacobian costs
#' two evaluations. The step is relative so it survives both tiny and
#' large etas.
#'
#' @noRd
mean_eta_grad <- function(fam, dp, av, dnm, link, eta) {
  h <- 1e-5 * pmax(1, abs(eta))
  dp_hi <- dp
  dp_lo <- dp
  dp_hi[[dnm]] <- link$linkinv(eta + h)
  dp_lo[[dnm]] <- link$linkinv(eta - h)
  (response_mean(fam, dp_hi, av) - response_mean(fam, dp_lo, av)) / (2 * h)
}

#' Delta-method SEs for the expected response of a family whose mean is
#' not the mu dpar (zero-inflation, hurdles, lognormal, trials-binomial,
#' or any truncated response). The mean runs through EVERY dpar's linear
#' predictor, so the gradient row stacks `dm/deta_k` times each predictor's
#' own A matrix and the quadratic form is taken over the JOINT
#' coefficient covariance: the cross-dpar covariances (and the shared b
#' block) are part of the answer, not an afterthought. The mean is at
#' the random-effect modes and the b block of the joint covariance puts
#' their uncertainty in the standard error, as for eta.
#'
#' @noRd
predict_mean_se <- function(object, rspec, newdata, use_re,
                            allow_new_levels) {
  fam <- rspec$family
  rnm <- rspec$resp_name
  jc <- get_joint_cov(object)
  has_rr <- isTRUE(object$frame[["has_rr"]])
  rrj <- if (has_rr) rr_jacobians(object)
  dnames <- names(rspec$dpars)
  eds <- list()
  das <- list()
  evs <- list()
  dp <- list()
  for (dnm in dnames) {
    lp <- object$frame[["linpreds"]][[linpred_key(rnm, dnm)]]
    if (!is.null(lp[["nl_body"]])) {
      # the body's taped Jacobian is its design, and what its parts read
      # beside the coefficients enters as this predictor's own variance
      lb <- lp_basis_nl(object, lp, rspec, newdata, use_re, allow_new_levels,
                        jc)
      eds[[dnm]] <- list(eta = lb$eta, n = length(lb$eta),
                         nonest = lb$nonest)
      das[[dnm]] <- list(A = lb$A, coef_pos = lb$coef_pos)
      evs[[dnm]] <- list(new_levels = list(),
                         gp = if (any(lb$extra_var != 0)) list(lb$extra_var))
      dp[[dnm]] <- lp[["link"]]$linkinv(lb$eta)
      next
    }
    ed <- lp_eta_design(object, lp, newdata, use_re, allow_new_levels)
    eds[[dnm]] <- ed
    das[[dnm]] <- lp_delta_A(object, lp, ed, newdata, use_re, jc,
                             has_rr, rrj)
    evs[[dnm]] <- lp_extra_var(object, ed, use_re)
    dp[[dnm]] <- lp[["link"]]$linkinv(ed[["eta"]])
  }
  n <- eds[[1L]]$n
  av <- if (is.null(newdata)) {
    object$frame[["aterm_values"]][[rnm]]
  } else {
    aterms_for_newdata(rspec, newdata)
  }
  m <- response_mean(fam, dp, av)
  if (is.null(m) || !is.numeric(m) || !is.null(dim(m)) || length(m) != n) {
    frm_stop("se.fit is not available for the expected response of family '",
             fam[["family"]], "': its mean is not one number per observation",
             call. = FALSE,
             package = frm_family_package(fam))
  }

  grad <- list()
  for (dnm in dnames) {
    lp <- object$frame[["linpreds"]][[linpred_key(rnm, dnm)]]
    grad[[dnm]] <- mean_eta_grad(fam, dp, av, dnm, lp[["link"]], eds[[dnm]]$eta)
  }

  # one gradient row per observation over the union of coefficient
  # positions; predictors that share a coefficient (the b block) add
  pos_all <- unique(unlist(lapply(das, `[[`, "coef_pos")))
  # beside a latent residual the gradient spans every latent and is
  # stacked sparse; the loop below fills the dense one
  stacked <- jc_is_sparse(jc)
  G <- if (stacked) {
    jcs_stack_grad(das, grad, dnames, pos_all, n)
  } else {
    matrix(0, n, length(pos_all))
  }
  for (dnm in if (stacked) character(0) else dnames) {
    cp <- das[[dnm]]$coef_pos
    if (!length(cp)) next
    cols <- match(cp, pos_all)
    Ak <- as.matrix(das[[dnm]]$A) * grad[[dnm]]
    if (anyDuplicated(cols)) {
      for (j in seq_along(cols)) {
        G[, cols[j]] <- G[, cols[j]] + Ak[, j]
      }
    } else {
      G[, cols] <- G[, cols] + Ak
    }
  }
  var_m <- pmax(jc_rowvar(jc, G, pos_all), 0)
  lost_dir <- jc_nonest(jc, G, pos_all)
  # (`|` drops it; the rows added below are not of that kind)
  nocurv <- attr(lost_dir, "nocurv")
  size_lost <- attr(lost_dir, "size")
  # a row the derivative calls determined, which a limit direction moves
  # within its level range (se_limit_ranges()): the mean at the moved
  # predictors, with the ends at their limits where the direction is an
  # undetermined parameter
  if (length(jc$limit_range)) {
    preds <- list()
    lks <- list()
    for (dnm in dnames) {
      lk <- object$frame[["linpreds"]][[linpred_key(rnm, dnm)]][["link"]]
      if (!is.function(lk$linkinv) || is.null(das[[dnm]]$A)) next
      preds[[dnm]] <- list(eta = eds[[dnm]]$eta, A = das[[dnm]]$A,
                           coef_pos = das[[dnm]]$coef_pos)
      lks[[dnm]] <- lk
    }
    at <- function(etas) {
      dk <- dp
      for (dnm in names(etas)) dk[[dnm]] <- lks[[dnm]]$linkinv(etas[[dnm]])
      as.numeric(response_mean(fam, dk, av))
    }
    lost_dir <- lost_dir | jc_limit_extrap(jc, preds, at, sqrt(var_m))
  }
  attr(lost_dir, "nocurv") <- nocurv
  attr(lost_dir, "size") <- size_lost

  var_m <- extra_var_grad(evs, eds, grad, var_m)

  se_m <- sqrt(var_m)
  names(se_m) <- names(m)   # the one-predictor path labels both alike
  nonest <- Reduce(`|`, lapply(eds, function(e) {
    rep(e$nonest, length.out = n)
  }))
  if (any(nonest)) se_m[nonest] <- NA_real_
  se_m[lost_dir] <- NaN
  se_pred_warn(lost_dir, fit = object)
  out <- list(fit = m, se.fit = se_m)
  if (is.null(newdata)) {
    out$fit <- napred(object, out$fit)
    out$se.fit <- napred(object, out$se.fit)
  }
  out
}

#' @export
model.frame.frmtmb_fit <- function(formula, ...) {
  # the stored combined frame survives even when the caller's data
  # environment is gone (lme4 test-formulaEval.R bug class)
  frm_check_dots(...)
  formula$frame[["data_frame"]]
}

#' Reinsert NAs for `na.exclude` fits (`napredict` is a no-op for
#' `na.omit`).
#'
#' @noRd
napred <- function(fit, x) {
  stats::napredict(fit$frame[["na_action"]], x)
}

#' Fitted values
#'
#' brms's `fitted()`: a summary of the expected response, in the columns
#' `Estimate`, `Est.Error`, `Q2.5` and `Q97.5`. The estimate is the
#' modelled response at the estimates, conditional on the random-effect
#' modes, which is `frm_linpred(object, type = "response")` on the
#' training data for every family.
#'
#' A maximum-likelihood fit has no draws to summarize, so `Est.Error` is
#' the delta-method standard error [frm_linpred()] reports for the same
#' quantity, and the `Q` columns are the Wald interval at those
#' probabilities. The estimate is at the modes, and the standard error
#' carries the uncertainty in them: at a grouping level the fit saw,
#' the level's group effect enters with its covariance taken jointly
#' with the fixed effects from the joint precision, the frequentist
#' analogue of the posterior of that effect in brms's
#' `posterior_epred()`. The interval covers the expected response at a
#' known level with the nominal coverage averaged over the groups, not
#' for one group's realized effect. The interval is around the EXPECTED
#' response and
#' carries no observation noise; [predict.frmtmb_fit()] is the
#' predictive interval that does.
#'
#' A nonlinear body's `Est.Error` is the delta method through the body's
#' taped Jacobian. A predictor whose standard error this package cannot
#' produce, such as a structured likelihood, reports `NA` in `Est.Error`
#' and in the `Q` columns rather than a number it does not have. The
#' estimate is unaffected.
#'
#' The `Q` columns are the interval on the scale of the link, mapped through its
#' inverse, so they stay in the support of the expected response, and they are
#' not symmetric about the estimate unless the link is the identity.
#'
#' @section New rows of a model with me():
#' A new row has no latent value, and brms's draws take one from `N(x, sdx)`.
#' The estimate here is the mean of the expected response over that draw, by
#' Gauss-Hermite quadrature on the response scale. On a log link it is `exp((b
#' sdx)^2 / 2)` times the value at `x`, and on an identity link it is that
#' value. `Est.Error` holds the draw's variance beside the coefficients', so it
#' is not coefficient uncertainty alone, and the `Q` columns are the draw's
#' quantiles. `frm_linpred()` stays at the observed `x`. Two predictors that
#' read one term read one latent value, a stated divergence from brms, and a
#' category probability is a joint function of both, so its mean moves: 0.3336
#' against brms's 0.3106. A mixture and a `mu` with a `zi` that read one term do
#' the same.
#'
#' The product of two `me()` values on one row is read at first order: its mean is
#' low by 7 percent at 0.8 and 0.6 on a log link.
#'
#' A `me()` value that a nonlinear parameter reads is one of the draws below:
#' `fitted()` integrates the body over it. `frm_linpred(se.fit = TRUE)` and
#' [frm_lp_basis()] read it through the body at first order.
#'
#' @section The draws of a new row:
#' A new row can read three draws that are not coefficient uncertainty: a
#' `me()` value, a latent residual, and with `allow_new_levels = TRUE` the
#' effects of a grouping level the fit did not see. brms draws each of them,
#' and its `posterior_epred()` averages over them; a new level is drawn as
#' brms's `sample_new_levels = "gaussian"` draws it, not as its default
#' `"uncertainty"`. The estimate here is that mean. On a log link that reads
#' the mean, and on a lognormal's `mu`, it is the closed form: `exp(v / 2)`
#' times the value at the draws' mean of 0, with `v` their variance on the
#' link scale, so at a new level of `(1 | g)` at sd 1 it is 1.65 times the
#' median. Elsewhere it is Gauss-Hermite quadrature over the draws. The
#' draws are independent of each other, and each one moves every predictor
#' that reads it, so a latent on `mu` beside a `me()` value on `hu` is read
#' in two dimensions; a draw that moves no cell of what is read costs
#' nothing. `sample_new_levels = "old_levels"` reads a level the fit saw and
#' takes no mean. `scale = "linear"` stays at the effects' mean, with their
#' variance in `Est.Error`.
#'
#' `Est.Error` is the draws' sd beside the coefficients'. At a new level it
#' holds the block's estimated sd as known: the sd's own uncertainty is not
#' in it, where brms's posterior carries it (0.90 of brms's on a poisson
#' `(1 | g)` of 40 groups). With two or more directions the `Q` columns are
#' the draw's quantiles along the direction in which the value moves most,
#' widened to the whole variance, and covered 0.926 to 0.957 of the draws'
#' own distribution on four hurdle rows. Past two directions the rule is
#' checked against two fewer nodes, and a warning of class
#' `frmtmb_draw_rule` gives the change when the sd moves by more than 2
#' percent. Past four directions that move the value, the four that move it
#' most are kept, with a warning of class `frmtmb_draw_dims`.
#'
#' One mean does not exist. A lognormal mean is `exp(mu + sigma^2 / 2)`, and
#' when `sigma` reads a draw on its log link, the exact mean over the draw is
#' infinite at any size of the draw, from its far tail. This holds for a
#' lognormal component's `sigma<k>` of a mixture and for a nonlinear
#' parameter that a body for `sigma` reads, and at any positive size of
#' the draw, a group sd near 0 among them: at a fitted sd of 1.92e-5, where
#' frmtmb 0.87.1 read the plug-in 1.93343, the mean is still infinite. The
#' estimate and `Est.Error` of such a row are then `NA`, with one warning
#' per call of class
#' `frmtmb_mean_not_finite`. The mean of a sampler's draws is finite there,
#' but it grows with their number: on a lognormal mixture where a sigma
#' reads a draw of link sd 0.555, means of 4000 draws read 2.455 to 2.666
#' over 20 seeds, and the 11-node Gauss-Hermite rule read 222685. The `Q`
#' columns are the draw's quantiles. Any other mean whose rule does not
#' settle as it grows from 21 or 41 nodes reads the 11-node Gauss-Hermite
#' mean and sd,
#' which reach 5.19 sds of the draw as a sampler's draws do, with a warning
#' of class `frmtmb_mean_unsettled`: such a mean can be finite, as the mean
#' of a periodic body under a draw of large sd is.
#'
#' At a row whose `mi()` value left the objective, a reader's fit reads the
#' value's mean. Under a nonlinear link this is below brms's average: a median
#' of 25% for a log link on a Gamma value of shape 1.2.
#'
#' @section A distributional parameter with no predictor:
#' With `scale = "linear"`, `dpar` reads a distributional parameter with no
#' predictor on its link scale, as it reads one with a predictor. This diverges
#' from brms 2.24.0, which returns the stored natural value. For one model, brms
#' reads 7.48 with `shape` unmodeled and 2.01 with `shape ~ 1`, and frmtmb reads
#' 2.01 in both. On another fit, frmtmb reads 0.776 where brms reads 2.17.
#' `scale = "response"` reads the natural value in both packages.
#'
#' @param object A `frmtmb_fit`.
#' @param newdata Optional data frame to evaluate on. Defaults to the
#'   training data.
#' @param re_formula Which group-level terms enter the answer: `NULL`
#'   (default) keeps all of them, `NA` keeps none, and a one-sided
#'   formula keeps the terms it names, as in brms (see [frm_linpred()]).
#'   brms's spelling, and the only one: lme4's `re.form` is not
#'   accepted here.
#' @param scale `"response"` (default) for the modelled response, or
#'   `"linear"` for the linear predictor. brms's spelling of what
#'   [predict.frmtmb_fit()] calls `type`.
#' @param resp For multivariate fits: the response or responses to
#'   report. `NULL` (default) reports all of them, as brms does.
#' @param dpar Which distributional parameter to report instead of the
#'   mean.
#' @param nlpar brms's name for a non-linear parameter, which is a
#'   distributional parameter here: a synonym for `dpar`, and giving
#'   both is an error.
#' @param ndraws brms's number of posterior draws to summarize. It sets
#'   the Monte Carlo error of brms's answer, not the quantity answered,
#'   and a maximum-likelihood fit answers that quantity at its estimate
#'   with no Monte Carlo error. So it is accepted, changes nothing, and
#'   a message says so.
#' @param draw_ids,sort,summary,robust brms's arguments, in brms's
#'   positions so that a positional brms call asks the same question.
#'   Each needs posterior draws, and a maximum-likelihood fit has none,
#'   so each is refused by name with the reason and with the place it
#'   does work: `frmtmb.sample`'s `posterior_epred()`. The default of
#'   each is accepted and changes nothing.
#' @param probs Probabilities of the two quantile columns. brms takes
#'   the posterior quantiles there; here they are the ends of the Wald
#'   interval at those probabilities.
#' @param allow_new_levels Predict unseen grouping-factor levels at the
#'   population level instead of erroring, as in
#'   [frm_linpred()].
#' @param sample_new_levels brms's argument. `"gaussian"`, or `NULL`
#'   for it: an unseen level's effect is taken from its block's
#'   estimated covariance, so its variance widens `Est.Error` and the
#'   interval. `"old_levels"` gives each unseen level one seen level of
#'   its grouping factor, chosen at random once per call as brms
#'   chooses it (and as [predict.frmtmb_fit()] chooses it), and every
#'   term of that factor reads the same seen level: the row takes that
#'   level's fitted effects, and its `Est.Error` carries their
#'   conditional variance rather than the marginal one. One choice
#'   serves every response of a multivariate call. Two different unseen
#'   values of one `mm()` term read two seen levels; brms 2.24.0 gives
#'   them one, because it numbers unseen values per member rather than
#'   by value. It acts only with `allow_new_levels = TRUE`, as in brms. `"uncertainty"` chooses a
#'   level per posterior draw, and a maximum-likelihood fit has none, so
#'   it is refused by name.
#' @param ... Refused. An argument this method does not have is an
#'   error naming it, because a swallowed `re_formula` returned the
#'   conditional fit and said nothing.
#' @return An `n x 4` matrix with the columns `Estimate`, `Est.Error`
#'   and one per entry of `probs`. For an ordinal or categorical family
#'   an `n x 4 x K` array, the third dimension named `P(Y = k)`, which
#'   is brms's shape; at `scale = "linear"`, an ordinal fit with a `cs()`
#'   term gives `n x 4 x (K - 1)`, one linear predictor per threshold,
#'   named `eta1`, `eta2`, ... as brms names them. For a multivariate
#'   fit asked for more than one
#'   response, an `n x 4 x nresp` array with the third dimension named
#'   by response, which is brms's shape too; each cell's `Est.Error` is
#'   the standard error of that response's own expected value. A
#'   category-valued response contributes one layer per category, named
#'   `P(Y = k)`, in its place, as brms stacks it. The ROW dimnames are
#'   `NULL`, as brms's are; the data's row names are on `frm_linpred()`
#'   and `model.frame()`.
#' @section Ordinal responses:
#' The `Q` columns of a category probability are a Wald interval on its logit,
#' as in [conditional_effects()], so they stay inside 0 and 1. On a new `me()`
#' row they are the draw's own quantiles, moved out on the logit by the
#' coefficients' share of the variance.
#'
#' An ordinal response has no mean, so `fitted()` summarizes the `K`
#' category probabilities, with rows of `Estimate` summing to one,
#' which is the brms `fitted()` convention. `cs()` terms are honored.
#' The standard error of a category probability is the
#' finite-difference delta method
#' over the whole outer parameter vector, because the probability
#' depends on the thresholds and the `cs()` coefficients as well as on
#' the linear predictor. On a mixed ordinal fit the group effects join
#' the differenced vector, with their covariance taken jointly with the
#' parameters from the joint precision, so the standard error carries
#' their uncertainty as the scalar route does. The estimates are
#' unaffected. The latent linear predictor, which is where the
#' coefficients live, is `frm_linpred(object, type = "link")`.
#' @section Residual autocorrelation with `cov = FALSE`:
#' Under `ar()`, `ma()` or `arma()` with `cov = FALSE` the mean of a row
#' reads the residuals of the earlier rows of its group, taken from
#' newdata's response. Where that response is `NA`, or absent, brms
#' fills it with a draw from the family at the row's one-step mean, per
#' posterior draw, so its `fitted()` carries the spread of the fill. A
#' maximum likelihood fit has no draws to carry that spread through, so
#' `fitted()` here fills the response with its expected value, the
#' one-step mean itself. That is the mean of brms's fill at fixed
#' parameters, for gaussian and student, the families `cov = FALSE`
#' takes. `Est.Error` is then the parameter uncertainty alone, and is
#' smaller than brms's on the rows after a missing response: this is a
#' deliberate divergence. [predict.frmtmb_fit()] fills with draws, as
#' brms does, and so does frmtmb.sample's `posterior_epred()`.
#' @seealso [predict.frmtmb_fit()] for the predictive interval,
#'   [frm_linpred()] for the linear predictor,
#'   [residuals.frmtmb_fit()], and [frmtmb-scales] for which scale each
#'   method reports
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100))
#' dd$y <- rpois(100, exp(0.3 + 0.4 * dd$x))
#' fit <- frm(bf(y ~ x) + poisson(), data = dd)
#' head(fitted(fit))
#' max(abs(fitted(fit)[, "Estimate"] -
#'           frm_linpred(fit, type = "response")))
#' @export
fitted.frmtmb_fit <- function(object, newdata = NULL, re_formula = NULL,
                              scale = c("response", "linear"),
                              resp = NULL, dpar = NULL, nlpar = NULL,
                              ndraws = NULL, draw_ids = NULL, sort = FALSE,
                              summary = TRUE, robust = FALSE,
                              probs = c(0.025, 0.975), ...,
                              allow_new_levels = FALSE,
                              sample_new_levels = NULL) {
  require_structure_packages(object)
  autocor_check_dpar(object, dpar)
  latres_refuse_newdata(object, newdata)
  frm_check_dots(..., .unsupported = fitted_no_draws)
  resp <- resp_read(object, resp)
  scale <- frm_match_arg(scale)
  fitted_refuse_draws_args("fitted()", ndraws, draw_ids, sort, summary,
                           robust)
  check_flag(allow_new_levels, "allow_new_levels")
  sample_new_levels <- check_sample_new_levels(
    sample_new_levels, "fitted()", allow = c("gaussian", "old_levels"))
  # brms reaches a non-linear parameter with `nlpar`; in this package an
  # nlf() parameter IS a dpar, so the two names address one thing
  if (!is.null(nlpar)) {
    if (!is.null(dpar)) {
      frm_stop("fitted(): give `dpar` or `nlpar`, not both. A non-linear ",
               "parameter is a distributional parameter in this package, ",
               "so the two names address the same thing", call. = FALSE)
    }
    dpar <- nlpar
  }
  check_re_form(re_formula)
  subset_resp_check(object, resp %||% names(object$spec$responses),
                    "fitted()")
  # frm_linpred() defaults an unnamed multivariate response to the
  # first; the caller who did not name one is asking for all of them,
  # which brms answers in an n x 4 x nresp array, and so does this
  if (is.null(resp) && length(object$spec$responses) > 1L) {
    resp <- names(object$spec$responses)
  }
  if (length(resp) > 1L) {
    if (identical(sample_new_levels, "old_levels") && allow_new_levels) {
      # one choice for the whole call, over every response: brms chooses
      # once per grouping factor, so a factor two responses share reads
      # one seen group in both; each response's own call reuses it
      object <- fitted_old_levels(object, resp, newdata, re_formula)
    }
    return(fitted_mv(object, newdata, re_formula, scale, resp, dpar, probs,
                     allow_new_levels, sample_new_levels))
  }
  rnm <- resp %||% names(object$spec$responses)[1L]
  rs <- object$spec$responses[[rnm]]
  if (is.null(rs) || is.null(fam_structure(rs$family))) {
    # once, so the finite-difference route below perturbs the reduced
    # design rather than resolving the formula again at every step; a
    # structured family keeps the formula, which frm_linpred() gates
    rr <- re_resolve(object, re_formula, "fitted()")
    object <- rr$fit
    re_formula <- rr$re_formula
  }
  if (identical(sample_new_levels, "old_levels") && allow_new_levels &&
      is.null(object[["new_level_pick"]])) {
    # the choice is drawn once here, so the estimate and every
    # finite-difference step of its standard error read the same level;
    # a multivariate call has drawn it already, for every response
    object <- fitted_old_levels(object, rnm, newdata, re_formula)
  }
  mm <- if (scale == "response") {
    fitted_me_moments(object, newdata, re_formula, resp, dpar, allow_new_levels)
  }
  est <- fitted_point(object, newdata, re_formula, scale, resp, dpar,
                      allow_new_levels, mm)
  se <- fitted_point_se(object, newdata, re_formula, scale, resp, dpar,
                        allow_new_levels, est, mm)
  if (is.matrix(est) && isTRUE(attr(est, "per_threshold"))) {
    # the linear predictor of a cs() fit, one layer per threshold, which
    # brms names eta1, eta2, ... and does not bound (measured on brms
    # 2.23.0)
    out <- brms_summary_array(est, se, probs)
    dimnames(out) <- list(NULL, dimnames(out)[[2L]],
                          paste0("eta", seq_len(dim(out)[3L])))
    return(out)
  }
  if (is.matrix(est) && isTRUE(attr(est, "per_predictor"))) {
    # one layer per location predictor, unbounded: brms names them eta1,
    # eta2, ... for a family over categories and leaves a mixture's
    # unnamed (its is_polytomous() is FALSE there)
    out <- brms_summary_array(est, se, probs)
    dimnames(out) <- list(NULL, dimnames(out)[[2L]],
                          if (fam_is_polytomous(rs$family)) {
                            paste0("eta", seq_len(dim(out)[3L]))
                          })
    return(out)
  }
  if (is.matrix(est)) {
    # a category distribution: one summary layer per category, brms's
    # n x 4 x K array, named by the response's own categories the way
    # brms's posterior_epred() names them
    out <- brms_summary_array(est, se, probs,
                              third = brms_category_labels(colnames(est),
                                                           ncol(est)))
    dn <- dimnames(out)
    dn[1L] <- list(NULL)
    dimnames(out) <- dn
    # a matrix of means is no probability: mixture_mvn()'s n x D mean was held
    # to 0 and 1, so its interval left its own estimate
    if (!fam_is_polytomous(rs[["family"]])) return(out)
    if (fam_is_multinomial(rs[["family"]]) &&
          scale == "response" && is.null(dpar)) {
      # expected COUNTS, which brms labels P(Y = k) too: a row's counts
      # lie between 0 and its trials. The estimates sum to the trials
      # only to rounding, so a bound held at that sum could pass them by
      # a few ulps (Windows, CI); trials are whole numbers, so round
      return(prob_band_quantiles(out, probs, mm, upper = round(rowSums(est))))
    }
    return(prob_band_quantiles(out, probs, mm))
  }
  out <- brms_summary_matrix(est, se, probs, rownames = NULL)
  if (scale == "response") {
    out <- fitted_response_band(out, object, rs, rnm, dpar, se, probs, mm)
  }
  # a row whose exact mean is infinite has no standard error either; its
  # Q columns are the draw's quantiles (fitted_me_moments())
  if (any(mm$inf)) out[mm$inf, "Est.Error"] <- NA_real_
  out
}

#' The `Q` columns of a scalar expected response, on the link's scale and mapped
#' through its inverse, as `conditional_effects()` builds its band: `Estimate +-
#' z Est.Error` on the response scale leaves the support once a variance is not
#' small, -2.26 to 8.24 on a poisson mean at sdx 1.2 where brms's quantiles are
#' 0.50 and 17.75. A new row's `me()` draw reads
#' the
#' draw's own quantiles (`me_band_end()`).
#'
#' On an identity link the ends are the Wald ones as they were. A mean that no
#' link inverse gives, on an identity link (`lognormal()`'s), reads the log,
#' which
#' is `exp(mu + sigma^2 / 2)`'s own scale.
#'
#' @noRd
fitted_response_band <- function(out, object, rs, rnm, dpar, se, probs, mm) {
  if (is.null(se) || all(is.na(se))) return(out)
  dp <- dpar %||% if ("mu" %in% names(rs$dpars)) "mu" else rs$primary_dpars[1L]
  lp <- object$frame[["linpreds"]][[linpred_key(rnm, dp)]]
  if (is.null(lp)) return(out)
  hook <- if (!is.null(dpar)) dpar_report_hook(rs$family, dp, rs)
  m0 <- as.numeric(out[, "Estimate"])
  qc <- which(!colnames(out) %in% c("Estimate", "Est.Error"))
  if (!is.null(mm)) {
    # the coefficient part, off the whole standard error at the mean's slope
    cf <- sqrt(pmax(as.numeric(se)^2 - mm$var, 0)) /
      ifelse(mm$slope > 0, mm$slope, 1)
    for (i in seq_along(probs)) {
      out[, qc[i]] <- me_band_end(mm, cf, probs[i])
    }
    still <- which(!mm$drawn)
    if (length(still)) {
      out[still, ] <- fitted_response_band(
        out[still, , drop = FALSE], object, rs, rnm, dpar,
        as.numeric(se)[still], probs, NULL)
    }
    return(out)
  }
  link <- if (!is.null(hook) && all(m0 > 0 & m0 < 1, na.rm = TRUE)) {
    get_link("logit")
  } else {
    dpar_response_link(rs, lp, dp)
  }
  if (is.null(dpar) && !mean_is_mu(rs$family) &&
        identical(link[["name"]], "identity") && all(m0 > 0, na.rm = TRUE)) {
    link <- get_link("log")
  }
  bs <- ce_band_scale(link, m0)
  se_t <- as.numeric(se) / abs(bs$dm)
  for (i in seq_along(probs)) {
    z <- stats::qnorm(probs[i]) * ifelse(bs$dm < 0, -1, 1)
    v <- suppressWarnings(bs$inv(bs$t + z * se_t))
    v[!is.finite(v) | is.na(se_t)] <- NA_real_
    out[, qc[i]] <- v
  }
  out
}

#' `fitted()` for several responses of a multivariate fit: each
#' response's own summary, stacked along the third dimension as brms
#' stacks it. A scalar response is one layer named by the response; a
#' category-valued one is its `K` layers named `P(Y = k)`, which is how
#' brms 2.23.0 answers `mvbf(y1 ~ x, o ~ x)` with `o` categorical.
#'
#' No delta method is shared between the layers, and none is needed.
#' A cell's `Est.Error` is the marginal standard error of that
#' response's expected value, which is what brms's summary of a
#' posterior_epred() draw column is; the cross-response covariance
#' would matter only to a joint draw, and fitted() here has no draws
#' (`summary = FALSE` is refused above).
#'
#' @noRd
fitted_mv <- function(object, newdata, re_formula, scale, resp, dpar,
                      probs, allow_new_levels,
                      sample_new_levels = "gaussian") {
  if (!is.character(resp) || anyNA(resp)) {
    frm_stop("fitted(): `resp` must name one or more responses, or NULL ",
             "for all of them, not ", arg_desc(resp), call. = FALSE)
  }
  for (r in resp) {
    if (!r %in% names(object$spec$responses)) {
      stop_unknown_response(object, r)
    }
  }
  # names kept apart from the list: two categorical responses can share
  # their category labels, and a named list would overwrite one
  layers <- list()
  labs <- character(0)
  for (r in resp) {
    p <- fitted.frmtmb_fit(object, newdata = newdata,
                           re_formula = re_formula, scale = scale, resp = r,
                           dpar = dpar, probs = probs,
                           allow_new_levels = allow_new_levels,
                           sample_new_levels = sample_new_levels)
    if (length(dim(p)) == 2L) {
      layers[[length(layers) + 1L]] <- p
      labs <- c(labs, r)
    } else {
      # a category layer is P(Y = k), and a cs() fit's per-threshold
      # linear predictor eta1, eta2, ... as brms names both (measured:
      # "yg", "eta1", "eta2")
      for (k in seq_len(dim(p)[3L])) {
        # drop = FALSE: a one-row newdata otherwise loses its row
        # dimension, and the stack below reads nrow() of each layer
        layers[[length(layers) + 1L]] <- matrix(
          p[, , k, drop = FALSE], dim(p)[1L], dim(p)[2L],
          dimnames = dimnames(p)[1:2])
        labs <- c(labs, dimnames(p)[[3L]][k])
      }
    }
  }
  nr <- vapply(layers, nrow, 1L)
  if (length(unique(nr)) > 1L) {
    frm_stop("fitted(): the responses have different numbers of rows (",
             paste0(labs, " ", nr, collapse = ", "), "), so they do not ",
             "stack into one nrow x 4 x nresp array. Ask for one response ",
             "at a time with resp =", call. = FALSE)
  }
  array(unlist(layers, use.names = FALSE),
        c(nr[[1L]], ncol(layers[[1L]]), length(layers)),
        dimnames = list(NULL, colnames(layers[[1L]]), labs))
}

#' The `Q` columns of a category's probability, or of its expected count: a Wald
#' interval on the probability's logit, as `conditional_effects()` builds its
#' band. On the probability itself the interval leaves the range, and a clamp at
#' the bound is no quantile: category 1 of a `cumulative()` row at `sdx = 1.2`
#' read 0 to 0.419 where brms's quantiles are 0.048 and 0.469.
#'
#' `upper` is the per-row bound when the layers are expected counts
#' (a multinomial fit's), whose range is 0 to the row's trials.
#'
#' @noRd
prob_band_draw <- function(out, probs, mm, up) {
  q <- setdiff(seq_len(dim(out)[2L]), 1:2)
  # a middle category has a hump in the draw, and no interval about one point
  # reads that, so each row reads the draw's own quantile, on 99 points of
  # equal weight; the logit carries the coefficients' share of the variance
  vals <- lapply(stats::qnorm(stats::ppoints(99L)), mm$val)
  # several draws: the variance along the one the values are read on
  vr <- matrix(mm$var1 %||% mm$var, dim(out)[1L], dim(out)[3L])
  for (k in seq_len(dim(out)[3L])) {
    V <- vapply(vals, function(v) as.matrix(v)[, k], numeric(dim(out)[1L]))
    V <- matrix(V, dim(out)[1L], length(vals))
    # each row is sorted once and read at its two ends, where quantile() sorts per end
    V <- matrix(t(apply(V, 1L, sort, na.last = TRUE)), nrow(V), ncol(V))
    m <- as.numeric(out[, 1L, k]) / up
    se <- as.numeric(out[, 2L, k]) / up
    v2 <- pmax(vr[, k] / up^2, .Machine$double.eps)
    infl <- sqrt(1 + pmax(se^2 - v2, 0) / v2)
    inside <- m > 0 & m < 1
    for (i in seq_along(q)) {
      h <- (ncol(V) - 1L) * probs[i] + 1
      v <- (V[, floor(h)] + (h - floor(h)) * (V[, ceiling(h)] - V[, floor(h)])) / up
      r <- stats::plogis(
        stats::qlogis(m) + (stats::qlogis(v) - stats::qlogis(m)) * infl)
      # a probability at 0 or 1 has no logit, and no spread either
      r[which(!inside)] <- m[which(!inside)]
      out[, q[i], k] <- r * up
    }
  }
  out
}

prob_band_quantiles <- function(out, probs, mm = NULL, upper = 1) {
  q <- setdiff(seq_len(dim(out)[2L]), 1:2)
  up <- rep_len(upper, dim(out)[1L])
  if (!is.null(mm)) {
    res <- prob_band_draw(out, probs, mm, up)
    still <- which(!mm$drawn)
    if (length(still)) {
      res[still, , ] <- prob_band_quantiles(out[still, , , drop = FALSE],
                                            probs, NULL, up[still])
    }
    return(res)
  }
  for (k in seq_len(dim(out)[3L])) {
    mk <- as.numeric(out[, 1L, k]) / up
    pk <- mk
    sl <- as.numeric(out[, 2L, k]) / up /
      pmax(mk * (1 - mk), .Machine$double.eps)
    inside <- pk > 0 & pk < 1
    for (i in seq_along(q)) {
      v <- stats::plogis(stats::qlogis(pk) + stats::qnorm(probs[i]) * sl)
      # a probability at 0 or 1 has no logit, and no spread either
      v[which(!inside)] <- pk[which(!inside)]
      out[, q[i], k] <- v * up
    }
  }
  out
}

#' The fitted value itself, which is what every internal caller wants.
#'
#' One implementation, not two: every documented identity between
#' `fitted()` and `frm_linpred(type = "response")` was previously a
#' claim about two bodies that happened to agree, and the ordinal,
#' categorical and structured branches were written out twice.
#'
#' @noRd
fitted_point <- function(object, newdata = NULL, re_formula = NULL,
                         scale = "response", resp = NULL, dpar = NULL,
                         allow_new_levels = FALSE, mm = NULL) {
  out <- frm_linpred(object, newdata = newdata,
                     type = if (scale == "response") "response" else "link",
                     dpar = dpar, resp = resp, re_formula = re_formula,
                     allow_new_levels = allow_new_levels)
  # a new row's me() draw: the mean over it (fitted_me_moments())
  if (!is.null(mm)) {
    attributes(mm$mean) <- attributes(out)
    out <- mm$mean
  }
  if (scale == "linear" && is.null(dpar) && is.matrix(out)) {
    # frm_linpred()'s layers, brms's posterior_epred.brmsprep() "multiple
    # mu parameters" and .predictor_cs(): unbounded, and named by fitted()
    rn <- resp %||% names(object$spec$responses)[1L]
    multi <- length(mu_stack_dpars(object$spec$responses[[rn]]$family)) > 1L
    attr(out, if (multi) "per_predictor" else "per_threshold") <- TRUE
  }
  if (is.null(mm) && !is.null(newdata) && scale == "response" &&
        (is.null(dpar) || identical(dpar, "mu"))) {
    out <- latres_fitted_mean(object, newdata, re_formula, resp, dpar,
                              allow_new_levels, out)
  }
  out
}

#' A new row's expected response over its draws and those draws' variance of
#' it, by Gauss-Hermite on the response scale over the directions of
#' `me_row_loads()` (`me_gh_moments()`), or `NULL` when the fit has no such
#' row. The draws are a `me()` value, a latent residual and the effects of a
#' level the fit did not see. `plug` is the value at the observed `x`, `slope`
#' is `dE / deta` over `dm / deta` there, which scales the coefficient part of
#' the standard error, and `grad` is `dm / deta` itself, which puts the draw on
#' a band's scale.
#'
#' With several directions, `val` is the value along one of them and `var1`
#' its variance there (`me_band_dir()`): a band reads the draw's quantiles
#' along it.
#'
#' A new level read at its effects' mean of 0 was the median: `fitted()` of a
#' poisson `(1 | g)` at sd 1 read low by `exp(1 / 2)`, 1.649.
#'
#' @noRd
fitted_me_moments <- function(object, newdata, re_formula, resp, dpar,
                              allow_new_levels, mean_only = FALSE) {
  if (is.null(newdata)) return(NULL)
  if (is.null(object$frame[["me"]]) && !length(frame_latres(object$frame)) &&
        !(isTRUE(allow_new_levels) && length(object$frame[["re_blocks"]]))) {
    return(NULL)
  }
  resp <- resp_read(object, resp)
  rn <- resp %||% names(object$spec$responses)[1L]
  rspec <- object$spec$responses[[rn]]
  # the one-step mean reads each earlier row's own latent, so one node cannot
  # move them together; its link is the identity, where the mean is the value at
  # the observed x and linpred_arma_cond() carries the variance row by row
  if (autocor_is_cond(object$frame[["autocor"]][[rn]])) return(NULL)
  rr <- re_resolve(object, re_formula, "fitted()")
  loads <- me_row_loads(rr$fit, rspec, newdata, re_form_keeps(rr$re_formula),
                        allow_new_levels, dpar)
  if (is.null(loads)) return(NULL)
  what <- function(fit) {
    as.matrix(frm_linpred(fit, newdata = newdata, type = "response",
                          dpar = dpar, resp = resp, re_formula = re_formula,
                          allow_new_levels = allow_new_levels))
  }
  val <- me_node_value(object, loads, what)
  v0 <- val(0)
  drawn <- me_rows_drawn(loads, NROW(v0))
  loads <- me_keep_dirs(loads, val, v0, rn)
  val <- me_node_value(object, loads, what)
  r <- length(loads$dirs)
  if (me_log_linear(object, rspec, loads, dpar)) {
    # exp(eta + u) over a normal u of variance s2 has the mean exp(s2 / 2)
    # times the value at u = 0 and the second moment exp(2 s2) times its
    # square, exactly, so no node is needed: 41 nodes and 82 for the slope
    # cost 189 ms at three rows of a new level
    s2 <- Reduce(`+`, lapply(loads$dirs, function(dj) dj[[loads$key]]^2))
    m1 <- exp(log(v0) + s2 / 2)
    if (mean_only) return(list(mean = drop(m1)))
    return(list(mean = drop(m1), var = drop(m1^2 * expm1(s2)),
                plug = drop(v0), slope = drop(exp(s2 / 2) + 0 * v0),
                grad = drop(v0), s2 = loads$s2, val = val, drawn = drawn))
  }
  div <- me_mean_diverges(object, rspec, loads, dpar)
  proved <- div
  K <- if (div) me_gh_div else me_gh_size[r]
  mo <- me_gh_moments(val, r, K, second = !mean_only)
  if (!div && r <= 2L) {
    # the net under the rule, row by row: a mean that does not settle as the
    # rule grows, or is not finite where the value at the draws' mean is, is
    # read as one that may diverge, on the rule of stated reach. A mean that
    # converges settles as the rule grows; one whose far nodes explode grows
    # with it. sin(a)^2 at a draw sd of pi moved by 1.2 percent between 19 and
    # 21 nodes, and settles at 41; at 10 pi it does not settle
    lo <- me_gh_moments(val, r, K - 2L, second = FALSE)$m1
    ch <- me_row_change(lo, mo$m1, v0)
    open <- ch > me_net_tol
    if (any(open)) {
      ch0 <- max(ch)
      grown <- rep(FALSE, length(open))
      for (Kb in K + c(10L, 20L)) {
        mb <- me_gh_moments(val, r, Kb, second = !mean_only)
        ch2 <- me_row_change(mb$m1, mo$m1, v0)
        mo <- me_rows_take(mo, mb, open)
        # a row that grew is not settling: its far nodes explode
        grown <- grown | (open & ch2 >= ch)
        open <- open & !grown & ch2 > me_net_tol
        ch <- ch2
        if (!any(open)) break
      }
      open <- open | grown
      if (any(open)) {
        div <- TRUE
        m11 <- me_gh_moments(val, r, me_gh_div, second = !mean_only)
        mo <- me_rows_take(mo, m11, open)
        lo9 <- me_gh_moments(val, r, me_gh_div - 2L, second = FALSE)$m1
        me_warn_unsettled(rn, ch0,
                          max(c(0, me_row_change(lo9, m11$m1, v0)[open])))
      }
    }
  }
  # rows whose exact mean is infinite: no number is their mean, where the
  # 11-node rule read 222685 on a lognormal mixture at a sigma link sd of
  # 0.555 and means of 4000 draws read 2.455 to 2.666. The rule's moments
  # stay in `var` for the band's share of the coefficients; `inf` marks
  # the rows whose mean and standard error the readers report as NA
  inf <- rep(FALSE, NROW(v0))
  if (proved) {
    me_warn_not_finite(rn)
    inf <- me_diverge_rows(object, rspec, loads, NROW(v0))
  }
  if (mean_only) return(list(mean = drop(me_na_rows(mo$m1, inf)), inf = inf))
  if (r >= 3L && !div) me_rule_check(val, r, K, mo, rn)
  v <- pmax(mo$m2 - mo$m1^2, 0)
  h <- 1e-4
  grad <- (val(0, h) - val(0, -h)) / (2 * h)
  ks <- if (div) me_gh_div else me_gh_slope_size[r]
  gmean <- (me_gh_moments(function(z) val(z, h), r, ks, second = FALSE)$m1 -
              me_gh_moments(function(z) val(z, -h), r, ks, second = FALSE)$m1) /
    (2 * h)
  slope <- ifelse(abs(grad) > 0, gmean / grad, 1)
  out <- list(mean = drop(me_na_rows(mo$m1, inf)), var = drop(v),
              plug = drop(v0), slope = drop(slope), grad = drop(grad),
              s2 = loads$s2, val = val, inf = inf, drawn = drawn)
  if (r > 1L) {
    b <- me_band_dir(val, r, if (div) me_gh_div else 41L)
    out$val <- b$val
    out$var1 <- drop(b$var)
  }
  out
}

#' The location predictors brms stacks into a third dimension when a
#' linear-scale summary names no `dpar`: every `mu<cat>` of a family
#' whose dpars run over categories (brms's `conv_cats_dpars()`:
#' categorical, multinomial and the simplex families), and every
#' component's `mu<k>` of a mixture. `NULL` for any other family.
#'
#' @noRd
mu_stack_dpars <- function(fam) {
  if (is.null(fam)) return(NULL)
  if (isTRUE(fam[["family"]] %in% c("categorical", multinomial_families)) ||
        fam_is_simplex(fam) || !is.null(fam[["mix"]])) {
    return(fam[["primary_dpars"]])
  }
  NULL
}

#' brms's linear predictor with the thresholds included, the quantity
#' `posterior_linpred(incl_thres = TRUE)` returns per draw: an
#' `n x K1` matrix whose column `k` is `disc * (tau_k - (eta + cs_k))`
#' for `cumulative()` and `sratio()`, and `disc * ((eta + cs_k) - tau_k)`
#' for `cratio()` and `acat()`, the argument brms's `dcumulative()`,
#' `dsratio()`, `dcratio()` and `dacat()` pass to the link at
#' `link = "identity"`. Under `thres(gr = )` a row reads its level's
#' thresholds, and a level with fewer than `K1` of them is `NA` in the
#' columns past its own, as in brms. Evaluated at `object`'s estimates,
#' so frmtmb.sample calls it once per draw.
#'
#' `hurdle_cumulative()` is refused: brms returns the hurdle
#' probability as a column `0` beside the threshold predictors times
#' `1 - hu` (`posterior_epred_hurdle_cumulative()` run at the identity
#' link), which mixes a probability with linear predictors and is the
#' predictor of nothing. An ordinal mixture is
#' refused first, in brms's words.
#'
#' @noRd
ord_thres_linpred <- function(object, newdata = NULL, resp = NULL,
                              re_formula = NULL, allow_new_levels = FALSE) {
  rn <- resp %||% names(object$spec$responses)[1L]
  rspec <- object$spec$responses[[rn]]
  fam <- rspec$family
  # said first and in brms's words (posterior_epred.R): a mixture has no
  # one threshold predictor, and brms refuses before it reads the family
  if (!is.null(fam[["mix"]])) {
    frm_stop("'incl_thres' is not supported for mixture models.",
             call. = FALSE)
  }
  sgn <- switch(fam[["family"]] %||% "", cumulative = 1, sratio = 1,
                cratio = -1, acat = -1, NULL)
  if (is.null(sgn)) {
    frm_stop("posterior_linpred(incl_thres = TRUE) is refused for family '",
             fam[["family"]], "'. ",
             if (identical(fam[["family"]], "hurdle_cumulative")) {
               paste0("brms 2.24.0 returns the hurdle probability as a ",
                      "column 0 beside the threshold predictors times ",
                      "1 - hu, which is the linear predictor of nothing. ")
             },
             "Read the latent predictor with incl_thres = FALSE and the ",
             "thresholds from posterior_summary()", call. = FALSE)
  }
  lp <- object$frame[["linpreds"]][[linpred_key(rn, "mu")]]
  pl <- function(dp, type) {
    as.numeric(frm_linpred(object, newdata = newdata, resp = rn, dpar = dp,
                           re_formula = re_formula, type = type,
                           allow_new_levels = allow_new_levels))
  }
  eta <- pl("mu", "link")
  disc <- if (is.null(object$frame[["linpreds"]][[linpred_key(rn,
                                                               "disc")]])) {
    fam[["fixed_dpars"]][["disc"]] %||% 1
  } else {
    pl("disc", "response")
  }
  tau <- ord_threshold_values(fam, as.numeric(fit_extras(object,
                                                         rn)[["tau_raw"]]))
  th <- fam[["thres"]]
  lay <- thres_layout(th[["nthres"]] %||% length(tau),
                      th[["type"]] %||% "flexible")
  K1 <- lay$K1max
  # the thresholds and the cs() part are built on the fitted rows and
  # padded the way frm_linpred() pads eta in sample
  n_fit <- if (is.null(newdata)) object$frame[["n_obs"]] else nrow(newdata)
  gi <- if (thres_grouped(fam)) {
    thres_row_groups(ord_prob_aterms(object, rspec, newdata), n_fit)
  } else {
    rep(1L, n_fit)
  }
  Tm <- matrix(NA_real_, n_fit, K1)
  for (g in seq_len(lay$G)) {
    rows <- which(gi == g)
    k <- lay$nthres[g]
    if (length(rows) && k) {
      Tm[rows, seq_len(k)] <- matrix(tau[lay$start[g]:lay$end[g]],
                                     length(rows), k, byrow = TRUE)
    }
  }
  rr <- re_resolve(object, re_formula, "posterior_linpred()")
  CS <- ord_cs_offsets(rr$fit, lp, newdata, n_fit, K1,
                       re_form_keeps(rr$re_formula), allow_new_levels)
  if (is.null(newdata)) {
    Tm <- napred(object, Tm)
    if (!is.null(CS)) CS <- napred(object, CS)
  }
  if (is.null(CS)) CS <- 0
  out <- sgn * disc * (Tm - eta - CS)
  dimnames(out) <- NULL
  out
}

#' The standard error of a fitted value, or `NULL` where none is
#' available.
#'
#' Two routes, and neither is new arithmetic. A scalar fitted value has
#' the delta-method standard error `frm_linpred(se.fit = TRUE)` already
#' computes, which carries the fixed-effect block, the random-effect
#' block and the `gp()` kriging variance. A CATEGORY DISTRIBUTION has
#' none, because a category probability depends on the thresholds and on
#' the `cs()` coefficients as well as on the linear predictor, so it
#' takes the finite-difference delta method over the whole outer
#' parameter vector.
#'
#' A predictor `se.fit` cannot answer, such as a nonlinear body or a
#' structured likelihood, reports `NA` rather than a number it does
#' not have.
#'
#' @noRd
fitted_point_se <- function(object, newdata, re_formula, scale, resp, dpar,
                            allow_new_levels, est, mm = NULL) {
  # the handler below muffles what fitted_point() already said, which
  # would include a waiting SE check's report
  se_flush_deferred(object)
  # a category distribution is differenced over a dense block of every
  # latent; one number per row reads the sparse joint covariance
  if (latres_skip_se(object, newdata, dense = is.matrix(est))) {
    return(if (is.matrix(est)) est * NA_real_ else rep(NA_real_, length(est)))
  }
  # the mean over a new row's latent has no design row, so it is differenced
  if (!is.null(newdata) && !is.matrix(est) && scale == "response" &&
        length(frame_latres(object$frame)) &&
        !isTRUE(object$frame[["latres_off"]]) &&
        length(object$frame[["re_blocks"]]) == 1L) {
    fd <- as.vector(fit_fd_se(object, function(fit) {
      fitted_point(fit, newdata, re_formula, scale, resp, dpar,
                   allow_new_levels)
    }))
    # the draw's variance comes from the integral, beside the coefficients'
    return(if (is.null(mm)) fd else sqrt(fd^2 + mm$var))
  }
  # a cs() fit's layers come back from frm_linpred(se.fit = TRUE) below
  if (is.matrix(est) && !isTRUE(attr(est, "per_threshold"))) {
    # the draw's variance comes from the integral, once, and each
    # finite-difference step reads the coefficient part alone
    if (!is.null(mm)) object <- me_coef_only(object)
    f <- function(fit) {
      fitted_point(fit, newdata, re_formula, scale, resp, dpar,
                   allow_new_levels)
    }
    # a category probability moves with the group effects of the levels
    # the fit saw, so they join the differenced vector: the scalar route
    # below carries them through the joint covariance, and this route
    # carried the outer parameters alone.
    # Only the levels THESE ROWS load are differenced. Every other kept
    # level has a derivative of exactly zero here and would cost two
    # model evaluations, which on a fit with many levels is the whole
    # cost. `NULL` from re_used_b() means the design could not be
    # rebuilt, and then every kept level is differenced, as before.
    # Every SMOOTH is in the estimate whatever re_formula says, so its
    # coefficients are differenced whatever re_formula says. Leaving them
    # out understated Est.Error at re_formula = NA by 0.52 of itself at
    # the median row of a cumulative fs fit.
    b_idx <- {
      want <- smooth_b_idx(object)
      if (re_form_keeps(re_formula)) {
        want <- sort(unique(c(want, re_governed_b(object))))
      }
      if (!length(want)) NULL else {
        used <- re_used_b(object, newdata, resp, allow_new_levels)
        if (is.null(used)) want else intersect(want, used)
      }
    }
    # In sample every level IS loaded, so the bound above cannot help
    # there; what does is that the levels of ONE block can be perturbed
    # together and attributed by row, exactly (re_b_batches()).
    bt <- if (length(b_idx)) {
      re_b_batches(object, newdata, resp, allow_new_levels, b_idx)
    }
    # a smooth or gp() block that no batch can attribute goes through its
    # predictor's eta instead, one pair for the block; the same
    # derivative carries the kriging and new-level variance, which the
    # scalar route below adds through se.fit
    ch <- fd_eta_chain(object, newdata, resp, allow_new_levels,
                       re_form_keeps(re_formula), b_idx)
    fd <- fit_fd_se(object, f, b_idx = b_idx, b_batch = bt,
                    b_chain = ch$chain, extra = ch$extra)
    if (is.null(mm)) return(fd)
    return(sqrt(fd^2 + matrix(mm$var, nrow(fd), ncol(fd))))
  }
  # a new row's draws on the response scale: their variance by the integral,
  # and the coefficients' at the mean's own slope, not the observed value's.
  # Read first: a new level that a body reads has a coefficient part, and
  # no se.fit of the whole
  if (!is.null(mm)) {
    cf <- tryCatch(withCallingHandlers(frm_linpred(
      me_coef_only(object), newdata = newdata, type = "response",
      dpar = dpar, resp = resp, re_formula = re_formula,
      allow_new_levels = allow_new_levels, se.fit = TRUE)$se.fit,
      warning = function(w) {
        if (!inherits(w, c("frmtmb_modes_conditional_se",
                           "frmtmb_se_lost_prediction")) &&
              !cert_has_reason(w, "joint_lossy")) {
          invokeRestart("muffleWarning")
        }
      }),
      error = keep_missing(NULL))
    if (!is.null(cf)) return(sqrt((as.numeric(cf) * mm$slope)^2 + mm$var))
  }
  # fitted_point() has already raised this call's warnings, so they are
  # muffled here, except those only the standard error can raise: a
  # quadrature fit's Est.Error without the group-effect term, which the
  # finite-difference route above and predict() both say out loud, and a
  # joint covariance read in a far-out slope column's units
  p <- tryCatch(withCallingHandlers(
    frm_linpred(object, newdata = newdata,
                type = if (scale == "response") "response" else "link",
                dpar = dpar, resp = resp, re_formula = re_formula,
                allow_new_levels = allow_new_levels, se.fit = TRUE),
    warning = function(w) {
      if (!inherits(w, c("frmtmb_modes_conditional_se",
                         "frmtmb_se_lost_prediction")) &&
            !cert_has_reason(w, "joint_lossy")) {
        invokeRestart("muffleWarning")
      }
    }),
    # a refusal above the dense limit is said, not read as no standard error
    error = function(e) {
      if (inherits(e, "frmtmb_latres_dense")) {
        frm_message(conditionMessage(e), class = "frmtmb_latres_se_skipped")
      }
      # an Est.Error of NA is said, not left silent
      if (inherits(e, "frmtmb_nl_new_level")) {
        frm_warning(conditionMessage(e), call. = FALSE,
                    class = "frmtmb_nl_new_level")
      }
      keep_missing(NULL)(e)
    })
  if (is.null(p)) return(NULL)
  # a new row's latent is in brms's linear predictor, as a me() draw is here
  sl <- if (is.null(mm) && !is.null(newdata) && scale == "linear") {
    latres_row_sd(object, resp %||% names(object$spec$responses)[1L], dpar)
  }
  if (!is.null(mm)) return(p$se.fit)
  if (is.null(sl)) p$se.fit else sqrt(p$se.fit^2 + sl^2)
}

#' The draws-only arguments of `fitted()` and `residuals()`, refused
#' when they are set to anything but their default.
#'
#' `ndraws` is the exception, and is accepted. In brms it chooses how
#' many posterior draws the summary averages over, which sets the Monte
#' Carlo error of the answer and not the quantity answered. A
#' maximum-likelihood fit answers that quantity at its estimate with no
#' Monte Carlo error, so every `ndraws` gets the same summary, and a
#' message says so. `draw_ids` and `summary = FALSE` ask for particular
#' draws, which a fit does not have, so they stay refused.
#'
#' @noRd
fitted_refuse_draws_args <- function(what, ndraws, draw_ids, sort, summary,
                                     robust) {
  check_flag(summary, "summary")
  check_flag(robust, "robust")
  if (!is.null(ndraws)) {
    check_count(ndraws, "ndraws", min = 1L)
    frm_message(what, " of a maximum-likelihood fit is computed at the ",
                "estimate, with a Wald interval, so there are no draws to ",
                "thin and `ndraws` changes nothing. brms uses it to choose ",
                "how many posterior draws to summarize; frmtmb.sample's ",
                "posterior_epred(ndraws = ) does so on draws")
  }
  if (!is.null(draw_ids)) {
    frm_stop(what, " cannot honor `draw_ids`: ",
             fitted_no_draws[["draw_ids"]], call. = FALSE)
  }
  if (!isFALSE(sort)) {
    frm_stop(what, " cannot honor `sort`: ", fitted_no_draws[["sort"]],
             call. = FALSE)
  }
  if (!summary) {
    frm_stop(what, " cannot honor summary = FALSE: ",
             fitted_no_draws[["summary"]], call. = FALSE)
  }
  if (robust) {
    frm_stop(what, " cannot honor robust = TRUE: ",
             fitted_no_draws[["robust"]], call. = FALSE)
  }
  invisible(NULL)
}

#' Arguments `fitted.brmsfit()` has that a point estimate cannot answer.
#'
#' Named rather than reported as unknown: `draw_ids` is a real brms
#' argument, and "there is no such argument" would send the caller
#' looking for a typo that is not there.
#'
#' @noRd
fitted_no_draws <- c(
  draw_ids = paste("a maximum likelihood fit has no draws to index.",
                   "frmtmb.sample's posterior_epred() takes draw_ids"),
  sort = paste("rows come back in the order of the data, always: there",
               "is no draws dimension here to sort against.",
               "frmtmb.sample's posterior_epred() takes sort"),
  summary = paste("brms returns the posterior draws there, and a",
                  "maximum-likelihood fit has none: the Estimate column",
                  "IS the fitted value and there is nothing behind it.",
                  "frmtmb.sample's posterior_epred() takes summary"),
  robust = paste("a median over draws needs draws.",
                 "frmtmb.sample's posterior_epred() takes robust")
)

#' Number of ordinal categories, from the threshold vector rather than
#' from the data: the top category may be unobserved. A hurdle family's
#' category 0 counts, so this is the number of probability columns, and
#' their codes start at `ord_code0()`.
#'
#' @noRd
ordinal_ncat <- function(fit, resp = NULL) {
  # an ordinal mixture keeps a block per component, and the count they
  # all share is on the family
  fam0 <- (if (is.null(resp)) fit$spec$responses[[1L]] else
    fit$spec$responses[[resp]])$family
  if (!is.null(fam0[["mix"]][["ord"]])) {
    return(max(fam0[["thres"]][["nthres"]]) + 2L - ord_code0(fam0))
  }
  raw <- fit$estimates[[extra_tpl_name(fit$frame, resp, "tau_raw")]]
  if (is.null(raw)) {
    rspec <- if (is.null(resp)) {
      single_response(fit, "residuals()")
    } else {
      fit$spec$responses[[resp]]
    }
    return(max(fit$frame[["y"]][[rspec$resp_name]]) + 1L -
             ord_code0(rspec$family))
  }
  # grouped thresholds, thres(gr = ): the largest group's categories
  rspec <- if (is.null(resp)) fit$spec$responses[[1L]] else
    fit$spec$responses[[resp]]
  thres_ncat(rspec$family, raw) + 1L - ord_code0(rspec$family)
}

#' The category codes of an ordinal fit's probability columns: `1..K`,
#' or `0..K` for a hurdle family.
#'
#' @noRd
ordinal_codes <- function(fit, resp = NULL) {
  rspec <- if (is.null(resp)) fit$spec$responses[[1L]] else
    fit$spec$responses[[resp]]
  ord_code0(rspec$family) + seq_len(ordinal_ncat(fit, resp)) - 1L
}

#' The addition-term values an ordinal category probability reads: the
#' row groups of `thres(gr = )`, and nothing for any other model.
#' In-sample rows take the frame's values; newdata is evaluated.
#'
#' @noRd
ord_prob_aterms <- function(object, rspec, newdata) {
  if (!thres_grouped(rspec$family)) return(list())
  if (is.null(newdata)) {
    return(object$frame[["aterm_values"]][[rspec$resp_name]])
  }
  aterms_for_newdata(rspec, newdata)
}

#' One entry per `cs()` DESIGN COLUMN of a linear predictor, with the
#' column's values on the rows being predicted, or an empty list when the
#' predictor has no `cs()` term. In sample the values were kept at frame
#' time; on newdata each term's model matrix is rebuilt through the FIT's
#' terms, levels and contrasts, so a factor column is recoded against the
#' levels the fit saw rather than against newdata's own (a single row
#' `factor("c")` used to be read as level 1).
#'
#' @noRd
ord_cs_values <- function(object, lp, newdata, n) {
  cst <- lp[["cs"]] %||% list()
  if (!length(cst)) return(list())
  cols <- if (!is.null(newdata)) cs_newdata_columns(object, lp, newdata)
  out <- vector("list", length(cst))
  for (i in seq_along(cst)) {
    ct <- cst[[i]]
    v <- if (is.null(cols)) ct[["vals"]] else cols[[i]]
    if (length(v) == 1L) v <- rep(v, n)
    if (length(v) != n) {
      frm_stop("cs() term '", ct[["label"]], "' evaluated to ", length(v),
               " value(s) on ", n, " rows of newdata", call. = FALSE)
    }
    out[[i]] <- list(par = ct[["par"]], vals = v, label = ct[["label"]])
  }
  out
}

#' The `cs()` column values on `newdata`, one numeric vector per entry of
#' `lp[["cs"]]`. Each TERM's model matrix is built once and its columns
#' handed to the entries that came out of it.
#'
#' @noRd
cs_newdata_columns <- function(object, lp, newdata) {
  cst <- lp[["cs"]]
  mm <- lp[["cs_mm"]]
  env <- object$spec$responses[[lp[["resp"]]]]$formula_env
  built <- list()
  out <- vector("list", length(cst))
  for (i in seq_along(cst)) {
    ct <- cst[[i]]
    tid <- ct[["tid"]]
    # `[[` on a list ERRORS for an out-of-range integer and returns NULL
    # only for a missing NAME, so the length is checked rather than the
    # value
    spec <- if (!is.null(tid) && length(mm) >= tid) mm[[tid]]
    if (is.null(spec)) {
      # a frame assembled before cs() carried its model matrix: the
      # single-column path, the expression evaluated in newdata
      ex <- ct[["expr"]] %||% str2lang(sub("^cs", "", ct[["label"]]))
      out[[i]] <- as.numeric(eval(ex, newdata, env))
      next
    }
    key <- as.character(tid)
    if (is.null(built[[key]])) {
      built[[key]] <- cs_term_newdata(spec, newdata)
    }
    out[[i]] <- as.numeric(built[[key]][, ct[["col"]]])
  }
  out
}

#' Category-specific offsets for an ordinal linear predictor.
#'
#' Returns the `n x (K - 1)` matrix that `cs()` terms add to the
#' thresholds, or `NULL` when the model has none. It is separate from
#' the threshold arithmetic because the offset is the only part that
#' depends on `newdata`. The group-level terms `(cs(x) | g)` join it
#' under `use_re`, at an unseen level as zero, like any group effect.
#'
#' @noRd
ord_cs_offsets <- function(object, lp, newdata, n, K1, use_re,
                           allow_new_levels) {
  cv <- ord_cs_values(object, lp, newdata, n)
  g <- if (use_re) cs_group_lps(object$frame, lp[["resp"]], lp[["dpar"]])
  if (!length(cv) && !length(g)) return(NULL)
  CS <- matrix(0, n, K1)
  for (ct in cv) CS <- CS + outer(ct$vals, object$estimates[[ct$par]])
  for (k in seq_along(g)) {
    CS[, k] <- CS[, k] + lp_eta_design(object, g[[k]], newdata, TRUE,
                                       allow_new_levels)[["eta"]]
  }
  CS
}

#' One response's dpar-value list with its category-specific (`cs()`)
#' offsets as `.cs`, the `n x (K-1)` matrix the ordinal simulators read,
#' evaluated at `newdata` (or at the fitted rows when it is `NULL`) and
#' at `fit`'s current estimates. `dpv` is returned unchanged when the
#' response has no `cs()` term. The row count is `dpv`'s own. A
#' group-level `cs()` term's effects are read out of `dpv`, which holds
#' them per threshold (`resp_lp_dpars()`).
#'
#' @noRd
cs_offsets_add <- function(fit, resp, newdata, dpv) {
  for (lp in fit$frame[["linpreds"]]) {
    cst <- lp[["cs"]] %||% list()
    if (!length(cst) || !identical(lp[["resp"]], resp)) next
    n <- length(dpv[[1L]])
    K1 <- length(fit$estimates[[cst[[1L]]$par]])
    dpv[[cs_slot(lp[["dpar"]])]] <- ord_cs_offsets(fit, lp, newdata, n, K1,
                                                   FALSE, FALSE)
  }
  cs_groups_join(fit, resp, dpv)
}

#' The dpar-list entry a predictor's `cs()` offsets ride in: `.cs` for
#' an ordinal family's `mu`, and `.cs_mu<k>` for component `k` of an
#' ordinal mixture, which hands it to that component as `.cs`. One slot
#' per predictor, because each component of a mixture may carry `cs()`
#' terms of its own.
#'
#' @noRd
cs_slot <- function(dpar) {
  if (identical(dpar, "mu")) ".cs" else paste0(".cs_", dpar)
}

#' `n x K` category probabilities of an ordinal fit.
#'
#' The probabilities come out of the family's OWN log-density, one
#' category at a time: `P(y = k) = exp(lpdf(k, eta, thresholds))`. The
#' four ordinal lpdfs are proper pmfs on `1..K`, so this is exact, it
#' cannot drift away from the likelihood the model was fitted with, and
#' it needs no second copy of the cumulative / sequential /
#' adjacent-category algebra (it agrees with the simulators'
#' `ord_cat_probs()` to machine precision, which the tests assert). A
#' custom ordinal family gets the same treatment for free.
#'
#' A family with dpars beside `mu` (`hurdle_cumulative()`'s `hu` and
#' `disc`) takes their row values in `more`, and its columns are the
#' codes from `ord_code0()` on.
#'
#' @noRd
ord_probs_from_eta <- function(fam, eta, cs, extra, K, aterms = list(),
                               more = list()) {
  n <- length(eta)
  dp <- c(list(mu = eta), more)
  if (!is.null(cs)) dp[[".cs"]] <- cs
  P <- matrix(NA_real_, n, K)
  # ordinal lpdfs take the extras (thresholds) as a fourth argument;
  # categorical's takes three - dispatch on arity like fam_cdf() does
  four <- length(formals(fam[["lpdf"]])) >= 4L
  codes <- ord_code0(fam) + seq_len(K) - 1L
  for (k in seq_len(K)) {
    P[, k] <- exp(as.numeric(if (four) {
      fam[["lpdf"]](rep.int(codes[k], n), dp, aterms, extra)
    } else {
      fam[["lpdf"]](rep.int(codes[k], n), dp, aterms)
    }))
  }
  # analytically the rows already sum to one; the division only removes
  # the last bit of rounding, and turns an overflowed row into NaN
  # instead of a silent zero vector
  P / rowSums(P)
}

#' `n x K` category probabilities in FITTED-row space (no `na.exclude`
#' padding), for the internal consumers that work alongside `y`.
#'
#' @noRd
ord_probs <- function(object, rspec, newdata = NULL, use_re = TRUE,
                      allow_new_levels = FALSE) {
  fam <- rspec$family
  if (!is.null(fam[["mix"]][["ord"]])) {
    return(ord_mix_probs(object, rspec, newdata, use_re, allow_new_levels))
  }
  lp <- object$frame[["linpreds"]][[linpred_key(rspec$resp_name, "mu")]]
  ed <- lp_eta_or_body(object, lp, newdata, use_re, allow_new_levels)
  eta <- unname(ed[["eta"]])
  n <- length(eta)
  K <- ordinal_ncat(object, rspec$resp_name)
  cs <- ord_cs_offsets(object, lp, newdata, n, K - 2L + ord_code0(fam),
                       use_re, allow_new_levels)
  more <- ord_dpars_more(object, rspec, newdata, use_re, allow_new_levels)
  # the ordinal lpdfs read `extra` (the thresholds and the cs
  # coefficients) and, under thres(gr = ), each row's group
  P <- ord_probs_from_eta(fam, eta, cs,
                          fit_extras(object, rspec$resp_name), K,
                          ord_prob_aterms(object, rspec, newdata),
                          lapply(more, `[[`, "value"))
  colnames(P) <- object$frame[["y_levels"]][[rspec$resp_name]] %||%
    as.character(ord_code0(fam) + seq_len(K) - 1L)
  for (m in more) ed[["nonest"]] <- ed[["nonest"]] | m$ed[["nonest"]]
  rn <- names(ed[["eta"]])
  if (is.null(rn) && is.null(newdata)) {
    rn <- rownames(object$frame[["data_frame"]])
  }
  if (!is.null(rn) && length(rn) == n) rownames(P) <- rn
  # a row that cannot be estimated from the retained design columns has
  # no category distribution either
  if (any(ed[["nonest"]])) P[ed[["nonest"]], ] <- NA_real_
  P
}

#' The link-scale predictor of `lp` at the rows being predicted, in the
#' shape `lp_eta_design()` gives for a linear one, for a body as well. A
#' body's rows have no design to be non-estimable in.
#'
#' @noRd
lp_eta_or_body <- function(object, lp, newdata, use_re, allow_new_levels) {
  if (is.null(lp[["nl_body"]])) {
    return(lp_eta_design(object, lp, newdata, use_re, allow_new_levels))
  }
  eta <- nl_body_value(object, lp, newdata,
                       if (use_re) NULL else NA, allow_new_levels)
  list(eta = eta, n = length(eta), nonest = rep(FALSE, length(eta)))
}

#' A body's value on its link scale at the rows being predicted, on the
#' kept rows when `newdata` is `NULL`. Only the parameters this body
#' names are read, each on its own linear-predictor scale. A parameter
#' that carries a body of its own comes back through `frm_linpred()`, so
#' a chain of nlf() formulas unwinds by recursion in dependency order.
#'
#' @noRd
nl_body_value <- function(object, lp, newdata, re_formula, allow_new_levels) {
  resp <- lp[["resp"]]
  # frm_linpred() pads the rows na.action dropped, and the body's data
  # columns hold the kept rows
  kept <- function(v) {
    if (is.null(newdata)) {
      v[!is.na(napred(object, rep(1, object$frame[["n_obs"]])))]
    } else {
      v
    }
  }
  vals <- list()
  for (np in lp[["nl_pars"]]) {
    vals[[np]] <- kept(frm_linpred(object, newdata = newdata, dpar = np,
                                   resp = resp, re_formula = re_formula,
                                   allow_new_levels = allow_new_levels))
  }
  # a reference to another dpar reads its VALUE, so it comes back
  # through that parameter's link inverse - the NATURAL scale, which
  # is what the body computes with, not a reporting scale
  for (dr in lp[["nl_dpar_refs"]] %||% character(0)) {
    lpr <- object$frame[["linpreds"]][[linpred_key(resp, dr)]]
    vals[[dr]] <- lpr[["link"]]$linkinv(kept(
      frm_linpred(object, newdata = newdata, dpar = dr,
                  type = "link", resp = resp, re_formula = re_formula,
                  allow_new_levels = allow_new_levels)))
  }
  dl <- if (is.null(newdata)) {
    lp[["data_list"]]
  } else {
    lapply(stats::setNames(names(lp[["data_list"]]),
                           names(lp[["data_list"]])),
           function(v) {
             if (is.null(newdata[[v]])) {
               stop_newdata_missing(v)
             }
             newdata[[v]]
           })
  }
  # `check` only on the newdata path: in sample the fit-end report has
  # already said whatever there is to say about the knot span, and
  # saying it again on every fitted() call would be noise.
  eval(lp[["nl_body"]],
       c(vals, dl, ps_env(lp, object$estimates, coef_b(object),
                          check = !is.null(newdata))),
       ad_overload_env(lp[["nl_env"]], lp[["nl_body"]]))
}

#' `ord_probs()` for an ordinal mixture: every dpar of the response at
#' the rows being predicted, each component's `cs()` offsets in its own
#' slot, and the category probabilities read out of the mixture's
#' density one category at a time. That density is the theta-weighted
#' sum of the components' category probabilities, so the columns are
#' that sum without a second copy of the arithmetic.
#'
#' @noRd
ord_mix_probs <- function(object, rspec, newdata, use_re,
                          allow_new_levels) {
  fam <- rspec$family
  rn <- rspec$resp_name
  K <- ordinal_ncat(object, rn)
  K1 <- max(fam[["thres"]][["nthres"]])
  dp <- list()
  ne <- list()
  rnm <- NULL
  for (dnm in names(rspec$dpars)) {
    lp <- object$frame[["linpreds"]][[linpred_key(rn, dnm)]]
    ed <- lp_eta_or_body(object, lp, newdata, use_re, allow_new_levels)
    eta <- unname(ed[["eta"]])
    dp[[dnm]] <- as.vector(lp[["link"]]$linkinv(eta))
    ne[[dnm]] <- ed[["nonest"]]
    if (dnm == "mu1") rnm <- names(ed[["eta"]])
  }
  n <- max(lengths(dp))
  nonest <- rep(FALSE, n)
  for (v in ne) nonest <- nonest | rep(v, length.out = n)
  for (dnm in names(rspec$dpars)) {
    lp <- object$frame[["linpreds"]][[linpred_key(rn, dnm)]]
    cs <- ord_cs_offsets(object, lp, newdata, n, K1, use_re,
                         allow_new_levels)
    if (!is.null(cs)) dp[[cs_slot(dnm)]] <- cs
  }
  dp <- lapply(dp, function(v) if (is.matrix(v)) v else rep(v, length.out = n))
  ex <- fit_extras(object, rn)
  av <- ord_prob_aterms(object, rspec, newdata)
  codes <- ord_code0(fam) + seq_len(K) - 1L
  P <- matrix(NA_real_, n, K)
  for (k in seq_len(K)) {
    P[, k] <- exp(as.numeric(fam[["lpdf"]](rep.int(codes[k], n), dp, av,
                                            ex)))
  }
  P <- P / rowSums(P)
  colnames(P) <- object$frame[["y_levels"]][[rn]] %||% as.character(codes)
  if (is.null(rnm) && is.null(newdata)) {
    rnm <- rownames(object$frame[["data_frame"]])
  }
  if (!is.null(rnm) && length(rnm) == n) rownames(P) <- rnm
  if (any(nonest)) P[nonest, ] <- NA_real_
  P
}

#' The dpars of an ordinal response other than `mu`, each on its natural
#' scale at the rows being predicted, with the design pieces its
#' standard error needs: `list(<dpar> = list(value, eta, ed, lp))`. Empty
#' for the four families with `mu` alone. A dpar held at a constant
#' comes out through its mapped coefficient like any other.
#'
#' @noRd
ord_dpars_more <- function(object, rspec, newdata, use_re,
                           allow_new_levels) {
  out <- list()
  for (dnm in setdiff(names(rspec$dpars), "mu")) {
    lp <- object$frame[["linpreds"]][[linpred_key(rspec$resp_name, dnm)]]
    ed <- lp_eta_or_body(object, lp, newdata, use_re, allow_new_levels)
    eta <- unname(ed[["eta"]])
    out[[dnm]] <- list(value = as.vector(lp[["link"]]$linkinv(eta)),
                       eta = eta, ed = ed, lp = lp)
  }
  out
}

#' Response-scale prediction for an ordinal family.
#'
#' Wraps `ord_probs()` and returns the `n x K` matrix of category
#' probabilities, padded by `napred()` on the training data so that
#' `na.exclude` gives back the input row count. The modelled response of
#' an ordinal family is a category distribution, not a mean, which is
#' why this is not the general response path.
#'
#' @noRd
predict_ordinal <- function(object, rspec, newdata, use_re,
                            allow_new_levels) {
  P <- ord_probs(object, rspec, newdata, use_re, allow_new_levels)
  if (is.null(newdata)) P <- napred(object, P)
  P
}

#' `n x K` category probabilities of a categorical fit, in fitted-row
#' space.
#'
#' Unlike the ordinal families, which share one latent predictor, a
#' categorical fit carries one per category but the reference (every
#' category under `refcat = NA`), in category order, so the softmax runs
#' over the whole set. The reference category's column is the pinned
#' zero, and the row maximum comes out before `exp()` so a wide predictor
#' cannot overflow.
#'
#' @noRd
cat_probs <- function(object, rspec, newdata = NULL, use_re = TRUE,
                      allow_new_levels = FALSE) {
  # the family's own list, in category order: the spec's swaps a
  # location with an nlf() body for its parameters
  dpn <- rspec$family[["primary_dpars"]] %||% rspec$primary_dpars
  K <- cat_ncat(rspec$family, length(dpn))
  pred <- cat_pred_pos(rspec$family, length(dpn))
  E <- NULL
  nonest <- NULL
  rn <- NULL
  for (j in seq_along(dpn)) {
    lp <- object$frame[["linpreds"]][[linpred_key(rspec$resp_name, dpn[j])]]
    ed <- lp_eta_or_body(object, lp, newdata, use_re, allow_new_levels)
    if (is.null(E)) {
      n <- length(ed[["eta"]])
      E <- matrix(0, n, K)
      nonest <- rep(FALSE, n)
      rn <- names(ed[["eta"]])
    }
    E[, pred[j]] <- unname(ed[["eta"]])
    nonest <- nonest | ed[["nonest"]]
  }
  P <- exp(E - apply(E, 1L, max))
  P <- P / rowSums(P)
  colnames(P) <- object$frame[["y_levels"]][[rspec$resp_name]] %||%
    as.character(seq_len(K))
  if (is.null(rn) && is.null(newdata)) {
    rn <- rownames(object$frame[["data_frame"]])
  }
  if (!is.null(rn) && length(rn) == nrow(P)) rownames(P) <- rn
  if (any(nonest)) P[nonest, ] <- NA_real_
  P
}

#' Response-scale prediction for a categorical family.
#'
#' The counterpart of `predict_ordinal()` for a nominal response: wraps
#' `cat_probs()` and pads with `napred()` on the training data. The two
#' stay separate because the ordinal probabilities come from thresholds
#' and the categorical ones from one linear predictor per category.
#'
#' @noRd
predict_categorical <- function(object, rspec, newdata, use_re,
                                allow_new_levels) {
  P <- cat_probs(object, rspec, newdata, use_re, allow_new_levels)
  if (is.null(newdata)) P <- napred(object, P)
  P
}

#' Delta-method standard errors of the `n x K` category probabilities on
#' a prediction grid.
#'
#' A category probability runs through the linear predictor AND through
#' the thresholds (and the `cs()` coefficients), so the gradient is
#' taken over all of them jointly and the quadratic form uses the joint
#' covariance: thresholds are estimated too, and pretending otherwise
#' would understate every band. The eta part reuses `lp_delta_A()`, so
#' the coefficient bookkeeping is exactly `frm_linpred(se.fit = TRUE)`'s;
#' the derivative of `p_k` with respect to eta and with respect to each
#' extra parameter is a central difference of the family's own lpdf,
#' the same differencing rule `mean_eta_grad()` uses and for the same
#' reason (a custom ordinal family gets it for free).
#'
#' A family with estimated dpars beside `mu` (`hurdle_cumulative()`'s
#' `hu`, and `disc` when it is modeled) adds each one's linear predictor
#' to the gradient the same way `mu`'s enters.
#'
#' @noRd
ord_prob_se <- function(object, rspec, lp, ed, newdata, use_re,
                        weights = NULL, allow_new_levels = FALSE) {
  fam <- rspec$family
  K <- ordinal_ncat(object, rspec$resp_name)
  eta <- unname(ed[["eta"]])
  n <- length(eta)
  # perturbed by TEMPLATE name, each once, and handed to the density
  # through the response's view; the view repeats a multivariate
  # response's block under its family names, which perturbing directly
  # would count twice
  extra <- fit_extras(object)
  extra <- extra[setdiff(names(extra),
                         other_resp_extras(object$frame, rspec$resp_name))]
  csv <- ord_cs_values(object, lp, newdata, n)
  CS <- ord_cs_offsets(object, lp, newdata, n, K - 2L + ord_code0(fam),
                       use_re, allow_new_levels)
  av <- ord_prob_aterms(object, rspec, newdata)
  more <- ord_dpars_more(object, rspec, newdata, use_re, allow_new_levels)
  more_v <- lapply(more, `[[`, "value")
  probs <- function(e, cs, ex, mv = more_v) {
    ord_probs_from_eta(fam, e, cs,
                       resp_extras(object$frame, ex, rspec$resp_name), K, av,
                       mv)
  }
  P0 <- probs(eta, CS, extra)

  jc <- get_joint_cov(object)
  has_rr <- isTRUE(object$frame[["has_rr"]])
  rrj <- if (has_rr) rr_jacobians(object)
  # a body has no design: its row of A is the Jacobian the body tapes
  da <- if (!is.null(lp[["nl_body"]])) {
    frm_lp_basis(object, newdata = newdata, dpar = lp[["dpar"]],
                 resp = rspec$resp_name,
                 re_formula = if (use_re) NULL else NA,
                 allow_new_levels = allow_new_levels)
  } else {
    lp_delta_A(object, lp, ed, newdata, use_re, jc, has_rr, rrj)
  }
  A <- as.matrix(da$A)
  pos <- da$coef_pos

  h <- 1e-5 * pmax(1, abs(eta))
  dPde <- (probs(eta + h, CS, extra) - probs(eta - h, CS, extra)) /
    (2 * h)
  # each estimated dpar beside mu: its design and dP / d(its eta), the
  # derivative taken on the link scale through the dpar's inverse link
  for (dnm in names(more)) {
    m <- more[[dnm]]
    if (!is.null(m$lp[["constant"]])) next
    dm <- lp_delta_A(object, m$lp, m$ed, newdata, use_re, jc, has_rr, rrj)
    hm <- 1e-5 * pmax(1, abs(m$eta))
    at <- function(e) {
      mv <- more_v
      mv[[dnm]] <- as.vector(m$lp[["link"]]$linkinv(e))
      probs(eta, CS, extra, mv)
    }
    more[[dnm]]$A <- as.matrix(dm$A)
    more[[dnm]]$pos <- dm$coef_pos
    more[[dnm]]$dP <- (at(m$eta + hm) - at(m$eta - hm)) / (2 * hm)
  }
  more <- Filter(function(m) !is.null(m$dP), more)
  # each threshold's group-level effects, a predictor of their own that
  # moves one column of the offsets
  for (g in if (use_re) cs_group_lps(object$frame, lp[["resp"]],
                                     lp[["dpar"]])) {
    edg <- lp_eta_design(object, g, newdata, TRUE, allow_new_levels)
    dg <- lp_delta_A(object, g, edg, newdata, TRUE, jc, has_rr, rrj)
    hg <- 1e-5 * pmax(1, abs(CS[, g[["cs_k"]]]))
    moved <- function(s) {
      M <- CS
      M[, g[["cs_k"]]] <- M[, g[["cs_k"]]] + s * hg
      probs(eta, M, extra)
    }
    more[[g[["dpar"]]]] <- list(lp = g, ed = edg, A = as.matrix(dg$A),
                                pos = dg$coef_pos,
                                dP = (moved(1) - moved(-1)) / (2 * hg))
  }

  # one n x K derivative block per estimated extra parameter, paired
  # with its row in the joint covariance
  extra_d <- list()
  extra_pos <- integer(0)
  cs_par <- vapply(csv, `[[`, "", "par")
  for (nm in names(extra)) {
    ep <- which(jc$names == nm)
    val <- extra[[nm]]
    ci <- match(nm, cs_par)
    for (j in seq_along(val)) {
      if (j > length(ep)) next
      hj <- 1e-5 * max(1, abs(val[j]))
      d <- if (is.na(ci)) {
        ehi <- extra
        elo <- extra
        ehi[[nm]][j] <- val[j] + hj
        elo[[nm]][j] <- val[j] - hj
        (probs(eta, CS, ehi) - probs(eta, CS, elo)) / (2 * hj)
      } else {
        chi <- CS
        clo <- CS
        chi[, j] <- chi[, j] + hj * csv[[ci]]$vals
        clo[, j] <- clo[, j] - hj * csv[[ci]]$vals
        (probs(eta, chi, extra) - probs(eta, clo, extra)) / (2 * hj)
      }
      extra_d[[length(extra_d) + 1L]] <- d
      extra_pos <- c(extra_pos, ep[j])
    }
  }
  n_beta <- ncol(A)
  n_more <- vapply(more, function(m) ncol(m$A), 0L)
  all_pos <- c(pos, unlist(lapply(more, `[[`, "pos")), extra_pos)
  # `weights` collapses the K columns into ONE displayed quantity,
  # sum_k w_k p_k - the expected category number for w = the codes. The
  # weights go on the GRADIENT before the quadratic form, so the
  # covariances between the category probabilities are kept, which
  # summing K separate standard errors would throw away.
  if (!is.null(weights)) {
    stopifnot(length(weights) == K)
    collapse <- function(d) matrix(as.vector(d %*% weights), n, 1L)
    P0 <- collapse(P0)
    dPde <- collapse(dPde)
    extra_d <- lapply(extra_d, collapse)
    for (i in seq_along(more)) more[[i]]$dP <- collapse(more[[i]]$dP)
  }
  nq <- ncol(P0)
  SE <- matrix(NA_real_, n, nq)
  G <- matrix(0, n, n_beta + sum(n_more) + length(extra_d))
  # the variance that is not coefficient uncertainty on each predictor,
  # an exact gp()'s kriging variance or a new level's, through the same
  # derivative its eta has; frm_linpred(se.fit = TRUE) adds it, and the
  # category probabilities left it out
  # one draw over the predictors a level's block spans (extra_var_grad())
  eds <- c(list(mu = ed), lapply(more, `[[`, "ed"))
  evs <- lapply(eds, function(e) lp_extra_var(object, e, use_re))
  for (k in seq_len(nq)) {
    G[, seq_len(n_beta)] <- dPde[, k] * A
    off <- n_beta
    for (m in more) {
      G[, off + seq_len(ncol(m$A))] <- m$dP[, k] * m$A
      off <- off + ncol(m$A)
    }
    for (i in seq_along(extra_d)) G[, off + i] <- extra_d[[i]][, k]
    v <- extra_var_grad(evs, eds,
                        c(list(mu = dPde[, k]),
                          lapply(more, function(m) m$dP[, k])),
                        jc_rowvar(jc, G, all_pos))
    SE[, k] <- sqrt(pmax(v, 0))
    lost_k <- jc_nonest(jc, G, all_pos)
    SE[lost_k, k] <- NaN
    lost_dir <- if (k == 1L) lost_k else lost_dir | lost_k
  }
  if (nq) se_pred_warn(lost_dir, fit = object)
  nonest <- ed[["nonest"]]
  for (m in more) nonest <- nonest | m$ed[["nonest"]]
  if (any(nonest)) {
    P0[nonest, ] <- NA_real_
    SE[nonest, ] <- NA_real_
  }
  if (is.null(weights)) {
    colnames(P0) <- colnames(SE) <-
      object$frame[["y_levels"]][[rspec$resp_name]] %||%
        as.character(ord_code0(fam) + seq_len(K) - 1L)
  }
  list(P = P0, se = SE)
}

#' Mean and variance of the CATEGORY INDEX under the fitted category
#' distribution, `E[Y] = sum_k k p_k` and `Var[Y]`, in fitted-row space.
#'
#' An ordinal response has no mean, but every consumer that needs one
#' number per observation (a residual, a residuals-versus-fitted plot,
#' DHARMa's `fittedPredictedResponse`) needs one anyway. Scoring the
#' categories by their own integer codes is the standard fallback: it is
#' what `y - E[Y]` means in brms's `residuals()` (which subtracts drawn
#' categories from the observed ones) and it is monotone in the latent
#' predictor, which is all the plots and the rank transform use it for.
#'
#' @noRd
ord_cat_moments <- function(object, rspec) {
  P <- ord_probs(object, rspec)
  k <- ord_code0(rspec$family) + seq_len(ncol(P)) - 1L
  m <- as.numeric(P %*% k)
  v <- as.numeric(P %*% (k^2)) - m^2
  list(mean = m, var = v, P = P)
}

#' OSA integration window and row split for a censored response, or NULL
#' when nothing is censored.
#'
#' A censored row contributes a probability MASS: on the tape its
#' likelihood no longer depends on the observation, so `oneStepPredict`
#' either inverts a singular system (`fullGaussian`) or integrates a flat
#' slice to infinity (`oneStepGeneric`). Both are real: the "observation"
#' on such a row is an event, not a value, and has no one-step CDF.
#' What IS well defined is the CDF of the uncensored rows conditional on
#' the censoring events, which is what subset/conditional buys. Under
#' type-I censoring (one censoring point per side) an uncensored row is
#' exactly a draw that landed inside the window, so its PIT renormalizes
#' on that window just as a `trunc()` fit's does.
#'
#' The window is `(lo, hi]`, whose mass is `F(hi) - F(lo)`, for a
#' continuous and a discrete response alike: a count left-censored at
#' `lo` is `Y <= lo` and one right-censored at `hi` is `Y > hi` (see
#' `row_lpdf()`), so an uncensored count lies in `lo + 1, ..., hi`. On a
#' continuous response the ends carry no mass, and the window is
#' written `[lo, hi]`. `discrete` reads the uncensored rows on the
#' lattice: one at `lo` itself would be a censored value recorded as
#' observed.
#'
#' @noRd
osa_cens_domain <- function(av, y, discrete = FALSE) {
  cen <- av[["cens"]]
  if (is.null(cen) || !any(cen != 0)) return(NULL)
  if (any(cen == 2)) {
    frm_stop("residuals(type = \"osa\") does not support interval censoring ",
             "(cens code 2): an interval-censored row observes an event, not ",
             "a value, and the uncensored rows' observation window is then ",
             "not a single interval", call. = FALSE)
  }
  i_obs <- which(cen == 0)
  if (!length(i_obs)) {
    frm_stop("residuals(type = \"osa\") needs at least one uncensored ",
             "observation", call. = FALSE)
  }
  point <- function(idx, side) {
    p <- unique(y[idx])
    if (length(p) > 1L) {
      frm_stop("residuals(type = \"osa\") on a cens() fit needs one ",
               side, "-censoring point shared by every censored row ",
               "(type-I censoring); got ", length(p), " distinct points. ",
               "With row-varying censoring times the distribution of an ",
               "uncensored response is not identified without a model for ",
               "the censoring process. dharma_residuals() needs no such ",
               "model: it scores each censored row on the event it ",
               "observes, which is uniform under the model whatever the ",
               "censoring times", call. = FALSE)
    }
    p
  }
  i_r <- which(cen == 1)
  i_l <- which(cen == -1)
  hi <- if (length(i_r)) point(i_r, "right") else Inf
  lo <- if (length(i_l)) point(i_l, "left") else -Inf
  if (any(y[i_obs] < lo) || any(y[i_obs] > hi) ||
        (discrete && any(y[i_obs] == lo))) {
    frm_stop("residuals(type = \"osa\") on a cens() fit found uncensored ",
             "responses outside the censoring window ",
             if (discrete) "(" else "[", lo, ", ", hi,
             "]; the censoring is not type-I and the one-step CDF has no ",
             "well-defined domain", call. = FALSE)
  }
  list(lo = lo, hi = hi, subset = i_obs, conditional = c(i_l, i_r))
}

#' Arguments `residuals.brmsfit()` has that this one does not.
#'
#' `re_formula` is not a refusal of principle: a residual here is
#' conditional on the random-effect modes, and a population residual is
#' one `fitted(re_formula = NA)` away. It is named so that a ported brms
#' call is told which it is.
#'
#' @noRd
residuals_unsupported <- c(
  re_formula = paste("residuals() here is conditional on the",
                     "random-effect modes, always. For the population",
                     "residual take y - fitted(re_formula = NA)"),
  method = paste("brms's `method` chooses the predictive distribution;",
                 "this package has one. The one-step-ahead algorithm is",
                 "chosen with `osa_method`")
)

#' Residuals from a frmtmb fit
#'
#' `"osa"` gives one-step-ahead (conditional quantile) residuals via
#' [TMB::oneStepPredict()]: standard-normal under a correctly specified
#' model, valid under correlated observations where pearson residuals
#' mislead. With no group-level term, a residual of the default
#' route is the randomized quantile residual of the fitted
#' distribution: `qnorm(F(y))` for a continuous response, and for a
#' count `qnorm(u)` with `u` drawn uniformly on `[F(y - 1), F(y)]`. The
#' uniforms are TMB's: `set.seed(123)` by default, so the same fit gives
#' the same residuals and the session's random stream is left as it
#' was; pass `seed =` (through `...`) for other draws, or `seed = NULL`
#' for the session's stream. A residual is read in the tail its row lies
#' in, so it holds far out on either side (about +-37 and beyond).
#'
#' With a group-level term, TMB integrates the random effects of each
#' one-step predictive by the Laplace approximation, and that is
#' approximate. Against the exact one-step predictive, by quadrature on
#' 20 groups of 10 rows (three data sets per family), the median error
#' was below 0.001 under `(1 | g)` on seven count families and 0.006 to
#' 0.016 under a latent `ar()` on poisson and the zero-inflated and
#' hurdle counts. The largest was 0.15 under `(1 | g)` and 0.13 under
#' `ar()`. The error is largest on the first row of each group, whose
#' predictive is an integral over the group effect's prior alone. Over
#' many rows the residuals stay calibrated: their Kolmogorov-Smirnov
#' p-value against N(0, 1) was within 0.13 of that of the exact
#' residuals on each of 42 fits. Read a single residual near a cutoff
#' with that error in mind.
#'
#' A case weight is a frequency, as `weights()` is in the likelihood
#' (brms's reading): a row of weight `w` gets the residual of the last
#' of `w` copies of it, given the other `w - 1`, and the later rows are
#' conditioned on all `w` copies. A row of weight 0 is no part of the
#' fitted likelihood and gets `NA`. A weight between 0 and 1 on a
#' continuous response read off its CDF (`osa_method = "cdf"`) gives the
#' residual of a fresh copy of the row, given the rows before it; at a
#' weight of 1 the two readings are the same. On a count it gets
#' `NA`, with a warning: there TMB reads the row's mass from the weighted
#' density, `p^w`, so a count's randomization would be wrong. A residual
#' that `oneStepPredict()` cannot form is `NaN` with a warning.
#'
#' The cost grows faster than the number of rows: TMB makes three
#' evaluations of the whole objective per row, each with an inner
#' optimization when there are random effects. The rows are handed to
#' `oneStepPredict()` in blocks of about `sqrt(n)`, each conditioned on
#' the rows before it, so that the objective carries the CDF of one block
#' at a time. With `(1 | g)` and 2000 rows in 100 groups, poisson
#' residuals took about a minute and negbinomial ones about two, on a
#' loaded machine.
#'
#' On a `trunc()`ed response, `"response"` residuals are taken against
#' the truncated mean `E[Y | lb <= Y <= ub]`. `"pearson"` divides by the
#' untruncated family variance, so it is conservative there. `"osa"`
#' builds its conditional CDF on `[lb, ub]` (see `osa_method`).
#'
#' On a `cens()`ed response, `"osa"` returns `NA` for every censored
#' row: what is observed there is an event (`Y > c`), not a value, and
#' an event has no one-step CDF. The uncensored rows get residuals
#' conditional on the censoring events, which needs one censoring point
#' per side (type-I censoring); row-varying censoring times and interval
#' censoring are refused. An uncensored row is a draw that fell inside
#' the window `(lo, hi]` the censoring points leave, so its one-step CDF
#' is renormalized on `F(hi) - F(lo)`. A count is read on the integer
#' lattice, as its censoring bound is (left censoring at `k` is
#' `Y <= k`, right censoring `Y > k`; see [frmtmb_family()]): an
#' uncensored count lies in `lo + 1, ..., hi`, and its residual is
#' randomized over its own step of the renormalized CDF. A core
#' family with a CDF takes `osa_method = "cdf"` there.
#' [dharma_residuals()] covers what is refused here: it scores each
#' censored row on the event it observes, with any censoring times and
#' an interval included (see its section "Censored responses").
#'
#' @section Ordinal and other category responses:
#' `"response"` (`"ordinary"`) and `"pearson"` are refused for an
#' ordinal family (`cumulative()`, `sratio()`, `cratio()`, `acat()`), a
#' `categorical()` family and a `multinomial()` family. brms refuses
#' the same two types for the same families ("Predictive errors are not
#' defined for ordinal or categorical models"): the response is a
#' category or a vector of counts over categories, so `y - E[Y]` has no
#' scale to be read on.
#'
#' On an ordinal fit, `"osa"` gives a residual that uses only the
#' order. It uses `"oneStepGeneric"` over the discrete support `1..K`,
#' which makes the residuals randomized quantile residuals.
#' [dharma_residuals()] is the simulation-based alternative.
#' `"deviance"` is refused, as it is for every family without a
#' standard unit deviance.
#'
#' @section Deviance residuals:
#' `"deviance"` returns `sign(y - E[Y]) * sqrt(w * d)`, where the unit
#' deviance `d = 2 * (loglik of the saturated fit - loglik at the fitted
#' value)` is taken with the dispersion parameter held at its estimate,
#' and `w` is the `weights()` addition term (1 by default). For the
#' exponential-dispersion families this is the glm unit deviance, so a
#' fixed-effect fit reproduces `residuals(glm(...), type = "deviance")`
#' exactly.
#'
#' Supported families: `gaussian`, `poisson`, `binomial`, `bernoulli`,
#' `Gamma`, `exponential`, `inverse.gaussian`, `negbinomial`
#' (`nbinom2`), `nbinom1`, `geometric`, `beta`, and `tweedie`. Every
#' other family is refused: ordinal, mixture, multinomial, hurdle,
#' zero-inflated and location-shift families have no standard unit
#' deviance. `nbinom1` follows glmmTMB and evaluates the
#' negative-binomial size at the fitted row's `mu / phi`; letting the
#' size follow the saturated mean is not a deviance (the difference goes
#' negative). `trunc()`ed and `cens()`ed responses are refused as well,
#' because the fitted likelihood there is not the family's own density.
#'
#' A gaussian response with `se()` has no common dispersion for a raw
#' squared residual to be measured against, so the known variance
#' enters as a glm prior weight `sigma^2 / s_i^2` on top of `w`, where
#' `s_i` is the row's residual sd (the quantity `"pearson"` divides
#' by). Without `se()` that weight is 1 and nothing changes; `se(x)`
#' alone maps `sigma` out at 1, leaving the familiar `1 / se_i^2` of a
#' known-variance weighted fit.
#'
#' In a mixed model the residuals are conditional on the random-effect
#' modes, the glmmTMB convention: `E[Y]` is [fitted()], not the
#' population-level mean.
#'
#' @section Residual correlation terms:
#' Under an `ar()`, `ma()`, `arma()`, `cosy()` or `unstr()` term (see
#' [frmtmb-autocor]) the residual covariance of a group is `D R D` with
#' `R` unit-diagonal and `D` the marginal residual SDs, and `"pearson"`
#' divides by the marginal SD of the row. That is `sigma` under `cosy()`
#' and `unstr()`. Under `ar()`, `ma()` and `arma()` with `cov = TRUE`,
#' `sigma` is the innovation SD, as in brms, and the marginal SD is
#' larger: `sigma / sqrt(1 - ar^2)` for an AR(1).
#' What `"response"` and `"pearson"` do NOT do is decorrelate: plotted
#' against time within a group they still show the fitted
#' autocorrelation, which is the intended reading. `"osa"` is refused,
#' because the taped likelihood is a joint density per group rather
#' than a product of per-observation terms; [dharma_residuals()] works,
#' since [simulate()] draws one correlated residual per group.
#'
#' `deviance(fit)` is unrelated: it stays `-2 * logLik(fit)` (the lme4
#' convention), which for a mixed model is the Laplace-approximated
#' marginal deviance and does **not** equal `sum(residuals(fit, type =
#' "deviance")^2)`.
#'
#' @param object A `frmtmb_fit`.
#' @param type `"response"` (brms spells the same thing `"ordinary"`,
#'   and both are accepted), `"pearson"`, `"deviance"`, or `"osa"`.
#'   brms's `residuals()` takes `newdata` in this position; this one
#'   has always taken `type` there, so give `newdata` by name.
#' @param osa_method Method for [TMB::oneStepPredict()]. The default
#'   is `"cdf"` for a core family with a CDF: each row is
#'   read against its family's own CDF, inside its own `trunc()` window
#'   and its censoring window,
#'   and a count is randomized over its own step of that CDF. An
#'   untruncated, uncensored, unweighted `gaussian()` defaults to
#'   `"fullGaussian"`, which is exact for a gaussian response. An ordinal
#'   or CDF-less response uses `"oneStepGeneric"`, with the integration
#'   domain and discrete support taken from the `trunc()` bounds or the
#'   censoring window, which must then be the same for every row. On a
#'   count, `"oneStepGeneric"` needs a finite `discreteSupport`, and the
#'   gaussian methods are refused. `"fullGaussian"`, if asked for on a
#'   weighted fit, reads a weight as a precision,
#'   `(y - mu) sqrt(w) / sigma`, rather than as a frequency. A fit with
#'   `quadrature = TRUE` is refused: its objective has integrated the
#'   random effects already.
#' @param ... For `type = "osa"`: passed to [TMB::oneStepPredict()],
#'   and checked against that function's own formals. For every other
#'   type: refused, naming the argument. The `residuals.brmsfit()`
#'   arguments this one does not have (`re_formula`, `method`) are
#'   refused with the reason rather than reported as unknown names.
#' @param newdata Optional data frame holding the response and the
#'   predictors: the residual is its response minus `fitted(newdata = )`,
#'   with that fitted value's standard error, as brms's is. Only the
#'   `"response"` type is defined there.
#' @param resp For a multivariate fit: the responses to report. `NULL`
#'   (the default) reports all of them, as brms's `n x 4 x nresp` array
#'   with the third dimension named by response.
#' @param allow_new_levels With `newdata`: a grouping level the fit never
#'   saw is predicted as [fitted.frmtmb_fit()] predicts it, instead of
#'   an error.
#' @param ndraws brms's number of posterior draws to summarize. A
#'   maximum-likelihood fit has no Monte Carlo error to reduce, so it is
#'   accepted, changes nothing, and a message says so, as in
#'   [fitted.frmtmb_fit()].
#' @param draw_ids,sort,summary,robust brms's arguments. Each needs
#'   posterior draws and a maximum-likelihood fit has none, so each is
#'   refused by name with the reason. The default of each is accepted
#'   and changes nothing.
#' @param probs Probabilities of the two quantile columns, the ends of
#'   the Wald interval at those probabilities.
#' @return brms's summary matrix: `n` rows with `NULL` dimnames, as
#'   brms's are, and the columns `Estimate`, `Est.Error` and one per
#'   entry of `probs`, `NA` on censored rows.
#'   The observed response is fixed, so `Est.Error` is the standard
#'   error of the fitted value; a `"deviance"` or `"osa"` residual has
#'   none and reports `NA` there. A multivariate fit asked for more than
#'   one response gives an `n x 4 x nresp` array, as brms's does;
#'   `"osa"` is univariate only.
#'
#' @srrstats {G2.2} Parameters that expect a univariate response refuse a
#'   multivariate fit rather than silently using the first response. One
#'   guard serves every such method (`simulate()`, `dharma_residuals()`,
#'   `mixture_probs()`, `pp_check()`), and errors naming the method that
#'   is not yet multivariate. `residuals()` and `fitted()` answer for
#'   every response instead, as brms does.
#' @srrstats {RE4.10} Model residuals are returned by `residuals()`, in
#'   four types, with enough documentation to interpret them and to hand
#'   them to a user's own test. `"response"` and `"pearson"` are the usual
#'   forms; `"deviance"` is defined per family in a dedicated section that
#'   lists the supported families and distinguishes the residual from the
#'   model deviance reported by `deviance()`; `"osa"` gives one-step-ahead
#'   quantile residuals through [TMB::oneStepPredict()], which are
#'   standard normal under a correctly specified model whatever the
#'   family, and which stay valid for censored, truncated, and ordinal
#'   responses where Pearson residuals mislead. `dharma_residuals()`
#'   hands the simulation-based equivalent to DHARMa for the user's own
#'   tests, and `vignette("diagnostics")` works through the choice.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rpois(100, exp(0.3 + 0.4 * dd$x + rnorm(10, 0, 0.6)[dd$g]))
#' fit <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dd)
#'
#' # raw and variance-standardized residuals
#' head(residuals(fit))
#' head(residuals(fit, type = "pearson"))
#' # the usual overdispersion check for a poisson fit
#' pr <- residuals(fit, type = "pearson")[, "Estimate"]
#' sum(pr^2) / df.residual(fit)
#'
#' # one-step-ahead quantile residuals are standard normal under a
#' # correctly specified model, whatever the family. This block is
#' # \donttest{} because oneStepPredict() is 5.9 s of this example's
#' # 8.9 s, which puts the examples phase over R CMD check's 5 s
#' # threshold; --run-donttest still runs it.
#' \donttest{
#' r <- residuals(fit, type = "osa")[, "Estimate"]
#' qqnorm(r); qqline(r)
#' }
#' @seealso [frmtmb-scales] for which scale each type is on.
#' @export
residuals.frmtmb_fit <- function(object, type = c("response", "ordinary",
                                                  "pearson", "deviance",
                                                  "osa"),
                                 osa_method = NULL, ...,
                                 ndraws = NULL, draw_ids = NULL,
                                 sort = FALSE, summary = TRUE,
                                 robust = FALSE, probs = c(0.025, 0.975),
                                 newdata = NULL, resp = NULL,
                                 allow_new_levels = FALSE) {
  require_fit_packages(object)
  type <- frm_match_arg(type)
  # brms spells the raw residual "ordinary"; this package has always
  # spelled it "response", and both reach the same branch. The
  # spelling the CALLER used is what a refusal has to quote back
  written <- type
  if (identical(type, "ordinary")) type <- "response"
  fitted_refuse_draws_args("residuals()", ndraws, draw_ids, sort, summary,
                           robust)
  check_flag(allow_new_levels, "allow_new_levels")
  # the dots are checked HERE, not in residual_values(): the message and
  # the S3 contract table (`na.rm` on residuals()) are both keyed by the
  # name the caller typed, and residual_values() is not it
  frm_check_dots(..., .unsupported = residuals_unsupported,
                 .allow = if (identical(type, "osa")) {
                   names(formals(TMB::oneStepPredict))
                 })
  if (!is.null(newdata) && !is.data.frame(newdata)) {
    frm_stop("residuals(): `newdata` must be a data frame holding the ",
             "response, not ", arg_desc(newdata), call. = FALSE)
  }
  if (!is.null(newdata) && !identical(type, "response")) {
    frm_stop("residuals(newdata = ) is defined for type = \"", written,
             "\" only as far as brms defines it: the response minus the ",
             "expected value, type = \"ordinary\". A ", written, " residual ",
             "reads the fitted rows' own likelihood", call. = FALSE)
  }
  rnames <- names(object$spec$responses)
  resp <- resp_read(object, resp)
  if (is.null(resp)) {
    resp <- rnames
  } else {
    if (!is.character(resp) || !length(resp) || anyNA(resp)) {
      frm_stop("residuals(): `resp` must name one or more responses, or ",
               "NULL for all of them, not ", arg_desc(resp), call. = FALSE)
    }
    for (r in setdiff(resp, rnames)) stop_unknown_response(object, r)
  }
  if (length(rnames) > 1L && identical(type, "osa")) {
    # the one-step tape registers the observations of a univariate
    # response only (RTMB::OBS())
    frm_stop("residuals(type = \"osa\") is not supported yet for ",
             "multivariate fits: the one-step tape steps through the ",
             "observations of a single response. Use type = \"pearson\"",
             call. = FALSE)
  }
  per <- lapply(resp, function(r) {
    residuals_one(object, type, written, osa_method, r, newdata,
                  allow_new_levels, probs, ...)
  })
  if (length(per) == 1L) return(per[[1L]])
  # brms's multivariate shape: the responses stacked on the third
  # dimension, each an n x 4 summary
  if (any(vapply(per, function(p) length(dim(p)) != 2L, TRUE))) {
    frm_stop("residuals() stacks a multivariate fit into one ",
             "nrow x 4 x nresp array, and a matrix-valued response has a ",
             "layer per column, which does not stack with it. Ask for one ",
             "response at a time with resp =", call. = FALSE)
  }
  array(unlist(per, use.names = FALSE),
        c(nrow(per[[1L]]), ncol(per[[1L]]), length(per)),
        dimnames = list(NULL, colnames(per[[1L]]), resp))
}

#' One response's residual summary.
#'
#' @noRd
residuals_one <- function(object, type, written, osa_method, resp, newdata,
                          allow_new_levels, probs, ...) {
  fam <- object$spec$responses[[resp]]$family
  # before the polytomous refusal below, whose pointers are for an
  # ordinal fit, and before newdata, which has no route either
  if (fam_is_simplex(fam)) simplex_residuals_refusal(fam)
  if (type %in% c("response", "pearson")) {
    # brms refuses its two residual types for every polytomous family
    # (brms 2.23.0, brms:::.predictive_error()).
    # A categorical fit is left to residual_values(), which refuses
    # every type there, "osa" included, with its own reason.
    if (fam_is_polytomous(fam) &&
          !identical(fam[["type"]], "categorical")) {
      frm_stop("residuals(type = \"", written, "\") is not defined for ",
               "the '", fam[["family"]], "' family, as in brms: the ",
               "response is a category or a set of counts over ",
               "categories, so ",
               "y - E[Y] has no scale to be read on. On an ordinal fit, ",
               "type = \"osa\" gives randomized quantile residuals that ",
               "use only the order, and dharma_residuals() is the ",
               "simulation-based check", call. = FALSE)
    }
  }
  if (!is.null(newdata)) {
    return(residuals_newdata(object, resp, newdata, allow_new_levels,
                             probs))
  }
  r <- residual_values(object, type = type, osa_method = osa_method, ...,
                       resp = resp)
  se <- residual_point_se(object, type, r, resp)
  # no residual, no standard error: at a missing mi() row the fitted
  # value still has one, and brms reports all four columns NA there
  if (!is.null(se) && length(se) == length(r)) se[is.na(r)] <- NA_real_
  if (is.matrix(r)) {
    # a matrix-valued response (multinomial counts, the mvn mixture's
    # columns, lca item codes) has one residual per CELL, so the summary
    # is the same n x 4 x K array fitted() returns there
    return(brms_summary_array(r, se, probs))
  }
  # brms's row dimnames are NULL here;
  # carrying the data's row names made
  # rownames(residuals(fit)) differ from rownames(residuals(brmsfit))
  brms_summary_matrix(r, se, probs, rownames = NULL)
}

#' The residual at new rows: `newdata`'s response minus the expected
#' value `fitted(newdata = )` reports, with that value's standard error,
#' which is brms's `residuals(newdata = )` at `type = "ordinary"`. The
#' response term is evaluated on `newdata` the way the model frame
#' evaluated it, so `log(y) ~ x` is handled.
#'
#' @noRd
residuals_newdata <- function(object, resp, newdata, allow_new_levels,
                              probs) {
  rspec <- object$spec$responses[[resp]]
  if (identical(rspec$family[["type"]], "categorical")) {
    frm_stop("residuals() is not defined for a categorical family: the ",
             "categories carry no order, so a residual has no scale to ",
             "live on", call. = FALSE)
  }
  y <- tryCatch(eval(rspec$resp_expr, newdata, rspec$formula_env),
                error = function(e) NULL)
  # a bernoulli response is compared with the fit on its 0/1 codes
  if (length(y) == nrow(newdata)) {
    y <- response_codes_newdata(rspec, y, "residuals(newdata = )")
  }
  if (is.null(y) || !is.numeric(y) || is.matrix(y) ||
      length(y) != nrow(newdata)) {
    frm_stop("residuals(newdata = ) needs the observed response to ",
             "subtract from, and newdata does not supply '",
             deparse1(rspec$resp_expr), "' as a numeric column for its ",
             nrow(newdata), " rows. Add it, or use fitted(newdata = ) ",
             "for the expected value alone", call. = FALSE)
  }
  f <- fitted(object, newdata = newdata, resp = resp,
              allow_new_levels = allow_new_levels)
  if (length(dim(f)) != 2L) {
    frm_stop("residuals(newdata = ): the expected value of '", resp,
             "' is not one number per row, so there is no response minus ",
             "it to form", call. = FALSE)
  }
  brms_summary_matrix(as.numeric(y) - f[, "Estimate"], f[, "Est.Error"],
                      probs, rownames = NULL)
}

#' The standard error of a residual, or `NULL` where none is defined.
#'
#' The observed response is fixed, so the spread of `y - mu` is the
#' spread of `mu`, which is the quantity [fitted()] reports. A Pearson
#' residual divides by the row's residual standard deviation, so its
#' standard error divides by the same number; that divisor is read off
#' the two residual types rather than recomputed, and a row whose raw
#' residual is exactly zero carries no ratio and reports `NA`.
#'
#' A deviance or one-step-ahead residual is a nonlinear transform of the
#' whole row likelihood, and neither has a standard error here.
#'
#' @noRd
residual_point_se <- function(object, type, r, resp = NULL) {
  if (!type %in% c("response", "pearson")) return(NULL)
  se_mu <- tryCatch(fitted_point_se(object, NULL, NULL, "response", resp,
                                    NULL, FALSE, r),
                    error = keep_missing(NULL))
  if (is.null(se_mu)) return(NULL)
  if (is.matrix(r)) {
    # a cell of a matrix-valued response has no Pearson scale to divide
    # by, so only the raw residual carries one
    return(if (identical(type, "response") && is.matrix(se_mu)) {
      se_mu
    } else NULL)
  }
  if (is.matrix(se_mu)) return(NULL)
  if (identical(type, "response")) return(se_mu)
  r0 <- residual_values(object, type = "response", resp = resp)
  sc <- r0 / r
  sc[!is.finite(sc)] <- NA_real_
  se_mu / sc
}

# The core families whose density branches on y == 0 (and y == 1) for a
# point mass. oneStepPredict() re-tapes the density with the response as
# an "osa" object, which has no comparison operator, so each of them
# failed there with base R's "comparison (==) is possible only for
# atomic and list types" (all ten measured). Named
# rather than read off a zi, hu or zoi dpar, so that a custom family
# whose density unwraps the osa object is not refused with them.
osa_point_mass_families <- c(
  "zero_inflated_poisson", "zero_inflated_negbinomial",
  "zero_inflated_binomial", "zero_inflated_beta_binomial",
  "zero_inflated_beta", "xbeta",
  "ordbeta",
  "zero_inflated_asym_laplace", "zero_one_inflated_beta",
  "hurdle_poisson", "hurdle_negbinomial", "hurdle_gamma",
  "hurdle_lognormal", "hurdle_cumulative",
  # no branch, but the same mass at zero, which the one-step integral of
  # a density cannot see: NaN on 71 of 150 rows
  "tweedie")

#' Whether a family has a CDF the one-step `"cdf"` route can read: a
#' `cdf_log` pair, or the probability-scale `cdf` slot.
#'
#' @noRd
osa_has_cdf <- function(fam) {
  cdf <- fam_cdf_slot(fam)
  !is.null(fam[["cdf_log"]]) || !is.null(cdf)
}

#' Whether the response reached the objective as the observation of
#' `oneStepPredict(method = "cdf")`: an `osa` object whose data-term
#' indicator has three columns, the density and the two tails.
#'
#' @noRd
osa_is_cdf <- function(y) methods::is(y, "osa") && NCOL(y@keep) == 3L

#' Both log tails of a family's CDF at `q` (data) for the one-step route,
#' from `cdf_log` where the family declares it and from `cdf` (a
#' probability) and `lccdf` (a log) otherwise, as `pp_pair()` reads
#' them, but on the tape; core's bernoulli in closed form
#' (`osa_bernoulli_pair()`).
#'
#' @noRd
osa_log_pair <- function(fam, q, dpv, av, extra, n) {
  if (identical(fam[["family"]], "bernoulli") &&
        identical(frm_family_package(fam), "frmtmb")) {
    return(osa_bernoulli_pair(fam, q, dpv, n))
  }
  if (!is.null(fam[["cdf_log"]])) {
    return(fam_log_pair(fam, q, dpv, av, extra, n))
  }
  Fp <- fam_cdf(fam, q, dpv, av, extra)
  lS <- if (has_lccdf(fam)) fam_lccdf(fam, q, dpv, av, extra) else log1p(-Fp)
  list(lF = cdf_rows(log(Fp), n), lS = cdf_rows(lS, n))
}

#' A bernoulli response's two log tails in closed form, for the one-step
#' tape: a 0 has `F = 1 - p` and `P(Y > 0) = p`, a 1 has `F = 1` and no
#' upper tail. The family's `cdf_log` reads them through the incomplete
#' beta at one trial, which is exact too and dearer on a tape TMB
#' evaluates three times per row.
#'
#' @noRd
osa_bernoulli_pair <- function(fam, q, dpv, n) {
  "[<-" <- RTMB::ADoverload("[<-")
  pq <- dpar_complement(dpv, "mu", fam[["links"]][["mu"]])
  lq <- cdf_rows(log(pq[["q"]]), n)
  lp <- cdf_rows(log(pq[["p"]]), n)
  q <- rep_len(q, n)
  lF <- 0 * lq
  lS <- 0 * lq
  i0 <- which(q == 0)
  i1 <- which(q != 0)
  if (length(i0)) {
    lF[i0] <- lq[i0]
    lS[i0] <- lp[i0]
  }
  if (length(i1)) lS[i1] <- -Inf
  list(lF = lF, lS = lS)
}

#' `log P(Y <= y)` and `log P(Y > y)` of each row, inside the `trunc()`
#' window where there is one, floored at -1e4.
#'
#' The floor is not cosmetic. `oneStepPredict()` multiplies each tail by
#' a data-term indicator that is a PARAMETER of its tape, and an
#' indicator of 0 times a tail of `-Inf` (the survivor at a binomial's
#' last count) is `NaN`, not 0. RTMB's own `dGenericOSA()` floors at
#' `log(1e-300)`, which clamped a residual at about -37; this floor is
#' past any residual a double can hold.
#'
#' `cwin`, from `osa_cens_window()`, is the window `(lo, hi]` a `cens()`
#' fit's censoring points leave the uncensored rows. Its tails are
#' `F(y) - F(lo)` and `F(hi) - F(y)`, NOT divided by the window's mass:
#' TMB divides each row's mass and lower tail by the sum of its two
#' tails, which is then that mass, so the row is read conditional on
#' having fallen inside the window, while its density term stays the
#' fitted one, which the later rows are conditioned on. Inside a
#' `trunc()` window both tails are divided by that window's mass, as
#' the density term is.
#'
#' @noRd
osa_cdf_tails <- function(fam, y, dpv, av, extra, cwin = NULL) {
  n <- length(y)
  pair <- function(q) osa_log_pair(fam, q, dpv, av, extra, n)
  py <- pair(y)
  out <- list(lower = py[["lF"]], upper = py[["lS"]])
  none <- rep(FALSE, n)
  rows <- seq_len(n)
  te <- NULL
  lz <- 0
  if (!is.null(av[["trunc_lb"]]) || !is.null(av[["trunc_ub"]])) {
    te <- trunc_edges(fam, av, n)
    if (!all(te$lo_abs & te$hi_abs)) {
      # the window (lb', ub] the likelihood renormalizes on, split at y
      plo <- pair(ifelse(te$lo_abs, y, te$lo))
      phi <- pair(ifelse(te$hi_abs, y, te$hi))
      lz <- log_window(plo, phi, te$lo_abs, te$hi_abs, rows)
      out <- list(lower = log_window(plo, py, te$lo_abs, none, rows) - lz,
                  upper = log_window(py, phi, none, te$hi_abs, rows) - lz)
    } else {
      te <- NULL
    }
  }
  if (!is.null(cwin)) {
    lo <- rep(cwin[["lo"]], n)
    hi <- rep(cwin[["hi"]], n)
    if (!is.null(te)) {
      lo <- pmax(lo, ifelse(te$lo_abs, -Inf, te$lo))
      hi <- pmin(hi, ifelse(te$hi_abs, Inf, te$hi))
    }
    lo_abs <- !is.finite(lo)
    hi_abs <- !is.finite(hi)
    # an absent edge is never read
    plo <- if (all(lo_abs)) py else pair(ifelse(lo_abs, y, lo))
    phi <- if (all(hi_abs)) py else pair(ifelse(hi_abs, y, hi))
    out <- list(lower = log_window(plo, py, lo_abs, none, rows) - lz,
                upper = log_window(py, phi, none, hi_abs, rows) - lz)
  }
  floor_l <- rep(-1e4, n)
  lapply(out, function(l) RTMB::logspace_add(cdf_rows(l, n), floor_l))
}

#' One response's contribution to the objective under
#' `oneStepPredict(method = "cdf")`: the density where the first column
#' of the data-term indicator is on, and `log F(y)` and `log S(y)` where
#' the second and third are.
#'
#' Under this method the response is data, not a parameter of the tape,
#' so the family's own density reads it as it does in a fit: a point
#' mass that branches on `y == 0` and a density whose arithmetic needs a
#' whole count both work.
#'
#' A case weight `w` is a frequency, as in the fit, whose likelihood is
#' `w` copies of the row. The density term keeps `w`, because it is also
#' how the row conditions the later ones on a group-level term, and each
#' tail gets `w - 1` copies of the density beside it. TMB's row mass,
#' `p / (F + S)` from the three terms, is then `p` and its CDF `F`: the
#' residual of the last of the `w` copies, given the other `w - 1`. With
#' the tails read alone, a weight of 2 differed from the duplicated row by
#' up to 0.33 under `(1 | g)`, and with the weight on the tails too a
#' count's step was `p^w` wide.
#'
#' @noRd
osa_cdf_loglik <- function(fam, yobs, yraw, dpv, av, extra, w) {
  keep <- yobs@keep
  n <- length(yraw)
  ll <- row_lpdf(fam, yraw, yraw, dpv, av, extra)
  # below a weight of 1 the tails carry no copy of the density: with
  # w - 1 copies they were S(y | u) / p(y | u)^(1 - w), which a group
  # effect's prior does not integrate (a row of weight 0 read NaN), and
  # with none they are the CDF of a fresh copy of the row. A count's row
  # mass still comes from the w ll term, p^w and not p, so a count's
  # such rows are NA (residual_values())
  wl <- (pmax(w, 1) - 1) * ll + numeric(n)
  # the rows whose tails TMB can switch on in this call: residual_values()
  # steps through the rows in blocks, and a row outside the block has
  # both tail indicators fixed at 0, so its tails would only cost
  rows <- getOption("frmtmb.osa_tail_rows") %||% seq_len(n)
  sub <- function(l) lapply(l, function(v) if (length(v) == n) v[rows] else v)
  ct <- osa_cdf_tails(fam, yraw[rows], sub(dpv), sub(av), extra,
                      osa_cens_window(av, yraw))
  sum(keep[, 1] * w * ll) +
    sum(keep[rows, 2] * (ct[["lower"]] + wl[rows]) +
          keep[rows, 3] * (ct[["upper"]] + wl[rows]))
}

#' The window `c(lo = , hi = )` that a `cens()` fit's censoring points
#' leave the uncensored rows, an absent side infinite, or `NULL` when no
#' row is censored. `osa_cens_domain()` has checked that each side has
#' one point.
#'
#' @noRd
osa_cens_window <- function(av, y) {
  cen <- av[["cens"]]
  if (is.null(cen) || !any(cen != 0)) return(NULL)
  cen <- rep_len(cen, length(y))
  c(lo = if (any(cen == -1)) y[cen == -1][1L] else -Inf,
    hi = if (any(cen == 1)) y[cen == 1][1L] else Inf)
}

#' The blocks of rows `residual_values()` hands `oneStepPredict()` one at
#' a time under `method = "cdf"`, or `NULL` for one call over every row.
#'
#' The tape carries a CDF pair for every row that can be switched on, and
#' TMB evaluates the whole tape three times per row, so over every row the
#' tails cost `n` times what the density costs; that made a poisson
#' `(1 | g)` fit of 2000 rows take 34 minutes.
#' A block of rows `a..b` is called
#' with the rows before it as `conditional` and the rows after it switched
#' off, which is the same one-step predictive, and its tape carries the
#' tails of the block alone (`osa_cdf_loglik()`). Blocks of about
#' `sqrt(n)` rows balance the tails against retaping the objective per
#' block.
#'
#' On a `cens()` fit (`cb`, from `osa_cens_domain()`) the blocks hold
#' the uncensored rows alone, and `residual_values()` conditions each
#' on every censored row as well.
#'
#' @noRd
osa_cdf_blocks <- function(n, args, cb = NULL) {
  if (is.null(cb) &&
        (!is.null(args[["subset"]]) || !is.null(args[["conditional"]]))) {
    return(NULL)
  }
  rows <- if (is.null(cb)) seq_len(n) else cb$subset
  size <- max(getOption("frmtmb.osa_block", 0L), ceiling(sqrt(n)), 20L)
  if (length(rows) <= size) return(NULL)
  split(rows, ceiling(seq_along(rows) / size))
}

#' The one-step residual from the log columns `oneStepPredict()` returns,
#' read in the tail the row lies in.
#'
#' TMB forms `qnorm(Fx - U px)` on the probability scale, so a row whose
#' upper tail is below about 1e-16 reads `Inf`: a poisson count of 60
#' about a mean of 3, whose residual is 15.24, did, with a warning that
#' blamed the CDF. Here `log Fx`, `log Sx` and `log px` come from `nll`,
#' `nlcdf.lower` and `nlcdf.upper`, and a row with `Fx > 1/2` is read as
#' `-qnorm(Sx + U px)` on the log scale. `U` is the row's uniform as TMB
#' drew it, 0 for a continuous response.
#'
#' @noRd
osa_tail_residual <- function(pred, U) {
  l1pe <- function(d) ifelse(d > 0, d + log1p(exp(-d)), log1p(exp(d)))
  lse <- function(a, b) {
    m <- pmax(a, b)
    ifelse(is.finite(m), m + log1p(exp(-abs(a - b))), m)
  }
  d <- pred[["nlcdf.lower"]] - pred[["nlcdf.upper"]]
  lF <- -l1pe(d)
  lS <- -l1pe(-d)
  lp <- -lse(pred[["nll"]] - pred[["nlcdf.lower"]],
             pred[["nll"]] - pred[["nlcdf.upper"]])
  U <- rep_len(U, length(d))
  lower <- !is.na(lF) & lF <= log(0.5)
  # the row's mass is at most its own tail; a rounding past it is not one
  ratio <- pmin(exp(lp - lF), 1)
  r <- numeric(length(d))
  # a log probability above 0 is no probability; it comes only from a row
  # whose mass TMB could not read, a weight below 1, set NA afterwards
  tl <- pmin(lF[lower] + log1p(-U[lower] * ratio[lower]), 0)
  r[lower] <- stats::qnorm(tl, log.p = TRUE)
  up <- !is.na(lF) & !lower
  r[up] <- -stats::qnorm(pmin(lse(lS[up], log(U[up]) + lp[up]), 0),
                         log.p = TRUE)
  r[!is.finite(d)] <- NaN
  r
}

#' The uniforms `oneStepPredict()` drew for a discrete response, drawn
#' again: `set.seed(seed)` as it does, or, with `seed = NULL`, from the
#' stream as it stood before the call (`rs0`). The global stream is left
#' as `oneStepPredict()` left it. `NULL` when the draws cannot be
#' replayed (no stream before the call).
#'
#' @noRd
osa_uniforms <- function(n, seed, rs0) {
  ge <- globalenv()
  rs1 <- get0(".Random.seed", envir = ge, inherits = FALSE)
  on.exit({
    if (is.null(rs1)) {
      if (exists(".Random.seed", envir = ge, inherits = FALSE)) {
        rm(".Random.seed", envir = ge)
      }
    } else {
      assign(".Random.seed", rs1, envir = ge)
    }
  })
  if (!is.null(seed)) {
    set.seed(seed)
  } else {
    if (is.null(rs0)) return(NULL)
    assign(".Random.seed", rs0, envir = ge)
  }
  stats::runif(n)
}

#' @noRd
residual_values <- function(object, type = c("response", "pearson",
                                             "deviance", "osa"),
                            osa_method = NULL, ..., resp = NULL) {
  type <- frm_match_arg(type)
  # The dots reach TMB::oneStepPredict() and ONLY on the osa branch.
  # They are CHECKED by residuals(), the public method, whose name is
  # what the refusal has to print.
  rspec <- if (is.null(resp)) single_response(object, "residuals()") else {
    object$spec$responses[[resp]]
  }
  fam <- rspec$family
  if (identical(fam[["type"]], "categorical")) {
    # nothing here is defined on a nominal scale: the categories carry
    # no order, so there is no y - E[Y] to form and no CDF to invert
    frm_stop("residuals() is not defined for a categorical family: the ",
             "categories carry no order, so a residual has no scale to live ",
             "on. Compare fitted(fit) (the n x K category probabilities) ",
             "against the observed categories instead", call. = FALSE)
  }
  # brms defines no residual of any type for a composition; a deviance
  # needs a saturated fit and an osa residual a scalar CDF, and a row
  # on the simplex has neither
  if (fam_is_simplex(fam)) simplex_residuals_refusal(fam)
  st <- fam_structure(fam)
  if (!is.null(st)) {
    # Both of these need a PER-ROW likelihood: one-step prediction needs
    # the taped density of one observation given the earlier ones, and
    # the unit deviance needs a row's likelihood to compare with its
    # saturated fit. A structured likelihood has neither.
    if (type == "osa") {
      structure_gate(st, "osa",
                     structure_generic(fam, "residuals(type = \"osa\")"))
    }
    if (type == "deviance") {
      structure_gate(st, "deviance",
                     structure_generic(fam,
                                       "residuals(type = \"deviance\")"))
    }
    if (type == "deviance" && !is.null(st[["loglik_row"]]) &&
        is.null(st[["fitted_mean"]])) {
      # only a structure that supplies the magnitude through loglik_row
      # is told the sign is missing; a rowwise family with neither falls
      # through to the rowwise path and its own refusal
      # the structured deviance path runs inside the fitted_mean branch
      # below, so without one the family fell through to the rowwise
      # path and was told it had no unit deviance, which is false: the
      # magnitude is in loglik_row(); only the sign is missing
      frm_stop("residuals(type = \"deviance\") needs the sign of each row's ",
               "departure from its conditional mean, and the '",
               fam[["family"]], "' family declares no fitted_mean(). The ",
               "magnitude is available from loglik_row(); the sign is not. ",
               "Declare fitted_mean() in frmtmb_structure() to enable it.",
               call. = FALSE,
               package = frm_family_package(fam))
    }
    fm <- st[["fitted_mean"]]
    if (!is.null(fm)) {
      blk <- frame_block_of(object$frame, rspec$resp_name)
      r <- object$frame[["y"]][[rspec$resp_name]] - fm(object, blk)
      if (type == "pearson") {
        fv <- st[["fitted_var"]]
        if (is.null(fv)) {
          frm_stop("residuals(type = \"pearson\") needs the conditional ",
                   "variance of each row given the whole response, and the ",
                   "'", fam[["family"]],
                   "' family declares no fitted_var(). Use ",
                   "type = \"response\"", call. = FALSE,
                   package = frm_family_package(fam))
        }
        r <- r / sqrt(fv(object, blk))
      }
      if (type == "deviance") {
        # sign from the conditional mean, magnitude from the family's
        # own per-row log-density. Reached only for a family that
        # declares supports$deviance, which the gate above has already
        # checked; what is checked here is that it can produce the two
        # halves of a unit deviance.
        # The FAMILY applies the row weights: the core passes them into
        # the slot and does not reapply them, which is the convention
        # the importance correction already uses on the same slot
        # (R/importance.R). Multiplying here as well made a family that
        # follows the documented instruction report deviance residuals
        # exactly sqrt(w) too large.
        r <- sign(r) * sqrt(structure_unit_deviance(object, rspec, st, blk))
      }
      # a masked (NA) response has no residual, and the placeholder
      # value standing in for it on the tape must never look like one
      if (!is.null(blk[["miss"]])) r[blk[["miss"]]] <- NA_real_
      return(napred(object, r))
    }
  }
  if (type == "osa") {
    if (isTRUE(object$quadrature)) {
      # oneStepPredict() integrates the random effects by TMB's Laplace
      # approximation of the fit's objective, and this objective has
      # integrated them already, inside the tape; TMB stopped on "Names
      # to be 'integrate'd must be among the random parameters"
      frm_stop("residuals(type = \"osa\") is not available for a fit with ",
               "quadrature = TRUE: its objective integrates the random ",
               "effects inside the tape, so it has no random effects left ",
               "for oneStepPredict() to integrate one row at a time. Refit ",
               "without quadrature for these residuals, or use ",
               "dharma_residuals()", call. = FALSE,
               class = "frmtmb_osa_quadrature")
    }
    if (!is.null(object$frame[["mi_map"]][[rspec$resp_name]])) {
      # the missing rows are latent parameters, not data the one-step
      # tape registers; it died inside TMB on "'observation.name' must
      # be in data component"
      frm_stop("residuals(type = \"osa\") is not available for a ",
               "response with mi(): its missing values are estimated as ",
               "parameters, so the tape has no observation vector to step ",
               "through. Use type = \"pearson\", which is NA at the ",
               "missing rows", call. = FALSE)
    }
    if (autocor_is_cond(object$frame[["autocor"]][[rspec$resp_name]])) {
      frm_stop("residuals(type = \"osa\") is not available for a fit with ",
               object$frame[["autocor"]][[rspec$resp_name]]$label,
               ": the mean of each row is a function of the earlier ",
               "responses, which the tape reads as data rather than as the ",
               "observations oneStepPredict() steps through. Under cov = ",
               "FALSE, type = \"pearson\" already standardizes each row by ",
               "its one-step mean, and dharma_residuals() simulates the ",
               "recursion", call. = FALSE)
    }
    if (!is.null(object$frame[["autocor"]][[rspec$resp_name]])) {
      # oneStepPredict needs the taped density of ONE observation given
      # the previous ones; under an R-side residual the tape holds a
      # joint density per group and never registers an observation
      # vector (no OBS() call), so there is nothing to step through
      frm_stop("residuals(type = \"osa\") is not available for a fit with a ",
               "residual correlation term (",
               object$frame[["autocor"]][[rspec$resp_name]]$label,
               "): the likelihood is a joint density per group, not a ",
               "product of per-observation terms. Use type = \"pearson\", ",
               "which divides by the marginal residual SD, or ",
               "dharma_residuals(), which uses simulate() and does draw ",
               "correlated residuals", call. = FALSE)
    }
    disc <- identical(fam[["type"]], "discrete")
    ordinal <- identical(fam[["type"]], "ordinal")
    av0 <- object$frame[["aterm_values"]][[rspec$resp_name]]
    tb <- trunc_bounds(av0, object$frame[["n_obs"]])
    cb <- osa_cens_domain(av0, object$frame[["y"]][[rspec$resp_name]], disc)
    # A core family with a CDF takes method "cdf": each row's one-step CDF
    # is read off the family's own tails, the response stays data, and a
    # discrete row is randomized over exactly its own mass. The other
    # routes read the density alone. Under "oneStepGeneric" TMB
    # integrated a spline through a profile of it: on a count that is the
    # mass function's continuous extension, NaN past a binomial's trials
    # and bernoulli residuals far off, and on a continuous family up to
    # whole units off, NaN on a few rows of inverse.gaussian() and
    # frechet(), and a crash on eight families whose density does not
    # take the osa object. gaussian() keeps
    # "fullGaussian", which is exact and also handles a correlated
    # response, unless it is truncated: oneStepGeneric there leaves each
    # later row's normalizer in the objective with its density switched
    # off, and with a group-level term its integral read NaN. A weighted
    # gaussian takes "cdf" as well, so that a weight is a frequency there
    # as on every other family and in brms; "fullGaussian" reads it as a
    # precision. An extension's family keeps its own route, because an
    # extension's `cdf` need not be a CDF of the response alone (the
    # Wiener first-passage families).
    # A censored response takes "cdf" too, its tails read on the window the
    # censoring leaves (osa_cdf_tails()): "oneStepGeneric" there stopped
    # on student() and asym_laplace(), whose densities do not take the osa
    # object
    wv <- av0[["weights"]]
    weighted <- !is.null(wv) && any(wv != 1)
    cdf_default <- !ordinal && osa_has_cdf(fam) &&
      identical(frm_family_package(fam), "frmtmb") &&
      (!identical(fam[["family"]], "gaussian") || !is.null(tb) ||
         !is.null(cb) || weighted)
    method <- osa_method %||%
      if (cdf_default) "cdf"
      else if (!is.null(tb) || !is.null(cb) || ordinal) "oneStepGeneric"
      else if (identical(fam[["family"]], "gaussian")) "fullGaussian"
      else "oneStepGeneric"
    if (fam[["family"]] %in% osa_point_mass_families &&
          !(disc && identical(method, "cdf"))) {
      frm_stop("residuals(type = \"osa\") is not available for family '",
               fam[["family"]], "'", if (disc) " with this osa_method",
               ": it puts a point mass on an exact response value, and ",
               "this one-step route reads the density alone, which cannot ",
               "see the mass.",
               if (disc) {
                 " The default osa_method = \"cdf\" reads the count as data"
               } else {
                 paste(" Use type = \"pearson\", or dharma_residuals(),",
                       "which uses simulate()")
               }, call. = FALSE)
    }
    if (!is.null(cb) && !method %in% c("oneStepGeneric", "cdf")) {
      # a censored row's contribution is a probability MASS, so its
      # observation drops out of the tape; every method that
      # differentiates the observation hits a singular system there
      frm_stop("residuals(type = \"osa\") on a cens() fit needs ",
               "osa_method = \"oneStepGeneric\" or \"cdf\"", call. = FALSE)
    }
    if (identical(method, "cdf") && (ordinal || !osa_has_cdf(fam))) {
      # RTMB's own route would look for a p-function named after the
      # density, which frmtmb's densities do not have
      frm_stop("residuals(type = \"osa\", osa_method = \"cdf\") needs the ",
               "family's CDF, and '", fam[["family"]], "' supplies none ",
               "(frmtmb_family(cdf_log =) or cdf =)", call. = FALSE,
               package = frm_family_package(fam))
    }
    args <- list(obj = object$obj, observation.name = ".frm_obs",
                 method = method, trace = FALSE, ...)
    # every method is told whether the response is discrete, so that TMB
    # refuses its gaussian methods on a count rather than reading the
    # count as a continuous value
    if (is.null(args[["discrete"]])) args$discrete <- disc || ordinal
    if (method == "oneStepGeneric") {
      if (ordinal) {
        # the taped lpdf is a proper pmf on 1..K once the category is
        # selected arithmetically (see ord_cat_sel)
        if (is.null(args[["discreteSupport"]])) {
          args$discreteSupport <- seq_len(ordinal_ncat(object))
        }
      }
      lo <- -Inf
      hi <- Inf
      if (!is.null(tb)) {
        # The taped density integrates to 1 only over [lb, ub], so the
        # conditional CDF must be built on that domain: over the whole
        # line it sums to 1/P(lb <= Y <= ub) and the residuals come out
        # shrunk. TMB needs one domain for every row.
        lo <- unique(tb$lb)
        hi <- unique(tb$ub)
        if (length(lo) > 1L || length(hi) > 1L) {
          frm_stop("residuals(type = \"osa\") needs trunc() bounds that are ",
                   "the same for every observation; got row-varying bounds",
                   if (osa_has_cdf(fam)) {
                     ". osa_method = \"cdf\" takes them"
                   }, call. = FALSE)
        }
      }
      if (!is.null(cb)) {
        # An uncensored row is only observed because it fell inside the
        # censoring window, so its PIT is F(y) / P(window) - the same
        # renormalization trunc() needs, on the window's domain. A count
        # left-censored at lo is Y <= lo, so the uncensored ones start
        # at lo + 1.
        lo <- max(lo, cb$lo + disc)
        hi <- min(hi, cb$hi)
        args$subset <- cb$subset
        args$conditional <- cb$conditional
      }
      if (!is.null(tb) || !is.null(cb)) {
        if (is.null(args[["range"]])) args$range <- c(lo, hi)
        if (args$discrete) {
          if (is.null(args[["discreteSupport"]]) && is.finite(hi)) {
            args$discreteSupport <- seq(lo, hi)
          }
        } else if (is.null(args[["splineApprox"]])) {
          # the spline approximation of the transformed density loses
          # about six digits on a bounded domain; exact quadrature
          # reproduces the analytic PIT
          args$splineApprox <- FALSE
        }
      }
      if (args$discrete && is.null(args[["discreteSupport"]])) {
        # without a support TMB integrates a spline through the profile
        # of the mass function's continuous extension, which is NaN past
        # a binomial's trials and approximate on every count
        frm_stop("residuals(type = \"osa\", osa_method = ",
                 "\"oneStepGeneric\") on a discrete response sums the mass ",
                 "over `discreteSupport`, and none is known for this fit. ",
                 "Pass discreteSupport = 0:K with K past the largest count ",
                 "the model gives weight to",
                 if (osa_has_cdf(fam)) {
                   ", or use osa_method = \"cdf\", which needs none"
                 }, call. = FALSE)
      }
    }
    if (identical(method, "cdf") && !is.null(cb)) {
      args$subset <- cb$subset
      args$conditional <- cb$conditional
    }
    seed <- if ("seed" %in% names(args)) args[["seed"]] else 123
    rs0 <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    blocks <- if (identical(method, "cdf")) {
      osa_cdf_blocks(object$frame[["n_obs"]], args, cb)
    }
    one_step <- function() {
      if (is.null(blocks)) return(do.call(RTMB::oneStepPredict, args))
      # every block draws its uniforms afresh; the residuals below take
      # theirs from one draw over all rows (osa_uniforms()). The rows
      # before a block are conditioned on, and so is every censored row,
      # as the one call over the uncensored rows conditions on them
      do.call(rbind, lapply(blocks, function(ix) {
        a <- args
        a$subset <- ix
        before <- seq_len(ix[1] - 1L)
        cond <- sort(unique(c(cb$conditional, before)))
        a$conditional <- if (length(cond)) cond
        op <- options(frmtmb.osa_tail_rows = ix)
        on.exit(options(op))
        do.call(RTMB::oneStepPredict, a)
      }))
    }
    # on the rows of weight between 0 and 1, which are set NA below, TMB's
    # own qnorm(Fx - U px) reads px above Fx and warns "NaNs produced"
    fractional <- !is.null(wv) && any(wv > 0 & wv < 1)
    one_step_quiet <- function() {
      if (!fractional) return(one_step())
      withCallingHandlers(one_step(), warning = function(w) {
        if (identical(conditionMessage(w), "NaNs produced")) {
          invokeRestart("muffleWarning")
        }
      })
    }
    osa <- tryCatch(one_step_quiet(), error = function(e) {
      # without a CDF the density itself is handed the osa observation
      # object, and a density that does arithmetic RTMB has no method for
      # on it fails deep inside the tape with a message about S4 types
      frm_stop("residuals(type = \"osa\", osa_method = \"", method, "\") ",
               "failed in oneStepPredict(): ",
               sub("[.]$", "", conditionMessage(e)),
               if (!osa_has_cdf(fam)) {
                 paste0(". The '", fam[["family"]], "' family supplies no ",
                        "CDF, so this route hands its density the ",
                        "observation as an `osa` object; a family that ",
                        "declares frmtmb_family(cdf_log =) takes ",
                        "osa_method = \"cdf\" instead")
               }, call. = FALSE)
    })
    r <- osa$residual
    if (identical(method, "cdf") &&
          all(c("nll", "nlcdf.lower", "nlcdf.upper") %in% names(osa))) {
      U <- if (isTRUE(args$discrete)) {
        osa_uniforms(nrow(osa), seed, rs0)
      } else 0
      if (!is.null(U)) r <- osa_tail_residual(osa, U)
    }
    if (!is.null(cb)) {
      # censored rows carry no residual of their own; they enter only as
      # the conditioning event
      full <- rep(NA_real_, object$frame[["n_obs"]])
      full[cb$subset] <- r
      r <- full
    }
    # A row of weight 0 is no part of the fitted likelihood, so it has no
    # fitted distribution to be read against. Below a weight of 1, TMB's
    # row mass comes from the density term w ll, so it is the mean of
    # p^w, not of p, and a count's randomization over it would be wrong:
    # NA. The tails carry no copy of the density there, so they are the
    # CDF of a fresh copy of the row given the rows before it, and a
    # continuous response's residual on the "cdf" route, which reads the
    # tails alone, is that copy's
    fresh <- identical(method, "cdf") && !disc && !ordinal
    if (!is.null(wv) && length(wv) == length(r)) {
      r[wv <= 0 | (wv < 1 & !fresh)] <- NA_real_
      frac <- if (fresh) 0L else sum(wv > 0 & wv < 1)
      if (frac) {
        frm_warning(frac, " rows have a weight between 0 and 1, and their ",
                    "one-step-ahead residuals are NA: the residual of a ",
                    "row of weight w is that of the last of w copies of it",
                    call. = FALSE, class = "frmtmb_osa_weight")
      }
    }
    bad <- sum(!is.finite(r) & !is.na(r) | is.nan(r))
    if (bad) {
      # oneStepPredict() returns NaN for a row whose one-step CDF it could
      # not form and says nothing; a residual plot drops such rows
      # silently
      frm_warning(bad, " of ", length(r), " one-step-ahead residuals are ",
                  "not finite: oneStepPredict(method = \"", method, "\") ",
                  "could not form the one-step CDF on those rows",
                  if (!identical(method, "cdf") && osa_has_cdf(fam) &&
                        is.null(cb)) {
                    ". osa_method = \"cdf\" reads it from the family's CDF"
                  }, call. = FALSE, class = "frmtmb_osa_nonfinite")
    }
    return(napred(object, r))
  }
  if (identical(fam[["type"]], "ordinal") &&
      type %in% c("response", "pearson")) {
    # scored by the category codes the likelihood itself uses; see
    # ord_cat_moments()
    mom <- ord_cat_moments(object, rspec)
    r <- frame_observed_y(object, rspec$resp_name) - mom$mean
    if (type == "pearson") r <- r / sqrt(mom$var)
    return(napred(object, r))
  }
  # under cov = FALSE the residual is against brms's one-step mean, and
  # under a lag SAR term against (I - rho W)^-1 mu. Under ar(), ma() or
  # arma() with cov = TRUE, sigma is the innovation sd, and a residual is
  # scaled by the marginal sd of its row; "response" reads the mean
  # alone, so a fit saved with the old sigma still answers it
  dp <- autocor_mean_dpars(object, rspec$resp_name,
                           eval_dpars(object)[[rspec$resp_name]])
  if (type != "response") {
    dp <- autocor_marg_dpars(object, rspec$resp_name, dp)
  }
  av <- object$frame[["aterm_values"]][[rspec$resp_name]]
  # NA at a missing mi() row, where the frame holds a placeholder
  yv <- frame_observed_y(object, rspec$resp_name)
  if (type == "deviance") {
    return(napred(object, deviance_residuals(fam, yv, dp, av,
                                             object$frame[["n_obs"]])))
  }
  # on a truncated response the residual is against the truncated mean,
  # which is what the data were actually drawn from
  mu <- response_mean(fam, dp, av)
  r <- yv - mu
  if (type == "pearson") {
    if (is.null(fam[["post"]]$var_fn)) {
      frm_stop("Family '", fam[["family"]], "' has no variance function; ",
               "pearson residuals are unavailable", call. = FALSE,
               package = frm_family_package(fam))
    }
    # the scale stays the untruncated family variance; only the centering
    # is truncation-aware, so pearson residuals on a truncated model are
    # slightly conservative
    v <- fam[["post"]]$var_fn(dp, av)
    ac <- object$frame[["autocor"]][[rspec$resp_name]]
    if (autocor_is_seam(ac)) {
      # a registry term's marginal variance is sigma^2 times the
      # diagonal of its covariance over sigma^2, which is not one for
      # sar() or an fcor() covariance, so pearson stays y - E[y] over
      # the marginal sd, as brms's (y - mean(yrep)) / sd(yrep) is
      v <- v * autocor_seam_marginal(ac, autocor_seam_theta(object, ac))
    }
    r <- r / sqrt(v)
  }
  napred(object, r)
}

#' One draw of the full b vector from its estimated distribution
#' `N(0, Sigma)`, or the multivariate t with scale `Sigma` on a
#' `gr(dist = "student")` block.
#'
#' @noRd
draw_b <- function(fit) {
  th <- fit$estimates[["theta"]]
  b <- numeric(length(fit$estimates[["b"]] %||% numeric(0)))
  # one mixing draw per level for each set of Student-t blocks that
  # share a latent scale (student_share_sets()), taken at its first
  # block and read by the others
  t_mix <- list()
  for (bk in fit$frame[["re_blocks"]]) {
    if (bk[["covstruct"]] %in% c("rr", "gp")) {
      # standard-normal factors; eval_dpars expands them via loadings or
      # the kernel's factor
      b[bk[["b_idx"]]] <- stats::rnorm(length(bk[["b_idx"]]))
      next
    }
    # a structure whose levels are correlated draws its whole block
    # itself: gr(cov =) and gr(prec =) through the Kronecker covariance
    # or precision, car() from its dense field covariance, spde() from
    # its sparse precision
    dr <- cs_entry(bk[["covstruct"]])[["draw"]]
    if (!is.null(dr)) {
      b[bk[["b_idx"]]] <- dr(th[bk[["theta_idx"]]], bk)
      next
    }
    V <- cs_entry(bk[["covstruct"]])$vcov(th[bk[["theta_idx"]]], bk)
    L <- chol(V)
    U <- matrix(stats::rnorm(bk[["n_levels"]] * bk[["dim"]]),
      bk[["n_levels"]]) %*% L
    if (is_student_block(bk)) {
      # V is the SCALE matrix, and the mixing variable is per LEVEL -
      # shared across that level's coefficients, which is what makes the
      # draw a multivariate t rather than d independent ones
      nu <- bk[["dist_nu"]]
      sh <- bk[["t_share"]]
      if (is.null(sh)) {
        U <- U * sqrt(nu / stats::rchisq(bk[["n_levels"]], df = nu))
      } else {
        # one draw per level of the factor, over the union of the set's
        # levels, read at this block's own levels
        key <- paste(sh, collapse = ",")
        if (is.null(t_mix[[key]])) {
          t_mix[[key]] <- sqrt(nu / stats::rchisq(bk[["t_n"]], df = nu))
        }
        U <- U * t_mix[[key]][bk[["t_level"]]]
      }
    }
    b[bk[["b_idx"]]] <- as.vector(t(U))   # level-major
  }
  b
}

#' The observation window the censoring mechanism imposes: the censoring
#' point is the response value on a censored row, and it must be the
#' same for every censored row on a side (type-I censoring). With
#' row-varying censoring times the point is unknown on the rows that
#' were NOT censored (the data only say it was never reached), so the
#' mechanism cannot be applied to their draws at all.
#'
#' @noRd
cens_window <- function(av, yobs) {
  cen <- av[["cens"]]
  if (any(cen == 2)) {
    frm_stop("simulate(censored = TRUE) is defined for left- and ",
             "right-censored rows; an interval-censored observation is an ",
             "interval, not a value", call. = FALSE)
  }
  point <- function(idx, side) {
    p <- unique(yobs[idx])
    if (length(p) > 1L) {
      frm_stop("simulate(censored = TRUE) needs one ", side,
               "-censoring point shared by every censored row (type-I ",
               "censoring); got ", length(p), " distinct points. With ",
               "row-varying censoring times an uncensored row's censoring ",
               "point is unknown, so the mechanism cannot be applied to ",
               "its draws", call. = FALSE)
    }
    p
  }
  i_r <- which(cen == 1)
  i_l <- which(cen == -1)
  list(lo = if (length(i_l)) point(i_l, "left") else -Inf,
       hi = if (length(i_r)) point(i_r, "right") else Inf)
}

#' Apply the censoring mechanism to one draw of the latent response:
#' every draw outside the observation window is recorded at the window's
#' edge, exactly as the observed data were.
#'
#' @noRd
apply_censoring <- function(y, win) {
  pmin(pmax(y, win$lo), win$hi)
}

#' Simulate responses from a frmtmb fit
#'
#' A `trunc()`ed response simulates by rejection within its bounds, and a
#' row whose window keeps too little of its mass for rejection to fill
#' it in 20 passes by inverting the family's CDF, so
#' every draw lies in `[lb, ub]` and posterior-predictive checks
#' ([dharma_residuals()], `pp_check()`) see the same support the
#' likelihood was normalized on.
#'
#' @section Structured draws:
#' Most families draw each row on its own. Some cannot, and those go
#' through one implementation that [simulate()], `posterior_predict()`
#' and [frm_simulate()] all reach (see `sim_ctx` in
#' [frmtmb_family()]):
#' - a `mixture(groups = ~g)` draw takes one class per GROUP and then
#'   simulates each row from its group's component;
#' - a multivariate normal mixture (frmtmb.latent's `mixture_mvn()`)
#'   takes a class per row and then a multivariate normal with that
#'   class's own covariance;
#' - a residual correlation term (`ar()`, `ma()`, `cosy()`, ...) is one
#'   multivariate residual draw per group added to the mean predictor,
#'   so the draws carry the fitted autocorrelation;
#' - a family from an extension package draws through whatever its
#'   structure declares, by the same route.
#'
#' A structured draw covers whole sequences or groups, so `trunc()`
#' rejection cannot resample single rows within it (every structured
#' model refuses `trunc()` when the frame is assembled). At `newdata` a
#' structured FAMILY is refused, because its structure indexes the rows
#' the model was fitted on: `mixture(groups = )`, a hidden Markov
#' family, a learning family, and a multivariate normal mixture, which
#' `predict(newdata = )` refuses as well. A residual correlation term
#' is rebuilt on the new rows instead: rows that share a group are
#' drawn jointly, and a time the fit never saw is refused. A lag is
#' counted in the FITTED time levels, as the likelihood counts it, so
#' rows at times 2 and 4 are two levels apart even with nothing at
#' time 3 in newdata. brms counts a lag by a row's position among its
#' group's newdata rows instead, which makes the correlation of two
#' rows depend on which other rows newdata holds; frmtmb departs from
#' it on purpose.
#'
#' @section Group-level terms:
#' `re_formula` chooses which group-level terms the draws condition on,
#' read as [predict.frmtmb_fit()] reads it: `NULL` keeps every term,
#' `NA`, `~0` and `~1` keep none, and a one-sided formula keeps the terms
#' it names (a term the fit does not have is an error). A term that is
#' kept enters at its estimated effects. A term that is not kept is
#' REDRAWN from its estimated distribution in every replicate, which is
#' lme4's unconditional simulation. That is where `simulate()` and
#' `predict()` differ: a prediction is for an average group, so a
#' dropped term contributes nothing there, and a simulated response
#' needs a group, so here it gets a new one. When a formula keeps some
#' columns of a term and drops others, as `~ (1 | g)` does on a
#' `(1 + x | g)` fit, the dropped columns are drawn given the kept ones
#' at their estimates.
#'
#' A SMOOTH is never redrawn, `gp()` and `hsgp()` curves included and a
#' smooth indexed by a grouping factor included (`s(g, bs = "re")`,
#' `s(x, g, bs = "fs")`, a `t2()` with an `re` margin). Its coefficients
#' are penalized coefficients of a term of the formula, not group
#' effects, and `re_formula = NA` keeps every smooth as brms does, so
#' the draws at `NA` are the conditional draws on a fit whose only
#' group-indexed content is a smooth. [frm_bootstrap()] reads
#' `re_formula` the same way.
#'
#' @section New data:
#' With `newdata` the draws are for its rows. The response column is
#' not needed. At a grouping level the fit saw, a kept term enters at
#' that level's estimate, and a redrawn term shares one draw across the
#' rows of the level, so newdata must carry the grouping column. A level
#' the fit never saw is an error unless `allow_new_levels = TRUE`, which
#' draws its effect from the term's estimated distribution, as
#' `predict()` does. Under `re_formula = NA` (or `~0`, `~1`) every
#' group-level term is redrawn anyway, so an unseen level of one is one
#' more fresh level and needs nothing. A SMOOTH indexed by a grouping
#' factor is not redrawn and not dropped, so it is the exception at every
#' `re_formula`: newdata must carry its grouping column, and an unseen
#' level is refused unless `allow_new_levels = TRUE`, which gives it the
#' population curve for an `fs` basis and is refused for an `re` basis or
#' margin, exactly as in `predict()`.
#'
#' @section Censored responses:
#' On a `cens()` fit the default draws the LATENT, uncensored response:
#' the model describes the latent distribution, and censoring is a
#' property of the observation process, not of the response. This
#' matches brms, whose `posterior_predict()` also ignores `cens()` (and
#' whose `pp_check()` therefore drops the censored rows). The draws are
#' then not comparable with the observed values on censored rows, which
#' is why `residuals(type = "osa")` refuses or skips them and
#' `dharma_residuals()` scores each one on the event it observes.
#'
#' `censored = TRUE` applies the fitted censoring mechanism to each
#' draw instead, so the draws are directly comparable with the observed
#' data: every draw is recorded at the edge of the observation window
#' it falls outside, capped above by the right-censoring point and
#' below by the left-censoring point. Those points are the response
#' values of the censored rows, and they must be the same for every
#' censored row on a side (type-I censoring): with row-varying
#' censoring times an uncensored row's censoring point is unknown, so
#' the mechanism cannot be applied to its draws and the call is
#' refused. Interval censoring has no single-value representation and
#' is refused too. At `newdata` the same fitted window applies.
#'
#' @param object A `frmtmb_fit`.
#' @param nsim Number of simulated response vectors.
#' @param seed Optional RNG seed. Follows the [stats::simulate()]
#'   contract: the global RNG state is restored afterwards, and the
#'   seed used is attached as the `"seed"` attribute.
#' @param re_formula Which group-level terms the draws condition on:
#'   `NULL` (default) all of them, `NA` (or `~0`, `~1`) none, and a
#'   one-sided formula the terms it names. A term not kept is redrawn
#'   from its estimated distribution in each replicate (see Group-level
#'   terms).
#' @param censored Apply the fitted `cens()` mechanism to the draws
#'   (see Censored responses). Ignored without `cens()`.
#' @param newdata Optional data frame to simulate the responses of,
#'   instead of the fitted rows (see New data).
#' @param allow_new_levels With `newdata`: draw the effect of a grouping
#'   level the fit never saw from its term's estimated distribution,
#'   rather than refuse it. brms's spelling.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A data frame with `nsim` columns and a `"seed"` attribute,
#'   with one row per fitted row, or per row of `newdata`.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rpois(100, exp(0.3 + 0.4 * dd$x + rnorm(10, 0, 0.6)[dd$g]))
#' fit <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dd)
#'
#' # one column per draw; the seed used is attached
#' sims <- simulate(fit, nsim = 5, seed = 42)
#' str(sims)
#' attr(sims, "seed")
#'
#' # re_formula = NA redraws the group effects, which is the right choice
#' # for a parametric bootstrap over new groups
#' sims_m <- simulate(fit, nsim = 5, re_formula = NA, seed = 42)
#' apply(sims_m, 2, var) > apply(sims, 2, var)
#'
#' # draws for rows the fit never saw, at a known group and a new one
#' nd <- data.frame(x = c(-1, 1), g = factor(c("3", "new")))
#' simulate(fit, nsim = 3, seed = 1, newdata = nd, allow_new_levels = TRUE)
#'
#' # a posterior-predictive check by hand: does the fit reproduce the
#' # share of zeros in the data?
#' mean(dd$y == 0)
#' colMeans(simulate(fit, nsim = 20, seed = 1) == 0)
#' @export
simulate.frmtmb_fit <- function(object, nsim = 1, seed = NULL,
                                re_formula = NULL, censored = FALSE,
                                newdata = NULL, allow_new_levels = FALSE,
                                ...) {
  require_structure_packages(object)
  frm_check_dots(...)
  sim_fit_draws(object, nsim, seed, re_formula, censored, newdata,
                allow_new_levels)
}

#' The body of `simulate.frmtmb_fit()`, with two settings the public
#' method does not offer: `re_plan`, a `sim_re_plan()` list that says
#' which blocks each draw redraws, for a caller whose set of held terms
#' no `re_formula` spells (`conditional_effects()`'s bootstrap); and
#' `resp`, one response of a multivariate fit, whose MARGINAL draws
#' `pp_check(resp = )` compares with that response's data. The group
#' effects are drawn for the whole model, so a block two responses
#' share is one draw; a residual correlation between the responses is
#' not drawn, and the marginal of one response does not depend on it.
#'
#' @noRd
sim_fit_draws <- function(object, nsim = 1, seed = NULL, re_formula = NULL,
                          censored = FALSE, newdata = NULL,
                          allow_new_levels = FALSE, re_plan = NULL,
                          resp = NULL) {
  # nsim reaches vapply()/replicate() as a length, where a length-2 or
  # character value reports "invalid 'length' argument" and names
  # neither simulate() nor nsim
  check_count(nsim, "nsim", min = 1L)
  check_flag(censored, "censored")
  check_flag(allow_new_levels, "allow_new_levels")
  # a value that is neither NULL, NA nor a formula used to read as
  # "condition on everything" with nothing said
  check_re_form(re_formula)
  if (!is.null(newdata) && !is.data.frame(newdata)) {
    frm_stop("simulate(): `newdata` must be a data frame, or NULL to ",
             "simulate the fitted rows, not ", arg_desc(newdata),
             call. = FALSE)
  }
  # the stats::simulate seed contract (as in simulate.lm)
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    rng_state <- get(".Random.seed", envir = globalenv())
  } else {
    saved_seed <- get(".Random.seed", envir = globalenv())
    set.seed(seed)
    rng_state <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", saved_seed, envir = globalenv()),
            add = TRUE)
  }
  rspec <- if (is.null(resp)) {
    single_response(object, "simulate()")
  } else {
    object$spec$responses[[resp]]
  }
  fam <- rspec$family
  # the draw itself is the structure's own sim_ctx; what is decided here
  # is only what these two options would MEAN for a whole-block draw
  st <- fam_structure(fam)
  if (!is.null(st)) {
    if (!is.null(re_formula)) {
      structure_gate(st, "re_form",
                     structure_generic(fam, "simulate(re_formula =)"),
                     context = "simulate")
    }
    if (isTRUE(censored)) {
      structure_gate(st, "cens_trunc",
                     structure_generic(fam, "simulate(censored = TRUE)"),
                     context = "simulate")
    }
  }
  if (!sim_can(fam)) {
    frm_stop("simulate(): family '", fam[["family"]], "' has no simulator yet",
             sim_note(fam), call. = FALSE,
             package = frm_family_package(fam))
  }
  plan <- re_plan %||% sim_re_plan(object, re_formula)
  av <- object$frame[["aterm_values"]][[rspec$resp_name]]
  cwin <- NULL
  if (isTRUE(censored)) {
    if (is.null(av[["cens"]])) {
      frm_stop("simulate(censored = TRUE) needs a cens() response",
               call. = FALSE)
    }
    cwin <- cens_window(av, object$frame[["y"]][[rspec$resp_name]])
  }
  if (!is.null(newdata)) {
    sim_newdata_refuse_structure(fam)
    sim_newdata_group_cols(object, rspec, newdata, plan, allow_new_levels)
    n <- nrow(newdata)
    # the terms the family reads (trials, se, the trunc bounds) have to
    # follow the new rows; cens() does not, the draw is the latent one
    av_nd <- if (length(rspec$aterms)) {
      aterms_for_newdata(rspec, newdata)
    } else {
      list()
    }
    # every term redrawn: an unseen level is one more fresh level
    nl_ok <- allow_new_levels || isTRUE(plan$every)
    dz <- sim_newdata_design(object, rspec, newdata, nl_ok)
    # a row whose parameters are not finite at the estimates (a missing
    # covariate) draws NA, as predict() gives it, rather than NaN and a
    # warning from the family's random number generator
    ok0 <- dpv_row_finite(sim_newdata_dpars(object, rspec, newdata, nl_ok,
                                            dz))
    if (!all(ok0)) sim_newdata_warn_rows(which(!ok0))
    ac <- object$frame[["autocor"]][[rspec$resp_name]]
    ac_nd <- if (!is.null(ac)) {
      autocor_for_newdata(object, ac, rspec,
                          newdata[ok0, , drop = FALSE])
    }
    nls <- predict_new_level_spec(object, rspec, newdata, NULL, nl_ok)
    n_lost <- 0L
  } else {
    # the rows the model is fitted on; nobs() counts the data's rows,
    # which a univariate subset() cuts. One response of a multivariate
    # fit is drawn on its own rows, which its subset() can make fewer
    n <- if (is.null(resp)) {
      object$frame[["n_obs"]]
    } else {
      NROW(object$frame[["y"]][[resp]])
    }
  }
  out <- vector("list", nsim)
  for (s in seq_len(nsim)) {
    b_use <- sim_draw_b(object, plan)
    # conditional_effects(band = "boot") reads a replicate's true effects
    rec <- plan[["record"]]
    if (!is.null(rec)) rec$b[[s]] <- b_use[rec$idx]
    if (is.null(newdata)) {
      dp <- with_cs_offsets(object, rspec, eval_dpars(object, b = b_use))
      dp <- dp[[rspec$resp_name]]
      if (rspec$resp_name %in% arma_cond_resp(object) &&
            is.null(object$frame[["autocor"]][[rspec$resp_name]])) {
        # a latent term's post-link part reads the replicate's own latents
        fb <- object
        fb$estimates[["b"]] <- b_use
        dp <- autocor_cond_dpars(fb, rspec$resp_name, dp)
      }
      # a Student-t rescor model keeps its one nu on one response, and
      # the marginal of any of them is a t with that nu
      if (!is.null(resp)) dp <- with_shared_nu(object, resp, dp)
      ctx <- sim_context(object, rspec, dp, aterms = av, n = n,
                         extra = fit_extras(object, rspec$resp_name))
      out[[s]] <- sim_draw(ctx)
    } else {
      fb <- object
      fb$estimates[["b"]] <- b_use
      # a new row's me() value is measurement noise in the grid, drawn per
      # replicate (me_newdata_value())
      fb[["me_draw"]] <- new.env(parent = emptyenv())
      dp <- sim_newdata_dpars(fb, rspec, newdata, nl_ok, dz,
                              predict_new_level_draw(fb, nls))
      if (!is.null(resp)) dp <- with_shared_nu(fb, resp, dp)
      ok <- ok0 & dpv_row_finite(dp)
      if (all(ok)) {
        ctx <- sim_context(fb, rspec, dp, aterms = av_nd, n = n,
                           extra = fit_extras(fb, rspec$resp_name))
        ctx[["autocor"]] <- ac_nd
        out[[s]] <- sim_draw(ctx)
      } else {
        n_lost <- n_lost + sum(ok0 & !ok)
        out[[s]] <- sim_newdata_draw_rows(fb, rspec, dp, av_nd, ac_nd, ok,
                                          ok0)
      }
    }
    if (!is.null(cwin)) out[[s]] <- apply_censoring(out[[s]], cwin)
  }
  if (!is.null(newdata) && n_lost > 0L) sim_newdata_warn_draws(n_lost, nsim)
  names(out) <- paste0("sim_", seq_len(nsim))
  out <- lapply(out, function(v) {
    sim_restore_type(object, rspec, v, pad = is.null(newdata))
  })
  out <- sim_as_data_frame(out)
  attr(out, "seed") <- rng_state
  out
}

#' @rdname frmtmb-extension-api
#' @export
fit_extras <- function(fit, resp = NULL) {
  nms <- fit$frame[["extra_names"]] %||% character(0)
  if (!length(nms)) return(NULL)
  resp_extras(fit$frame, fit$estimates[nms], resp)
}

#' One response's view of the extra parameters.
#'
#' A multivariate frame holds every response's family extras in one
#' parameter list, each block under a name that carries its response
#' (`mv_extra_name()`). A density reads its own block under the names
#' its family's `extra_pars` declared, so this adds that block back
#' under those names. A univariate frame has no map and the list passes
#' through unchanged, which is also what `resp = NULL` gets.
#'
#' @noRd
resp_extras <- function(frame, ex, resp) {
  if (is.null(ex)) return(NULL)
  map <- if (!is.null(resp)) frame[["extra_map"]][[resp]]
  for (nm in names(map)) ex[[nm]] <- ex[[map[[nm]]]]
  ex
}

#' The template names of every OTHER response's family extras, which a
#' per-response computation leaves alone.
#'
#' @noRd
other_resp_extras <- function(frame, resp) {
  map <- frame[["extra_map"]]
  unlist(map[setdiff(names(map), resp)], use.names = FALSE) %||% character(0)
}

#' The template name of one response's family extra in a multivariate
#' frame.
#'
#' @noRd
mv_extra_name <- function(resp, nm) paste0(resp, "_", nm)

#' The template name a family extra of `resp` is stored under: the
#' family's own name in a univariate frame, the namespaced one in a
#' multivariate frame.
#'
#' @noRd
extra_tpl_name <- function(frame, resp, nm) {
  map <- if (!is.null(resp)) frame[["extra_map"]][[resp]]
  if (!is.null(map) && nm %in% names(map)) map[[nm]] else nm
}

#' Which families may carry extra parameters inside a multivariate
#' model.
#'
#' An ordinal family's extras are its thresholds, a block that belongs
#' to one response and that every post-fit path reads through the
#' response (`fit_extras(fit, resp)`), so they are namespaced by the
#' response and supported. So are a `logistic_normal()` response's
#' correlations, which every post-fit path reads through
#' `lncor_blocks()`, one block per response. Any other family's extras
#' are refused by name: the Cox baseline and the class covariances of
#' a multivariate normal mixture are read by post-fit methods that have
#' not been checked with a response in hand, and a family from another
#' package has declared nothing about them.
#'
#' @noRd
check_mv_extra_family <- function(fam) {
  if (identical(fam[["type"]], "ordinal")) return(invisible(NULL))
  if (identical(fam[["simplex"]][["kind"]], "logistic_normal")) {
    return(invisible(NULL))
  }
  frm_stop("Families with extra parameters ('", fam[["family"]],
           "') are not supported in multivariate fits yet. The ordinal ",
           "families (cumulative, sratio, cratio, acat) and ",
           "logistic_normal() are, because their extra parameters are a ",
           "block of one response; this family's extra parameters are ",
           "read by post-fit methods that have not been checked inside a ",
           "multivariate model. Fit this response in a model of its own",
           call. = FALSE, package = frm_family_package(fam))
}

#' @rdname frmtmb-extension-api
#' @export
dpar_linpred <- function(frame, params, resp, dpar) {
  lp <- frame[["linpreds"]][[linpred_key(resp, dpar)]]
  if (is.null(lp) || !ncol(lp[["X"]])) return(NULL)
  eta <- drop(as.matrix(lp[["X"]] %*% params[[lp[["par"]]]][lp[["idx"]]]))
  if (!is.null(lp[["offset"]])) eta <- eta + lp[["offset"]]
  eta
}

#' `cs(x)` contributes an `n x (K-1)` matrix of threshold-specific
#' offsets. The objective builds it on the tape; `eval_dpars()` has no
#' reason to, so add it here for the ordinal simulators that consume it.
#'
#' @noRd
with_cs_offsets <- function(fit, rspec, dpv) {
  for (lp in fit$frame[["linpreds"]]) {
    if (!length(lp[["cs"]] %||% list())) next
    CS <- 0
    for (ct in lp[["cs"]]) {
      CS <- CS + outer(ct$vals, fit$estimates[[ct$par]])
    }
    dpv[[lp[["resp"]]]][[cs_slot(lp[["dpar"]])]] <- CS
  }
  for (r in names(dpv)) dpv[[r]] <- cs_groups_join(fit, r, dpv[[r]])
  dpv
}

#' `simulate()` hands draws back in the response's own type: an ordered
#' factor for an ordinal fit (the 1..K codes mean nothing without the
#' levels) and a matrix for a matrix response. `na.exclude` fits pad back
#' to the original row count, the same contract `fitted()` and
#' `residuals()` keep; draws at `newdata` (`pad = FALSE`) are already one
#' per new row. `[glmmTMB test-simulate.R; lme4#737]`
#'
#' @noRd
sim_restore_type <- function(fit, rspec, v, pad = TRUE) {
  lv <- fit$frame[["y_levels"]][[rspec$resp_name]]
  if (!is.null(lv)) {
    # a categorical response's levels are nominal: ordering the draws
    # would claim an order the model never used
    # a hurdle family's code 0 is its first level
    v <- factor(lv[v + 1L - ord_code0(rspec$family)], levels = lv,
                ordered = !identical(rspec$family[["type"]], "categorical"))
  } else if (is.matrix(v)) {
    yv <- fit$frame[["y"]][[rspec$resp_name]]
    if (is.matrix(yv) && !is.null(colnames(yv))) colnames(v) <- colnames(yv)
  }
  if (pad) napred(fit, v) else v
}

#' A matrix response needs a data frame whose COLUMNS are matrices (the
#' lme4 convention); the default `as.data.frame()` would flatten each draw
#' into one column per category.
#'
#' @noRd
sim_as_data_frame <- function(out) {
  if (!is.matrix(out[[1L]])) return(as.data.frame(out))
  df <- data.frame(row.names = seq_len(nrow(out[[1L]])))
  for (nm in names(out)) df[[nm]] <- out[[nm]]
  df
}

#' Drop the rows `napredict()` padded back in, for the internal consumers
#' that work in fitted-row space (bootstrap refits, DHARMa, `pp_check`).
#'
#' @noRd
na_unpad <- function(fit, x) {
  na <- fit$frame[["na_action"]]
  if (is.null(na) || !inherits(na, "exclude")) return(x)
  idx <- unclass(na)
  if (is.matrix(x) || is.data.frame(x)) x[-idx, , drop = FALSE] else x[-idx]
}

#' The joint covariance of the fixed and random coefficients
#'
#' The covariance of everything the fit estimates, `beta`, `betad`,
#' `theta` and the random-effect coefficients `b` together, in one
#' matrix. It is what a delta method over a fitted CURVE needs and what
#' [vcov()] cannot return: a penalized smooth's wiggly part is a
#' random-effect block even when the smooth is a population term, so a
#' covariance that stops at the fixed effects covers none of it.
#'
#' `vcov(full = TRUE)` returns the OUTER parameter vector's covariance
#' and its row names are documented to be exactly [confint()]'s, so `b`
#' is not in it and cannot be added. `frm_lp_basis()` is the accessor
#' for a design at `newdata`; this is the accessor for the covariance
#' those coefficients have.
#'
#' The result is memoized on the fit, so the joint-precision solve is
#' paid once however many curves are drawn from it. It is also the ONLY
#' route to the covariance of an AUTOSCALED fit
#' (`frmtmb_control(autoscale = TRUE)`): a fresh
#' `RTMB::sdreport(getJointPrecision = TRUE)` goes round the
#' reparameterization and returns a covariance built on the unscaled
#' Hessian, which is a different matrix and is not marked as one.
#'
#' @param object A fitted `frmtmb_fit`.
#' @return A list with
#' \describe{
#'   \item{`V`}{the `p x p` joint covariance.}
#'   \item{`names`}{length `p`; the PARAMETER COMPONENT each row belongs
#'     to (`"beta"`, `"betad"`, `"b"`, `"theta"`, ...), which is what
#'     [frm_lp_basis()]`$coef_pos` indexes.}
#'   \item{`labels`}{length `p`; one label per row,
#'     `beta.<coefficient>` for a fixed effect and `b.<block>.<level>`
#'     for a random one.}
#'   \item{`lost_pos`}{the rows of `V` that belong to a parameter whose
#'     standard error is lost (see `summary()`); `integer(0)` when none
#'     is.}
#' }
#' On a fit whose fixed design is ill-conditioned, `root` and `Vrest`
#' hold `V` as `Vrest + root root'`; see [frm_lp_basis()] for why a
#' product must be formed from them. They are `NULL` otherwise.
#' The other elements (`null`, `units`) are internal.
#' A fit with no random effects has no joint precision, and `V` is then
#' the fixed-effect covariance `sdreport()$cov.fixed`; `names` says so.
#' A fit with a latent residual memoizes the sparse factor of its joint
#' precision instead, and `V` is formed from it here: about `8 p^2` bytes,
#' and about four times that while it is formed, refused above
#' `getOption("frmtmb.latres_dense_rows", 20000)` rows.
#'
#' A parameter whose standard error is lost has `NaN` in its row and
#' column, as in [vcov()]. The rest of `V` propagates the uncertainty of
#' the outer parameters along the directions the fit determines and
#' none along the lost ones. When each lost parameter is a direction of
#' its own, that is the covariance with the lost parameters held at
#' their estimates. When the loss is one direction that mixes several
#' parameters, a combination of them orthogonal to it keeps its
#' variance: on a `gr(g, by = f)` fit that lost one direction over two
#' sds, a slope effect's variance is 7.1e-4 here against 1.7e-6 with
#' both sds held, and the prediction standard errors differ by at most
#' 0.4 percent.
#' @seealso [frm_lp_basis()], [vcov()], [frmtmb-extension-api]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(120), g = factor(rep(1:12, each = 10)))
#' dd$y <- rnorm(120, 1 + 2 * dd$x + rnorm(12, 0, 0.5)[dd$g], 0.4)
#' fit <- frm(bf(y ~ x + (1 | g)), data = dd)
#' jc <- frm_joint_cov(fit)
#' dim(jc$V)
#' table(jc$names)
#' head(jc$labels)
#' @export
frm_joint_cov <- function(object) {
  require_frmtmb_fit(object, "frm_joint_cov()")
  require_fitted(object, "frm_joint_cov()")
  jc <- get_joint_cov(object)
  warn_cov_products(object, "frm_joint_cov()")
  # the caller reads V whole, so a latent residual's is formed here
  if (jc_is_sparse(jc)) jc$V <- as.matrix(jc$V)
  jc$labels <- joint_coef_labels(object, jc)
  # the internal covariance keeps finite rows for the parameters the
  # Hessian lost, for predictions that do not move along them; what a
  # caller reads shows them as vcov() does
  i <- jc$lost_pos
  if (length(i)) {
    jc$V[i, ] <- NaN
    jc$V[, i] <- NaN
  }
  jc
}

#' One label per row of the joint covariance.
#'
#' The component names alone do not say WHICH coefficient a row is, and
#' a caller assembling a curve has to line its design columns up against
#' something. Built here rather than cached with `V` so that the
#' memoized object keeps the shape every internal consumer already
#' reads.
#'
#' @noRd
joint_coef_labels <- function(fit, jc = get_joint_cov(fit)) {
  rn <- jc$names
  if (is.null(rn)) return(NULL)
  tpl <- fit$frame[["par_template"]]
  out <- rn
  for (cp in unique(rn)) {
    i <- which(rn == cp)
    nm <- if (cp == "b") b_coef_labels(fit) else names(tpl[[cp]])
    if (is.null(nm) || length(nm) != length(i)) {
      nm <- as.character(seq_along(i))
    }
    out[i] <- paste0(cp, ".", nm)
  }
  out
}

#' Per-coefficient labels of the `b` vector, block by block.
#'
#' @noRd
b_coef_labels <- function(fit) {
  out <- character(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    lev <- bk[["levels"]]
    nl <- bk[["n_levels"]]
    d <- if (identical(bk[["covstruct"]], "rr")) bk[["rank"]] else bk[["dim"]]
    cn <- bk[["cnms"]]
    if (length(cn) != d) cn <- as.character(seq_len(d))
    # a smooth or gp block is one unnamed "level", so it gets no level
    # segment rather than an empty one
    seg <- if (nl == 1L && is.null(lev)) rep("", d) else {
      lv <- if (length(lev) == nl) lev else as.character(seq_len(nl))
      paste0(rep(lv, each = d), ".")
    }
    out <- c(out, paste0(bk[["term_label"]], ".", seg, rep(cn, nl)))
  }
  out
}

#' The design of a linear predictor over the coefficient vector
#'
#' `frm_linpred(se.fit = TRUE)` builds a matrix `A` with one row per
#' prediction and one column per contributing coefficient, forms
#' `A V A'` and keeps only its diagonal. Every delta-method quantity
#' over a fitted curve needs the whole thing: a contrast between two
#' grids, an average marginal effect with a correct standard error, a
#' simultaneous band, a derivative, the time of a peak. This returns the
#' pieces so that an extension does not have to rebuild `A` by
#' perturbation, one `predict()` call per coefficient.
#'
#' The name follows `emmeans::emm_basis()`, which is the same idea for
#' the fixed block alone.
#'
#' @param object A fitted `frmtmb_fit`.
#' @param newdata Data to build the design at, or `NULL` for the
#'   training data.
#' @param dpar,resp The distributional parameter and response to take
#'   the linear predictor of. Both default the way [predict()] defaults
#'   them.
#' @param re_formula `NULL` keeps every random effect, `NA` drops the
#'   group-level terms and keeps every smooth, a one-sided formula keeps
#'   the terms it names. See [frm_linpred()] for the full rule.
#' @param allow_new_levels Whether a grouping level the fit never saw is
#'   allowed.
#' @param extra_cov If `TRUE`, also return `extra_cov`, the full
#'   covariance over the rows of the variance in `extra_var`.
#' @return A list with
#' \describe{
#'   \item{`eta`}{the linear predictor, exactly
#'     `frm_linpred(type = "link")`.}
#'   \item{`A`}{`n x p`; `d eta / d coef`. One column can hold another
#'     quantity: the length scale of an exact `gp()` that the data do not
#'     determine. It is not 0 on the rows that depend on the length scale.
#'     Those rows have no standard error, and `V` is 0 in that column.}
#'   \item{`coef_pos`}{length `p`; the rows of `V` the columns of `A`
#'     belong to, in `V`'s own order.}
#'   \item{`V`}{`p x p`; [frm_joint_cov()] subset to `coef_pos`.}
#'   \item{`coef_names`}{length `p`; the labels of those rows.}
#'   \item{`extra_var`}{length `n`; variance that is NOT coefficient
#'     uncertainty, kept separate rather than folded into `A V A'`
#'     because an exact `gp()`'s kriging variance and a new grouping
#'     level's marginal variance are not.}
#'   \item{`nonest`}{length `n`; rows that load on a direction the
#'     rank-deficient design could not identify.}
#'   \item{`extra_cov`}{only with `extra_cov = TRUE`: `n x n`; the
#'     covariance between rows of the variance in `extra_var`, whose
#'     diagonal it is, exactly. A sparse [Matrix::Matrix()] when its
#'     blocks cover little of the grid (all zero when nothing
#'     contributes), a dense matrix otherwise.}
#' }
#' `var(eta)` is `rowSums((A %*% V) * A) + extra_var`, and
#' `frm_linpred(se.fit = TRUE)` is written that way. The covariance of
#' the whole prediction is `A V A' + extra_cov`.
#'
#' Beside a latent residual (`ar()`, `ma()`, `arma()`, `cosy()` or `unstr()`
#' on a family with no residual), `coef_pos` leaves out every column that no
#' row of `A` loads: a latent, a level the rows do not name, a coefficient
#' whose covariate is 0 on every row. Such a column adds nothing to `A V A'`.
#' A new row loads no latent, so `A` and `V` stay small. The
#' fitted rows load every latent, and there `A` and `V` are dense, about
#' `16 n^2` bytes for `n` rows (1 GB at 8000 rows). A `V` of more than
#' `getOption("frmtmb.latres_dense_rows", 20000)^2` numbers is refused.
#' `frm_linpred(se.fit = TRUE)` reads the fitted rows from the sparse factor
#' of the joint precision instead, at no such cost.
#'
#' Under a `cov = FALSE` autocorrelation term `eta` is the predictor without the
#' term, as brms's `emmeans()` reads it (`incl_autocor = FALSE`), and
#' `frm_linpred()` adds the one-step part from the earlier residuals.
#'
#' With no `dpar` on a predictor that [frm_linpred()] returns as several
#' columns (a `cs()` term, several location predictors), every row of the grid
#' comes once per column, the column slowest, so `eta` is `as.numeric()` of that
#' matrix, and the list also has `layers`, the column names. Under a `cs()` term
#' `A` has the term's coefficients beside the shared design. `dpar = "mu"` is
#' the shared part.
#'
#' On a fit whose fixed design is ill-conditioned (a raw polynomial of
#' high degree, a covariate far from zero) the list also has
#' \describe{
#'   \item{`V_root`}{`p x k`; a factor of the coefficient covariance.}
#'   \item{`V_rest`}{`p x p`; the part of `V` that `V_root` does not
#'     carry, zero without random effects.}
#' }
#' with `V = V_rest + V_root V_root'`. Use
#' `rowSums((A %*% V_root)^2) + rowSums((A %*% V_rest) * A)` for
#' `var(eta)`, as `frm_linpred()` does. `V` is accurate entry by entry,
#' but `A V A'` formed from it in double precision is not: on a raw
#' polynomial of degree 8 it can be wrong by a factor of 3.
#' @section Variance that is not coefficient uncertainty:
#' Three sources reach `extra_var`. A new row of a `me()` term adds the
#' variance of its latent value's draw from `normal(x, sdx)`; rows at one
#' level of `me(gr = )` read one draw and covary fully, and other rows are
#' independent. An exact `gp()` evaluated at a position
#' the fit did not see adds the field's conditional (kriging) covariance
#' given its values at the fitted positions,
#' `k(x, x') - k(x, X) K^-1 k(X, x')`; rows at an observed position carry
#' none. Every unseen row of one `gp()` term loads the SAME draw of the
#' field, so those rows covary, and a simultaneous band, a difference
#' between two grids or a derivative needs the whole matrix rather than
#' its diagonal. A grouping level the fit never saw
#' (`allow_new_levels = TRUE`) adds its block's covariance: rows at the
#' same unseen level load one draw of its effect and covary fully, and
#' rows at two different unseen levels load independent draws.
#'
#' For a difference between two grids, call this once on the stacked
#' grid `rbind(newdata, newdata2)`: the off-diagonal block of
#' `extra_cov` is the covariance between them. For a DERIVATIVE of the
#' curve, do not difference `extra_cov`: a finite difference of a
#' covariance divides its rounding by the step to the power of twice
#' the order. [frm_extra_cov_deriv()] returns that covariance from its
#' sources.
#' @section A nonlinear body:
#' For a nonlinear predictor `A` is a JACOBIAN rather than a design, and
#' it is computed by taping the body against the coefficients it reaches
#' through. That includes a [ps()] block, whose coefficients enter the
#' body through a spline evaluated at an argument the parameters move.
#' `frm_linpred(se.fit = TRUE)` stays refused for a nonlinear predictor;
#' this is the route.
#'
#' The Jacobian is exact, and the delta method built on it is still a
#' first-order approximation, which for a warped curve is a stronger
#' assumption than it is for a linear one. `allow_new_levels = TRUE` is
#' refused there, and so is a contributing exact `gp()`, because neither
#' variance has a chain rule through the body that has been measured.
#' @section A reduced-rank block:
#' An `rr()` block's loadings live in `theta`, so a design over
#' `(beta, b)` alone is INCOMPLETE. `A` carries the loading columns
#' too, through `rr_jacobians()`, and `coef_pos` names their `theta`
#' rows; a caller therefore gets the whole delta method rather than
#' discovering a missing piece.
#' @seealso [frm_joint_cov()] for the covariance alone,
#'   [frmtmb-extension-api]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(120), g = factor(rep(1:12, each = 10)))
#' dd$y <- rnorm(120, 1 + 2 * dd$x + rnorm(12, 0, 0.5)[dd$g], 0.4)
#' fit <- frm(bf(y ~ x + (1 | g)), data = dd)
#' nd <- data.frame(x = c(-1, 0, 1), g = factor(1, levels = levels(dd$g)))
#' lb <- frm_lp_basis(fit, newdata = nd, re_formula = NA)
#' str(lb$A)
#' lb$coef_names
#'
#' # the covariance of the WHOLE grid, which frm_linpred() reduces to
#' # diagonal
#' Sigma <- lb$A %*% lb$V %*% t(lb$A)
#' all.equal(sqrt(diag(Sigma)),
#'           frm_linpred(fit, newdata = nd, re_formula = NA,
#'                       se.fit = TRUE)$se.fit)
#' @export
frm_lp_basis <- function(object, newdata = NULL, dpar = NULL, resp = NULL,
                         re_formula = NULL, allow_new_levels = FALSE,
                         extra_cov = FALSE) {
  require_frmtmb_fit(object, "frm_lp_basis()")
  require_fitted(object, "frm_lp_basis()")
  resp <- resp_read(object, resp)
  check_flag(allow_new_levels, "allow_new_levels")
  check_flag(extra_cov, "extra_cov")
  if (!is.null(newdata) && !is.data.frame(newdata)) {
    frm_stop("`newdata` must be a data frame, or NULL to use the training ",
             "data, not ", arg_desc(newdata), call. = FALSE)
  }
  check_re_form(re_formula)
  rr <- re_resolve(object, re_formula, "frm_lp_basis()")
  object <- rr$fit
  use_re <- re_form_keeps(rr$re_formula)
  # it would stack rows of two models under one eta, which no reader asks for:
  # through 0.78.0 it read the first response in silence
  if (is.null(resp) && length(object$spec$responses) > 1L) {
    frm_stop("frm_lp_basis(): this fit has ",
             length(object$spec$responses), " responses (",
             paste(names(object$spec$responses), collapse = ", "),
             "), and a design belongs to one. Name it with resp =",
             call. = FALSE)
  }
  resp <- resp %||% names(object$spec$responses)[1]
  rspec <- object$spec$responses[[resp]]
  if (is.null(rspec)) {
    stop_unknown_response(object, resp)
  }
  jc <- get_joint_cov(object)
  # the same reading as frm_linpred(): no dpar named is every layer, and
  # dpar = "mu" the shared part
  layers <- if (is.null(dpar)) lp_layers(object, rspec)
  if (!is.null(layers)) {
    return(lb_dense(lp_basis_layers(object, rspec, layers, newdata, use_re,
                                    allow_new_levels, extra_cov, jc)))
  }
  dpar <- dpar %||% if ("mu" %in% names(rspec$dpars)) "mu" else
    rspec$primary_dpars[1]
  lp <- object$frame[["linpreds"]][[linpred_key(resp, dpar)]]
  if (is.null(lp)) {
    frm_stop("frm_lp_basis(): unknown dpar '", dpar, "' for response '",
             resp, "'. Available: ",
             paste(names(rspec$dpars), collapse = ", "), call. = FALSE)
  }
  lb_dense(lp_basis_layer(object, list(lp = lp, k = 1L), rspec, newdata,
                          use_re, allow_new_levels, extra_cov, jc))
}

#' An frm_lp_basis() result with `V` as a matrix, which is its contract:
#' the fitted rows of a latent residual carry the sparse joint covariance
#' instead (lp_basis_out()), and this forms the block, under the limit
#' jcs_check_size() sets.
#'
#' @noRd
lb_dense <- function(lb) {
  if (is.null(lb$V_sparse)) return(lb)
  lb$V <- lb$V_sparse[lb$coef_pos, lb$coef_pos, drop = FALSE]
  if (!is.null(lb$V_sparse[["M"]])) {
    # a whitened REML fit's covariance as a factor in its coordinates, as
    # the dense route's root (jcs_root_at())
    lb$V_root <- jcs_root_at(lb$V_sparse, lb$coef_pos)
    lb$V_rest <- matrix(0, length(lb$coef_pos), length(lb$coef_pos))
  }
  lb$A <- as.matrix(lb$A)
  lb$V_sparse <- NULL
  lb
}

#' The variance sources that are not coefficient uncertainty, summed to
#' one vector per row. `predict()` adds them in place; a caller that
#' gets `A` and `V` separately needs them separately too.
#'
#' @noRd
lp_extra_var_vec <- function(object, ed, use_re) {
  n <- ed[["n"]]
  out <- numeric(n)
  ev <- lp_extra_var(object, ed, use_re)
  for (B in extra_var_blocks(ev$new_levels, n)) {
    Mr <- B$M[B$rows, , drop = FALSE]
    out[B$rows] <- out[B$rows] + rowSums((Mr %*% B$S) * Mr)
  }
  for (gv in ev$gp) out <- out + gv
  for (mp in ed[["me_parts"]]) out <- out + (mp$g * mp$sd)^2
  out
}

#' Assemble the return value once, so the linear and nonlinear branches
#' cannot drift into different shapes.
#'
#' @noRd
lp_basis_out <- function(object, jc, eta, A, coef_pos, extra_var, nonest) {
  lab <- joint_coef_labels(object, jc)
  sparse <- NULL
  if (jc_is_sparse(jc)) {
    # beside a latent residual most columns are latents no row here loads
    # (a new row loads none), and they add nothing to A V A'
    keep <- jcs_loaded_cols(A)
    A <- A[, keep, drop = FALSE]
    coef_pos <- coef_pos[keep]
    nr <- length(unique(stats::na.omit(match(coef_pos, jc$V[["r"]]))))
    # the fitted rows load every latent: their variances come from the
    # factor, and a dense block is formed only on request (frm_lp_basis());
    # a whitened REML fit's rows are carried to its coordinates first
    # (jcs_white_load()), which a block in the natural ones cannot be
    if (nr > jcs_block_max || !is.null(jc$V[["M"]])) {
      sparse <- jc$V
    } else A <- as.matrix(A)
  }
  out <- list(eta = eta, A = A, coef_pos = coef_pos,
              V = if (is.null(sparse)) {
                jc$V[coef_pos, coef_pos, drop = FALSE]
              },
              coef_names = if (is.null(lab)) NULL else lab[coef_pos],
              extra_var = extra_var,
              nonest = nonest %||% rep(FALSE, length(eta)),
              # rows whose standard error the lost directions take
              # (jc_nonest())
              se_nonest = jc_nonest(jc, A, coef_pos))
  if (!is.null(sparse)) out$V_sparse <- sparse
  if (!is.null(jc$root)) {
    # V = V_rest + V_root V_root' on a fit whose covariance is held as
    # a factor (se_reparam_cov()), which A V A' cannot be formed from
    out$V_root <- jc$root[coef_pos, , drop = FALSE]
    out$V_rest <- if (!is.null(jc$Vrest)) {
      jc$Vrest[coef_pos, coef_pos, drop = FALSE]
    } else {
      matrix(0, length(coef_pos), length(coef_pos))
    }
  }
  out
}

#' `diag(A V A')` of an frm_lp_basis() result, through its factor when it
#' has one (jc_rowvar()).
#'
#' @noRd
lb_rowvar <- function(lb) {
  if (!is.null(lb$V_sparse)) {
    return(jcs_rowvar(lb$V_sparse, lb$A, lb$coef_pos))
  }
  # a row of a mixed fit loads its own group's effects alone, so the
  # products are taken sparse; dense, the first fitted() at 6000 rows and
  # 400 groups spent 3.7 of its 6.8 s in them, twice over where a factor
  # carried a V_rest of zeros
  A <- lb$A
  if (is.matrix(A) && length(A) > 1e5 && mean(A != 0) < 0.1) {
    A <- Matrix::Matrix(A, sparse = TRUE)
  }
  quad <- function(V) rowSums(as.matrix(A %*% V) * lb$A)
  if (is.null(lb$V_root)) return(quad(lb$V))
  out <- rowSums(as.matrix(A %*% lb$V_root)^2)
  if (any(lb$V_rest != 0)) out <- out + quad(lb$V_rest)
  out
}

#' Which component of the parameter list each row of the joint
#' covariance belongs to, and its index inside that component.
#'
#' @noRd
joint_pos_map <- function(jc) {
  rn <- jc$names
  idx <- integer(length(rn))
  for (cp in unique(rn)) {
    i <- which(rn == cp)
    idx[i] <- seq_along(i)
  }
  list(comp = rn, idx = idx)
}

#' `d eta / d coef` for a NONLINEAR predictor, by taping the body.
#'
#' `eta` is affine in the coefficients for every LINEAR dpar the body
#' names, exactly: `eta(c) = eta(chat) + A (c - chat)`, with `A` the
#' design `lp_delta_A()` already builds. So the whole body is a
#' composition of affine maps, link inverses and whatever R code the
#' body contains, and taping that composition against the coefficient
#' subvector gives the Jacobian with no perturbation and no finite
#' difference.
#'
#' A `ps()` block joins through the same tape: its closures are rebuilt
#' from the perturbed parameter list on every tape evaluation, which is
#' why they live in `ev` and not in `nl_env`.
#'
#' @noRd
lp_basis_nl <- function(object, lp, rspec, newdata, use_re,
                        allow_new_levels, jc) {
  # a mean over a new level's effects carries their variance itself
  # (fitted_me_moments()), so the coefficient part may read such a row at
  # the effects' mean; anywhere else a new level is refused below, by
  # class, and a row of levels the fit saw answers under the flag
  anl <- isTRUE(allow_new_levels) && isTRUE(object[["me_no_extra"]])
  if (isTRUE(allow_new_levels) && !anl) {
    return(withCallingHandlers(
      lp_basis_nl(object, lp, rspec, newdata, use_re, FALSE, jc),
      frmtmb_new_levels = function(e) {
        frm_stop(structure(class = c("frmtmb_nl_new_level",
                                     "frmtmb_new_levels", "error",
                                     "condition"),
                           list(message = paste0(
                             e[["what"]] %||% conditionMessage(e), ", read ",
                             "by a nonlinear body. A new level adds its ",
                             "block's marginal variance, and how that ",
                             "variance passes through a body is not ",
                             "written, so allow_new_levels = TRUE has no ",
                             "standard error there. fitted() takes the mean ",
                             "over the level's effects"),
                             call = NULL, what = e[["what"]])))
      }))
  }
  pm <- joint_pos_map(jc)
  est <- object$estimates
  parts <- list()          # per contributing dpar: eta_hat, A, coef_pos
  build <- function(nm, parts) {
    if (!is.null(parts[[nm]])) return(parts)
    lpk <- object$frame[["linpreds"]][[linpred_key(rspec$resp_name, nm)]]
    if (is.null(lpk)) {
      frm_stop("frm_lp_basis(): the nonlinear body names '", nm,
               "', which is not a parameter of response '",
               rspec$resp_name, "'", call. = FALSE)
    }
    if (!is.null(lpk[["nl_body"]])) {
      for (sub in c(lpk[["nl_pars"]], lpk[["nl_dpar_refs"]])) {
        parts <- build(sub, parts)
      }
      parts[[nm]] <- list(lp = lpk, nl = TRUE)
      return(parts)
    }
    edk <- lp_eta_design(object, lpk, newdata, use_re, anl)
    has_rr <- isTRUE(object$frame[["has_rr"]])
    dak <- lp_delta_A(object, lpk, edk, newdata, use_re, jc, has_rr,
                      if (has_rr) rr_jacobians(object))
    parts[[nm]] <- list(lp = lpk, nl = FALSE, eta = unname(edk[["eta"]]),
                        A = as.matrix(dak$A), pos = dak$coef_pos,
                        nonest = edk[["nonest"]])
    parts
  }
  for (nm in c(lp[["nl_pars"]], lp[["nl_dpar_refs"]])) {
    parts <- build(nm, parts)
  }

  pos <- integer(0)
  for (p in parts) if (!isTRUE(p$nl)) pos <- c(pos, p$pos)
  # a ps() block reaches the body through its own coefficients rather
  # than through any design, so its rows are added by name
  for (lpk in c(list(lp), lapply(parts, `[[`, "lp"))) {
    for (pt in lpk[["ps_terms"]] %||% list()) {
      pos <- c(pos, which(pm$comp == pt[["par"]])[pt[["beta_idx"]]],
               which(pm$comp == "b")[pt[["b_idx"]]])
    }
  }
  pos <- sort(unique(pos))
  if (!length(pos)) {
    frm_stop("frm_lp_basis(): the nonlinear predictor '", lp[["dpar"]],
             "' reaches no estimated coefficient, so it has no design",
             call. = FALSE)
  }
  chat <- vapply(pos, function(k) est[[pm$comp[k]]][pm$idx[k]], 0)
  # a part with variance that is not coefficient uncertainty (a new row's
  # me() draw, an exact gp()'s kriging) gets one shift of its own on the
  # tape, every row moved by it: a body is evaluated row by row, so the
  # column of d eta / d shift is each row's own derivative. One input per row
  # made the Jacobian rows by rows, 488 MB at 4000 rows
  ex <- nl_basis_extra(object, parts, newdata, use_re, anl)
  sh_at <- list()
  P <- length(chat)
  for (nm in names(ex)) {
    sh_at[[nm]] <- P + 1L
    P <- P + 1L
  }
  c0 <- c(chat, numeric(P - length(chat)))

  dl <- lp_basis_nl_data(object, newdata)
  # the same statement predict(newdata = ) makes: this door evaluates
  # the curve somewhere the fit never saw, and past a ps() knot span the
  # basis stops being a partition of unity. Collected rather than warned
  # from inside the closure because this function enters that closure
  # TWICE per term: once for the off-tape pass below and once for the
  # tape build. Warning in place would double-fire on every call. (RTMB
  # enters once; the second entry is ours.)
  #
  # NULL newdata is the in-sample case, where the fit-end coverage
  # report has already spoken, and a body with no ps() term has nothing
  # to say, so neither pays for the collector or for the extra pass.
  has_ps <- FALSE
  for (lpk in c(list(lp), lapply(parts, `[[`, "lp"))) {
    if (length(lpk[["ps_terms"]] %||% list())) has_ps <- TRUE
  }
  span <- if (is.null(newdata) || !has_ps) {
    FALSE
  } else {
    new.env(parent = emptyenv())
  }
  eta_fun <- function(cc) {
    "[<-" <- RTMB::ADoverload("[<-")
    pars <- est
    for (k in seq_along(pos)) {
      pars[[pm$comp[pos[k]]]][pm$idx[pos[k]]] <- cc[k]
    }
    bvec <- expand_b(object$frame, pars[["b"]], pars[["theta"]])
    vals <- list()
    ev_one <- function(lpk, nm) {
      p <- parts[[nm]]
      if (isTRUE(p$nl)) {
        e <- eval(lpk[["nl_body"]],
                  c(vals[c(lpk[["nl_pars"]], lpk[["nl_dpar_refs"]])],
                    dl[[nm]], ps_env(lpk, pars, bvec, check = span)),
                  ad_overload_env(lpk[["nl_env"]], lpk[["nl_body"]]))
      } else {
        e <- p$eta
        for (k in seq_along(p$pos)) {
          j <- match(p$pos[k], pos)
          e <- e + p$A[, k] * (cc[j] - chat[j])
        }
        if (!is.null(sh_at[[nm]])) e <- e + cc[sh_at[[nm]]]
      }
      e
    }
    for (nm in names(parts)) {
      p <- parts[[nm]]
      e <- ev_one(p$lp, nm)
      # the objective stores every dpar as linkinv(eta) and reads the
      # body's names out of that store, so this does the same
      vals[[nm]] <- p$lp[["link"]]$linkinv(e)
    }
    eval(lp[["nl_body"]],
         c(vals[c(lp[["nl_pars"]], lp[["nl_dpar_refs"]])],
           dl[[lp[["dpar"]]]], ps_env(lp, pars, bvec, check = span)),
         ad_overload_env(lp[["nl_env"]], lp[["nl_body"]]))
  }
  # One evaluation off the tape before the tape is built. A ps() term
  # whose argument names a nonlinear parameter arrives at the span check
  # as an advector during taping, where a comparison raises rather than
  # answers, so the taped pass alone would leave exactly the models
  # predict() warns about unchecked. Errors and incidental warnings are
  # swallowed: a diagnostic that fails must not take the basis with it.
  if (is.environment(span)) {
    tryCatch(suppressWarnings(eta_fun(c0)), error = function(e) NULL)
  }
  tp <- RTMB::MakeTape(eta_fun, c0)
  eta <- as.numeric(tp(c0))
  J <- tp$jacobian(c0)
  A <- J[, seq_along(chat), drop = FALSE]
  ps_span_flush(span)
  nonest <- rep(FALSE, length(eta))
  for (p in parts) {
    if (!isTRUE(p$nl) && !is.null(p$nonest)) nonest <- nonest | p$nonest
  }
  dd <- lapply(sh_at, function(i) J[, i])
  lp_basis_out(object, jc, eta, A, pos, nl_extra_var(ex, dd, length(eta)),
               nonest)
}

#' The variance that is not coefficient uncertainty on each linear part a
#' body reads, kept by source: a new row's `me()` draws by call, so two parts
#' that read one call carry one draw, and the kriging variance of an exact
#' `gp()`. Only the parts with any are listed.
#'
#' @noRd
nl_basis_extra <- function(object, parts, newdata, use_re, anl = FALSE) {
  out <- list()
  if (is.null(newdata)) return(out)
  for (nm in names(parts)) {
    p <- parts[[nm]]
    if (isTRUE(p$nl)) next
    ed <- lp_eta_design(object, p$lp, newdata, use_re, anl)
    if (!any(lp_extra_var_vec(object, ed, use_re) != 0)) next
    out[[nm]] <- list(n = ed[["n"]], me = ed[["me_parts"]],
                      gp = lp_extra_var(object, ed, use_re)$gp)
  }
  out
}

#' The variance a body's parts pass to its `eta` at first order: each
#' source's load on a part times `d eta / d eta_part`, summed over the parts
#' one draw reaches before it is squared, as `predict_mean_se()` sums a
#' `me()` call over the predictors of a mean.
#'
#' @noRd
nl_extra_var <- function(ex, dd, n) {
  v <- numeric(n)
  by_call <- list()
  for (nm in names(ex)) {
    for (e in ex[[nm]]$me) {
      if (is.na(e$k)) {
        v <- v + (dd[[nm]] * e$g * e$sd)^2
        next
      }
      key <- as.character(e$k)
      by_call[[key]] <- (by_call[[key]] %||% 0) + dd[[nm]] * e$g * e$sd
    }
    for (gv in ex[[nm]]$gp) v <- v + dd[[nm]]^2 * gv
  }
  for (b in by_call) v <- v + b^2
  v
}

#' The raw data columns each nonlinear body reads, at `newdata` or in
#' sample, one list per dpar that has a body.
#'
#' @noRd
lp_basis_nl_data <- function(object, newdata) {
  out <- list()
  for (lpk in object$frame[["linpreds"]]) {
    if (is.null(lpk[["nl_body"]])) next
    dl <- lpk[["data_list"]]
    if (!is.null(newdata)) {
      dl <- lapply(stats::setNames(names(dl), names(dl)), function(v) {
        if (is.null(newdata[[v]])) {
          stop_newdata_missing(v)
        }
        newdata[[v]]
      })
    }
    out[[lpk[["dpar"]]]] <- dl
  }
  out
}
