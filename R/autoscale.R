# Internal predictor standardization (the lme4 >= 1.1.37 autoscale
# idea). Instead of rescaling accessors post hoc, exploit cheap
# re-taping: fit a standardized copy of the frame, map that optimum
# back to the original parameterization exactly (ML is invariant under
# affine reparameterization of X columns), and use it to warm-start
# the ordinary unscaled fit. Everything downstream - sdreport, vcov,
# predict, profile - sees only the original-scale fit.

#' Which columns qualify: parametric X columns (1..n_param_cols) that
#' are numeric with more than two distinct values. That excludes the
#' intercept, factor dummies and other binary contrasts, smooth basis
#' columns (appended after n_param_cols), and the zero-placeholder
#' `mo()`/`mi()` columns. Centering needs an intercept column to absorb
#' the shift, so an intercept-free linpred is scaled without centering;
#' where the columns that do not qualify are more than the intercept,
#' they absorb it together (autoscale_plan_base()).
#' The random-effect columns are planned apart (`autoscale_plan_z()`),
#' whether or not a fixed effect reads the same column, so a linpred
#' can carry `z` entries and no `cols`. Returns NULL when nothing
#' qualifies anywhere.
#'
#' @noRd
autoscale_plan <- function(frame, base = TRUE, robust = FALSE) {
  plan <- list()
  for (key in names(frame[["linpreds"]])) {
    lp <- frame[["linpreds"]][[key]]
    if (!is.null(lp[["nl_body"]])) next     # no design matrix of its own
    if (!is.null(lp[["constant"]])) next    # mapped to a fixed value
    if (!is.null(lp[["equate"]])) next      # its target is planned
    if (is.null(lp[["X"]]) || lp[["n_param_cols"]] == 0L) next
    icpt <- match("(Intercept)",
                  colnames(lp[["X"]])[seq_len(lp[["n_param_cols"]])])
    cols <- integer(0)
    center <- numeric(0)
    scale <- numeric(0)
    for (j in seq_len(lp[["n_param_cols"]])) {
      if (!is.na(icpt) && j == icpt) next
      xj <- lp[["X"]][, j]
      if (length(unique(xj)) <= 2L) next
      s <- stats::sd(xj)
      if (!is.finite(s) || s == 0) next
      cols <- c(cols, j)
      center <- c(center, if (is.na(icpt)) 0 else mean(xj))
      scale <- c(scale, s)
    }
    if (!length(cols)) next
    pl <- list(cols = cols, center = center, scale = scale,
               icpt = icpt, par = lp[["par"]], idx = lp[["idx"]])
    plan[[key]] <- if (base) autoscale_plan_base(pl, lp) else pl
  }
  for (zz in autoscale_plan_z(frame, robust)) {
    key <- zz$key
    if (is.null(plan[[key]])) {
      plan[[key]] <- list(cols = integer(0), center = numeric(0),
                          scale = numeric(0), icpt = NA_integer_,
                          par = NULL, idx = integer(0))
    }
    plan[[key]]$z[[length(plan[[key]]$z) + 1L]] <- zz
  }
  if (!length(plan)) NULL else plan
}

#' Center a linear predictor's planned columns on all of its columns
#' that do not qualify, not on its intercept alone, where it has others:
#' `base` (their positions), `cmat` (the least-squares coefficients of
#' each planned column on them, one column per planned column) and
#' `scale`, the sd of what they leave. A plan whose only such column is
#' the intercept, or that has none, keeps the mean and sd as before.
#'
#' A year on the treated rows and 0 on the others (`trt * year`) lies
#' near the span of the intercept and `trt`, and centered on its mean it
#' still did: the pre-fit's coefficients were ill-conditioned, it was
#' called unconverged on 20 of 20 fits, and the default then kept the
#' plain fit, up to 10.2 log-likelihood units short.
#'
#' Any coefficients make the map exact, so a design with more than
#' `cells` entries in those columns is fitted on evenly spaced rows up to
#' that size, as predictor_ls() fits the unit's: a factor of many levels
#' beside a planned column would otherwise be a dense least-squares fit
#' over every row.
#'
#' @noRd
autoscale_plan_base <- function(pl, lp,
                                cells = getOption("frmtmb.unit_ls_cells",
                                                  5e6)) {
  np <- lp[["n_param_cols"]]
  X <- lp[["X"]]
  base <- setdiff(seq_len(np), pl$cols)
  base <- base[vapply(base, function(j) any(X[, j] != 0), NA)]
  if (!length(base) || identical(base, pl$icpt)) return(pl)
  m <- max(2L * length(base), floor(cells / length(base)))
  rows <- if (nrow(X) > m) {
    unique(round(seq(1, nrow(X), length.out = m)))
  } else {
    seq_len(nrow(X))
  }
  B <- as.matrix(X[rows, base, drop = FALSE])
  q <- base::qr(B)
  Xc <- as.matrix(X[rows, pl$cols, drop = FALSE])
  cm <- base::qr.coef(q, Xc)
  cm[is.na(cm)] <- 0
  res <- as.matrix(base::qr.resid(q, Xc))
  df <- nrow(B) - q$rank
  s <- if (df > 0) sqrt(colSums(res^2) / df) else rep(NA_real_, ncol(Xc))
  # a column the others span keeps the plan's mean and sd
  ok <- is.finite(s) & s > 1e-10 * pl$scale
  if (!all(ok)) return(pl)
  pl$base <- base
  pl$cmat <- matrix(cm, nrow = length(base))
  pl$scale <- s
  pl$center <- if (is.na(pl$icpt) || !pl$icpt %in% base) {
    rep(0, length(pl$cols))
  } else {
    pl$cmat[match(pl$icpt, base), ]
  }
  pl
}

#' The covariance structures of frmtmb whose standard deviations scale
#' with their columns by construction, read from their densities in
#' R/covstruct.R. `col`: one log standard deviation (or log scale) per
#' column, `sd_idx` in column order, and correlation parameters that do
#' not depend on the scales. `block`: one log standard deviation for the
#' whole block. test-autoscale.R checks each density against
#' autoscale_block_exact(), so a change of parameterization fails there
#' rather than here. A structure another package registers is not
#' listed and is checked by autoscale_block_exact() at fit time.
#'
#' @noRd
autoscale_exact_core <- list(
  col = c("us", "diag", "us_t", "diag_t", "cs", "toep", "hetar1",
          "gr_cov", "gr_prec"),
  block = c("homdiag", "ar1", "homcs", "homtoep", "ou", "exp", "gau",
            "mat"))

#' The blocks that are not a random term a user wrote over a covariate:
#' a smooth's penalized basis, a Gaussian process, a reduced-rank factor
#' model and a latent residual chain. Their columns are bases or
#' indicators that other code scales or starts (gp-start.R), and their
#' coefficients are not their parameters positionwise.
#'
#' @noRd
autoscale_skip_cs <- c("smooth", "gp", "hsgp", "rr", "latres", "equalto")

#' Every random-effect column of a block, one entry per position of the
#' block (`dim`): its linear predictor `key`, its columns in Z (`zcols`)
#' and in `b` (`bcols`) over the levels, its label, and `rms`, the root
#' mean square of the column over the rows where it is nonzero, or `NA`
#' where the column does not qualify. A column qualifies as an X column
#' does: more than two distinct values, which leaves out an intercept and
#' factor dummies. The scale is the root mean square and not the sd,
#' because a random slope is not centered: its effect on the predictor
#' is the slope sd times the column itself. `spread`, the sd over the
#' same rows, is what engages the default (autoscale_decide()), as the
#' sd of a fixed twin did through 0.82.0: on x = 5 + 0.03 z the root
#' mean square is near 5, and engaging on it left `y ~ x + (1 + x | g)`
#' up to 9.84 units short where 0.82.0 reached the maximum. `ratio`, the root
#' mean square over the sd of
#' what the component's columns that do not qualify (its intercept,
#' factor dummies) leave of the column, on the rows the block covers
#' (autoscale_center_on()), is one over the sine of the column's angle
#' with their span, which the default also engages on
#' (autoscale_slope_ratio). With an intercept alone it is the column's
#' distance from 0 against its sd. `center` carries the coefficients on
#' those columns (`pos`, `coef`) and that sd (`s`), where there are any.
#' The rows the block covers are those where any of its columns in that
#' predictor, its intercept included, is nonzero. A dose given on half
#' the rows (0, or 1 + 0.2 z) under `(1 + x | g)` is covered on every
#' row by the intercept and is not near its column (ratio 1.4), while
#' over its nonzero rows its ratio is 5. A `gr(g, by = h)` block is
#' covered only on the rows of its own groups: over every row a calendar
#' year there read 1.41, and the default did not engage on a fit 5.8 to
#' 41.4 units short; over its rows
#' it reads 692. A `mo()` component's Z columns are rewritten from its
#' simplex, so they are never planned. With `robust`, `center` is the
#' bulk's (autoscale_center_bulk()); `ratio` is not.
#'
#' @noRd
autoscale_block_cols <- function(frame, bk, robust = FALSE) {
  D <- bk[["dim"]]
  lev0 <- (seq_len(bk[["n_levels"]]) - 1L) * D
  out <- vector("list", D)
  comps <- bk[["components"]] %||% list()
  keys <- vapply(comps, function(cp) cp$lp_key %||% "", "")
  covered <- function(key, Z) {
    pos <- unlist(lapply(comps[keys == key], function(cp) {
      cp$offset + seq_len(cp$dim)
    }))
    zc <- bk[["c_idx"]][as.vector(outer(pos, lev0, "+"))]
    zc <- zc[!is.na(zc) & zc <= ncol(Z)]
    Matrix::rowSums(abs(Z[, zc, drop = FALSE])) > 0
  }
  for (comp in comps) {
    Z <- frame[["linpreds"]][[comp$lp_key]][["Z"]]
    rows <- NULL
    zxs <- vector("list", comp$dim)
    for (k in seq_len(comp$dim)) {
      pos <- comp$offset + k
      zc <- bk[["c_idx"]][lev0 + pos]
      rms <- NA_real_
      spread <- NA_real_
      if (!is.null(Z) && is.null(comp[["mo_re"]]) && length(zc) &&
            max(zc) <= ncol(Z)) {
        zx <- as.numeric(Matrix::rowSums(Z[, zc, drop = FALSE]))
        zxs[[k]] <- zx
        nz <- zx[zx != 0]
        r <- sqrt(mean(nz^2))
        if (length(unique(zx)) > 2L && is.finite(r) && r > 0) {
          rms <- r
          spread <- stats::sd(nz)
          rows <- rows %||% covered(comp$lp_key, Z)
        }
      }
      out[[pos]] <- list(key = comp$lp_key, zcols = zc,
                         bcols = bk[["b_idx"]][lev0 + pos],
                         cnm = comp$cnms[k],
                         label = paste0(bk[["covstruct"]], "() on ",
                                        comp$cnms[k]),
                         rms = rms, spread = spread, ratio = NA_real_)
    }
    pos <- comp$offset + seq_len(comp$dim)
    qual <- !is.na(vapply(out[pos], function(cl) cl$rms, 0))
    base <- which(!qual & !vapply(zxs, is.null, NA))
    for (k in which(qual)) {
      zr <- zxs[[k]][rows]
      cen <- autoscale_center_on(zr, lapply(zxs[base], `[`, rows))
      out[[pos[k]]]$ratio <- sqrt(mean(zr^2)) / cen$s
      if (robust) {
        cen <- autoscale_center_bulk(zr, lapply(zxs[base], `[`, rows), cen)
      }
      if (length(cen$coef)) {
        out[[pos[k]]]$center <- list(pos = pos[base], coef = cen$coef,
                                     s = cen$s)
      }
    }
  }
  out
}

#' autoscale_center_on()'s centering of a random-slope column moved to
#' its bulk: on its median and scaled by its median absolute deviation,
#' where the block's only other column is its intercept and the deviation
#' is positive; `cen` (the least-squares centering) elsewhere. Any
#' centering is an exact map (autoscale_center_block()), so this is
#' another start of the same model (autoscale_starts()).
#'
#' @noRd
autoscale_center_bulk <- function(zr, base, cen) {
  s <- stats::mad(zr)
  if (length(base) != 1L || !is.finite(s) || !(s > 0)) return(cen)
  b0 <- unique(base[[1L]])
  if (length(b0) != 1L || b0 == 0) return(cen)
  list(coef = stats::median(zr) / b0, s = s)
}

#' A random-slope column against the block's other columns that do not
#' qualify (its intercept, factor dummies) over the rows the block
#' covers: the least-squares coefficients `coef` of the column on them
#' and `s`, the sd of what they leave. With an intercept alone, `s` is
#' the column's sd and `coef` its mean. `coef` is empty where there is
#' no such column or it leaves nothing; `s` is then the sd.
#'
#' A column is collinear with the intercept when its mean is far out
#' against its sd, and with an indicator's span when it is a year on the
#' treated rows and 0 on the others (`trt * year`, whose ratio over the
#' intercept alone is 1.41 and whose fits were short on 8 of 10 seeds).
#' The residual measures both.
#'
#' @noRd
autoscale_center_on <- function(zr, base) {
  plain <- list(coef = numeric(0), s = stats::sd(zr))
  if (!length(base)) return(plain)
  B <- do.call(cbind, base)
  q <- base::qr(B)
  res <- as.numeric(base::qr.resid(q, zr))
  df <- length(zr) - q$rank
  s <- if (df > 0) sqrt(sum(res^2) / df) else NA_real_
  # a column in the span of the others has nothing left to scale by
  if (!is.finite(s) || !(s > 1e-10 * sqrt(mean(zr^2)))) return(plain)
  cf <- as.numeric(base::qr.coef(q, zr))
  cf[is.na(cf)] <- 0
  list(coef = cf, s = s)
}

#' Whether scaling a block's columns by `cpos` (one factor per position)
#' looks like an exact reparameterization of its density, checked at ONE
#' point: the log density of `b * cpos` at the log standard deviations
#' moved by `log cpos` must be the log density of `b` less the Jacobian,
#' `n_levels * sum(log cpos)`. Evaluated once on fixed numbers, a generic
#' `theta` and `b` built without the random number generator, so a fit
#' leaves the user's seed alone.
#'
#' One point is not a proof. A structure equivariant near its start and
#' not further out passes: sd = exp(theta) (1 + exp(5 (theta - 7))) did
#' A false pass costs a worse start
#' only, because the reported fit re-optimizes the model as written from
#' the pre-fit's template; on that structure it was within 1.3e-9 of the
#' maximum on 6 of 6 seeds.
#'
#' @noRd
autoscale_block_exact <- function(bk, cpos) {
  e <- cs_entry(bk[["covstruct"]])
  sdi <- tryCatch(as.integer(block_sd_idx(bk)), error = function(e) NULL)
  D <- bk[["dim"]]
  if (is.null(e) || !length(sdi) || length(cpos) != D) return(FALSE)
  if (length(sdi) != D && (length(sdi) != 1L || any(cpos != cpos[1L]))) {
    return(FALSE)
  }
  tryCatch({
    th <- as.numeric(e$start(bk))
    th <- th + 0.25 * cos(seq_along(th))
    th2 <- th
    th2[sdi] <- th2[sdi] + log(if (length(sdi) == D) cpos else cpos[1L])
    nb <- length(bk[["b_idx"]])
    b <- 0.5 * sin(1.7 * seq_len(nb)) + 0.2
    cf <- rep(cpos, length.out = nb)
    lhs <- as.numeric(e$nll(b * cf, th2, bk))
    jac <- bk[["n_levels"]] * sum(log(cpos))
    rhs <- as.numeric(e$nll(b, th, bk)) - jac
    length(lhs) == 1L && length(rhs) == 1L && is.finite(lhs) &&
      is.finite(rhs) &&
      abs(lhs - rhs) <= 1e-8 * max(1, abs(rhs), abs(jac))
  }, error = function(e) FALSE)
}

#' The random-effect columns the plan rescales, one entry per column:
#' its linear predictor `key`, `zcols` (its Z columns), `bcols` (its
#' effects in `b`), `theta` (the log standard deviation that moves with
#' it, or none) and `scale`. In a block whose slopes are also centered,
#' `center` holds the Z columns and coefficients the column is centered
#' on, `scale` is the sd that leaves, and `cblock` the block's map
#' (autoscale_center_block()).
#'
#' A random slope on a column of small spread stalls: its log standard
#' deviation starts at 0, which on a column spread 1e-4 is an effect of
#' sd 1e-4 in the predictor's units, effectively zero, where the
#' gradient of a log standard deviation vanishes, and the fit stays
#' there at code 0, also for a column without a fixed effect. Dividing
#' the Z column by
#' its spread `s` is an exact reparameterization, `b * s` and
#' `log sd + log s`, as long as that log sd belongs to the column alone
#' and the correlation parameters do not depend on the scales: a
#' diagonal change of the block's coordinates.
#'
#' A structure with one standard deviation for the whole block is
#' rescaled only when every one of its columns qualifies, all by one
#' factor, the geometric mean of their spreads: a structure that shares
#' one scale across an intercept and a slope cannot give each its own.
#' A block whose `sd` entry the frame maps to a constant keeps its
#' columns, because the constant would then mean another model. The
#' effects of a non-centered block (`frame$ncp_blocks`, the sampler's)
#' are standardized already and do not move.
#'
#' @noRd
autoscale_plan_z <- function(frame, robust = FALSE) {
  out <- list()
  mapped <- frame[["map"]][["theta"]]
  ncp <- frame[["ncp_blocks"]] %||% integer(0)
  for (i in seq_along(frame[["re_blocks"]])) {
    bk <- frame[["re_blocks"]][[i]]
    cs <- bk[["covstruct"]]
    if (cs %in% autoscale_skip_cs) next
    if (length(bk[["b_idx"]]) != length(bk[["c_idx"]])) next
    pw <- tryCatch(block_b_positionwise(bk), error = function(e) FALSE)
    if (!pw) next
    # a block this cannot read is left as it is, never the fit refused
    cols <- tryCatch(autoscale_block_cols(frame, bk, robust),
                     error = keep_missing(NULL))
    if (is.null(cols)) next
    rms <- vapply(cols, function(cl) cl$rms %||% NA_real_, 0)
    if (all(is.na(rms))) next
    sdi <- tryCatch(as.integer(block_sd_idx(bk)), error = function(e) NULL)
    D <- bk[["dim"]]
    if (length(sdi) == D) {
      cpos <- ifelse(is.na(rms), 1, rms)
      th <- bk[["theta_idx"]][sdi]
    } else if (length(sdi) == 1L) {
      keys <- unique(vapply(cols, function(cl) cl$key %||% "", ""))
      if (anyNA(rms) || length(keys) != 1L) next
      cpos <- rep(exp(mean(log(rms))), D)
      th <- c(bk[["theta_idx"]][sdi], rep(NA_integer_, D - 1L))
    } else {
      next
    }
    if (!is.null(mapped) && anyNA(mapped[th[!is.na(th)]])) next
    # a one-column block of a one-scale structure is both kinds
    known <- c(if (length(sdi) == D) autoscale_exact_core$col,
               if (length(sdi) == 1L) autoscale_exact_core$block)
    if (!(cs %in% known && cs %in% names(covstruct_core)) &&
          !autoscale_block_exact(bk, cpos)) next
    cb <- autoscale_center_block(bk, cols, i, mapped, ncp)
    for (pos in seq_len(D)) {
      if (length(sdi) == D && is.na(rms[pos])) next
      cl <- cols[[pos]]
      ce <- if (!is.null(cb)) cl$center
      out[[length(out) + 1L]] <- list(
        key = cl$key, zcols = cl$zcols,
        bcols = if (i %in% ncp) integer(0) else cl$bcols,
        theta = th[pos][!is.na(th[pos])],
        scale = if (is.null(ce)) cpos[pos] else ce$s,
        spread = cl$spread, ratio = cl$ratio, label = cl$label,
        center = if (!is.null(ce)) {
          list(zcols = lapply(ce$pos, function(p) cols[[p]]$zcols),
               coef = ce$coef)
        },
        cblock = cb)
    }
  }
  out
}

#' The structures whose slopes are centered as well as scaled
#' (autoscale_center_block()), with the parameterization of their
#' `theta`: `"us"` (log sds, then the unit lower-triangular factor of
#' us_chol_L()) or `"cs2"` (log sds, then `t` with rho = tanh(t / 2), the
#' `cs` map at dimension 2).
#'
#' @noRd
autoscale_center_cs <- c(us = "us", us_t = "us", gr_cov = "us",
                         gr_prec = "us", cs = "cs2")
#' The linear map that centers a block's slopes, or `NULL` where the
#' block is only scaled.
#'
#' Rescaling a slope's column by its root mean square leaves it at the
#' same angle to the intercept's column. A calendar year (2000 + 3 z)
#' stays nearly collinear with it, the correlation in the year's units is
#' near -1, and the pre-fit itself stopped short: on two slopes, a nested
#' term, `cs()`, `gr(by =)` and `trt * year` by up to 64.6
#' log-likelihood units, while the same model on the centered,
#' standardized column reached the maximum on 168 of 170 fits.
#' Centering the column on the
#' block's columns that do not qualify, `x' = (x - sum c_j z_j) / s`, is
#' the linear change `Z' = Z T` of each level's columns, so `b = T b'`
#' and `Sigma = T Sigma' T'`. A structure that holds every positive
#' definite `Sigma` holds the centered model exactly
#' (autoscale_center_cs; `cs` only at dimension 2, where its one
#' correlation is free). Every other structure is a different model
#' after centering, so its slopes are scaled only, as before.
#'
#' Every parameter of the block must be free: a `theta` the frame maps
#' to a constant would mean another model once the block is turned. A
#' non-centered block (`frame$ncp_blocks`) draws standardized effects
#' through the lower Cholesky factor, which a `T` with entries above its
#' diagonal does not keep, so it is scaled only.
#'
#' @noRd
autoscale_center_block <- function(bk, cols, i, mapped, ncp) {
  kind <- autoscale_center_cs[bk[["covstruct"]]]
  D <- bk[["dim"]]
  if (is.na(kind) || (kind == "cs2" && D != 2L) || i %in% ncp) return(NULL)
  if (!bk[["covstruct"]] %in% names(covstruct_core)) return(NULL)
  th <- bk[["theta_idx"]]
  if (!is.null(mapped) && anyNA(mapped[th])) return(NULL)
  Tm <- diag(D)
  hit <- FALSE
  for (pos in seq_len(D)) {
    cl <- cols[[pos]]
    if (is.na(cl$rms)) next
    ce <- cl$center
    if (is.null(ce)) {
      Tm[pos, pos] <- 1 / cl$rms
    } else {
      Tm[ce$pos, pos] <- -ce$coef / ce$s
      Tm[pos, pos] <- 1 / ce$s
      hit <- TRUE
    }
  }
  if (!hit) return(NULL)
  list(id = i, kind = unname(kind), dim = D, T = Tm, theta = th,
       bidx = matrix(bk[["b_idx"]], nrow = D))
}

#' A square root `M` of a block's covariance (`Sigma = M M'`) from its
#' `theta`, and back, for the kinds of autoscale_center_cs. Back goes
#' through the QR factor of `M'`, so the lower Cholesky factor of `Sigma`
#' is formed without `Sigma` itself: a correlation of -0.9999995 in a
#' year's units keeps its digits, where `chol()` of the correlation
#' matrix loses them to `1 - rho^2`.
#'
#' @noRd
autoscale_theta_root <- function(theta, kind, D) {
  sds <- exp(theta[seq_len(D)])
  if (kind == "us") {
    return(sds * us_chol_L(theta[-seq_len(D)], D))
  }
  t <- theta[D + 1L]
  sds * rbind(c(1, 0), c(tanh(t / 2), 1 / cosh(t / 2)))
}

#' The inverse of autoscale_theta_root(): the `theta` of `Sigma = M M'`.
#'
#' A diagonal entry of the factor that rounds to 0 is floored at 1e-150
#' of its row, the floor of sd_floored(), so that a correlation at its
#' limit in the column's units gives a finite parameter whose square the
#' density can still form.
#'
#' @noRd
autoscale_root_theta <- function(M, kind, D) {
  R <- base::qr.R(base::qr(t(M)))
  L <- t(ifelse(diag(R) < 0, -1, 1) * R)
  sds <- sqrt(rowSums(L^2))
  diag(L) <- pmax(diag(L), 1e-150 * sds)
  if (kind == "us") {
    Lu <- L / diag(L)
    return(c(log(sds), Lu[lower.tri(Lu)]))
  }
  a <- L[2L, 1L]
  b <- L[2L, 2L]
  r <- sds[2L]
  # log((1 + rho) / (1 - rho)) without the cancelling 1 - |rho|
  t <- if (a < 0) 2 * log(b / (r - a)) else 2 * log((r + a) / b)
  c(log(sds), t)
}

#' Say which random slopes the plan leaves alone.
#'
#' A slope is rescaled with its column only where that is an exact
#' reparameterization (autoscale_plan_z()). Where it is not, the slope is
#' left as it is: a structure with one standard deviation over columns
#' that do not all qualify (`homdiag(1 + x | g)`), a `mo()` component,
#' an `rr()` block, and a structure another package registers whose
#' density does not scale with its columns. A slope left on a badly
#' scaled column is what stalled fits before autoscale existed, so each
#' one is named: under `autoscale = TRUE` every such slope, and under
#' the default one whose column the plan rescales as a fixed effect, as
#' through 0.82.0. The default does not name a slope for its column's
#' size alone: on `homdiag(1 + t | g)` with t in years or a proportion
#' (column spread 0.01 to 0.05) the note fired on 4 of 21 designs that
#' `autoscale = FALSE` fits to the maximum, because the one sd is shared
#' with the intercept.
#'
#' @noRd
autoscale_note_unscaled <- function(frame, plan, control) {
  if (isFALSE(control[["autoscale"]])) return(invisible(NULL))
  asked <- isTRUE(control[["autoscale"]])
  done <- unlist(lapply(plan, function(pl) {
    lapply(pl$z, `[[`, "zcols")
  }))
  hit <- character(0)
  for (bk in frame[["re_blocks"]]) {
    if (bk[["covstruct"]] %in% setdiff(autoscale_skip_cs, "rr")) next
    cols <- tryCatch(autoscale_block_cols(frame, bk),
                     error = keep_missing(NULL))
    for (cl in cols) {
      if (is.null(cl) || is.na(cl$rms) || all(cl$zcols %in% done)) next
      pl <- plan[[cl$key]]
      cn <- if (!is.null(pl) && length(pl$cols)) {
        colnames(frame[["linpreds"]][[cl$key]][["X"]])[pl$cols]
      }
      if (asked || cl$cnm %in% cn) {
        hit <- c(hit, cl$label)
      }
    }
  }
  if (!length(hit)) return(invisible(NULL))
  frm_message("autoscale did not rescale the random slopes of ",
              paste(unique(hit), collapse = "; "),
              ": a slope is rescaled with its column only where its ",
              "covariance structure has a standard deviation that scales ",
              "with that column. If the fit stops short, rescale the ",
              "column before the fit", call. = FALSE)
  invisible(hit)
}

#' The column spread below which the default engages autoscale. It is
#' the boundary `diagnose()` and lme4's `check.scaleX` already call
#' badly scaled (three orders of magnitude from one). Measured on
#' 0.62.0: below
#' it the plain fit can stall with the coefficient near zero, because
#' the coefficient's absolute gradient is under `grad_tol`, the
#' convergence check's trip-wire, before the optimizer has moved, and it
#' reports convergence 0. That is the one gap the trip-wire leaves, and
#' this default is what closes it (`grad_verdict()`). Up to 91
#' log-likelihood units were lost at a spread of 1e-6. At a spread of
#' 1e-3 the plain fit fell short by at most 4.6e-4 units (n = 20), and
#' on the LARGE side it was right in 450 of 450 fits up to 1e10, so a
#' large spread does not engage it.
#'
#' @noRd
autoscale_small_sd <- 1e-3

#' The spread (the sd about its mean, `spread` of
#' autoscale_block_cols()) below which a column carrying a random slope
#' (a `pl$z` entry, with or without a fixed effect on the same column)
#' engages the default. A random slope stalls at a much larger
#' spread than a fixed effect: its log standard deviation starts at 0,
#' so the slope variance starts at `sd(x)^2` in the response's units,
#' near zero once the column is small. Measured with
#' `autoscale = FALSE` on `y ~ x + (1 + x | g)`, gaussian and poisson,
#' two slope sds, 736 fits: short by more
#' than 1e-3 units at 0.03 and below, by up to 14.4 units; at most
#' 2.2e-4 at 0.06 and 1.8e-6 from 0.1 up. `autoscale = TRUE` was within
#' 1.3e-6 everywhere.
#'
#' @noRd
autoscale_slope_sd <- 5e-2

#' The ratio of root mean square to sd (`ratio` of autoscale_block_cols())
#' above which a column carrying a random slope engages the default: a
#' column whose mean is more than sqrt(3), 1.73, times its sd from 0. Such
#' a slope is nearly collinear with the intercept, its correlation with
#' the intercept is near -1 or 1 in the column's own units, and the plain
#' fit can stop at a point where its gradient test passes. Measured with
#' `autoscale = FALSE` on `y ~ 1 + (1 + x | g)` and `y ~ x + (1 + x | g)`,
#' x = c0 + s z with c0 from 0.1 to 1000, a calendar year and a 0/1
#' column on a level, gaussian and poisson, 1600 fits the spread rule
#' leaves alone:
#' 0 of 100 short at
#' a ratio below 1.8, 1 of 200 at 1.8 to 2.5 (2.09, 5.3 units), and up
#' to 82 percent at 40 and above, by up to 213 units, most of them with
#' no warning. On that one `us()` slope, `autoscale = TRUE` was within
#' 1e-3 on 1599 of them. While it only rescaled, it was short itself on
#' two random slopes, nested terms, `cs()`, `gr(by =)` and a
#' factor-by-numeric column; it now
#' centers the slope (autoscale_center_block()). The ratio is over what
#' the term's columns that do not qualify leave of the column
#' (autoscale_center_on()), so a year on the treated rows engages too.
#' A short fit needs a large column too: none of the 620 with a root
#' mean square below 2 was short, at ratios up to 15, but the ratio
#' alone decides,
#' as `autoscale_slope_sd` decides alone on the other side: a root mean
#' square is in x's units, and the ratio is not.
#'
#' @noRd
autoscale_slope_ratio <- 2

#' The plan the fit runs with, or `NULL` for a plain fit.
#' `autoscale = TRUE` plans every qualifying column and `FALSE` none.
#' The default, `NULL`, plans them only when a column carrying a random
#' slope is spread below `autoscale_slope_sd` or is far from 0 against
#' its spread (`autoscale_slope_ratio`), or a column is spread
#' below `autoscale_small_sd` AND its coefficient is an outer parameter:
#' under `REML = TRUE` or `profile = TRUE` the `mu` coefficients are
#' integrated by the inner Newton solver, which measured nearly
#' scale-free: at spread 1e-6 the plain fit was within 9.6e-7 units of
#' autoscale on all 48 such fits (within 1e-9 on 45), against up to 202
#' units short under ML. Such a column alone leaves the fit bit for bit
#' where it was.
#'
#' @noRd
autoscale_decide <- function(frame, control, REML, robust = FALSE) {
  ask <- control[["autoscale"]]
  if (isFALSE(ask)) return(NULL)
  # the fixed columns' centering is a least-squares fit on the design,
  # paid only by a fit that runs the pre-fit; the decision reads the sd
  plan <- autoscale_plan(frame, base = FALSE, robust = robust)
  finish <- function(plan) {
    for (key in names(plan)) {
      if (length(plan[[key]]$cols)) {
        plan[[key]] <- autoscale_plan_base(plan[[key]],
                                           frame[["linpreds"]][[key]])
      }
    }
    plan
  }
  if (is.null(plan)) return(NULL)
  if (isTRUE(ask)) return(finish(plan))
  inner_beta <- isTRUE(REML) || isTRUE(control[["profile"]])
  small <- vapply(plan, function(pl) {
    x_small <- !(inner_beta && identical(pl$par, "beta")) &&
      any(pl$scale < autoscale_small_sd)
    # a slope's theta is outer under REML and profile too
    # the spread about the mean, not the scale (autoscale_block_cols())
    z_small <- any(vapply(pl$z, function(zz) {
      isTRUE(zz$spread < autoscale_slope_sd) ||
        isTRUE(zz$ratio > autoscale_slope_ratio)
    }, NA))
    x_small || z_small
  }, NA)
  if (any(small)) finish(plan)
}

#' Standardized copy of the frame: only the planned X columns change.
#'
#' @noRd
autoscale_frame <- function(frame, plan) {
  for (key in names(plan)) {
    pl <- plan[[key]]
    if (length(pl$cols)) {
      X <- frame[["linpreds"]][[key]]$X
      Xs <- if (is.null(pl$cmat)) {
        sweep(X[, pl$cols, drop = FALSE], 2, pl$center)
      } else {
        X[, pl$cols, drop = FALSE] -
          as.matrix(X[, pl$base, drop = FALSE]) %*% pl$cmat
      }
      X[, pl$cols] <- sweep(Xs, 2, pl$scale, "/")
      frame[["linpreds"]][[key]]$X <- X
    }
    for (zz in pl$z) {
      Z <- frame[["linpreds"]][[key]]$Z
      Zk <- Z[, zz$zcols, drop = FALSE]
      # the columns a slope is centered on are never planned, so they
      # are still the user's here
      for (j in seq_along(zz$center$coef)) {
        Zk <- Zk - zz$center$coef[j] * Z[, zz$center$zcols[[j]], drop = FALSE]
      }
      Z[, zz$zcols] <- Zk / zz$scale
      frame[["linpreds"]][[key]]$Z <- Z
    }
  }
  frame
}

#' Map a parameter list between the parameterizations. Column j scaled
#' as `(x - c_j)/s_j` gives scaled coefficient `b_j * s_j`, and the
#' linpred intercept absorbs `sum_j b_j * c_j` (`c_j` is zero without an
#' intercept, so absorption vanishes there). A random slope scaled with
#' its column (`pl$z`) moves its effects by its own factor and its log
#' standard deviation by the log of it; a block whose slopes are centered
#' as well maps as a whole (autoscale_map_block()). Every other `theta`,
#' `b` and extra is
#' untouched: those column changes leave them identical at the optimum.
#'
#' @noRd
autoscale_map <- function(pars, plan, to = c("original", "scaled")) {
  to <- match.arg(to)
  done <- integer(0)
  for (pl in plan) {
    for (zz in pl$z) {
      cb <- zz$cblock
      if (!is.null(cb)) {
        if (!cb$id %in% done) pars <- autoscale_map_block(pars, cb, to)
        done <- c(done, cb$id)
        next
      }
      sg <- if (to == "scaled") 1 else -1
      if (!is.null(pars[["theta"]])) {
        pars[["theta"]][zz$theta] <- pars[["theta"]][zz$theta] +
          sg * log(zz$scale)
      }
      if (length(pars[["b"]]) && length(zz$bcols)) {
        pars[["b"]][zz$bcols] <- pars[["b"]][zz$bcols] * zz$scale^sg
      }
    }
    if (!length(pl$cols)) next
    p <- pars[[pl$par]]
    j <- pl$idx[pl$cols]
    if (!is.null(pl$cmat)) {
      # the columns the planned ones are centered on absorb the shift
      jb <- pl$idx[pl$base]
      if (to == "scaled") {
        p[jb] <- p[jb] + drop(pl$cmat %*% p[j])
        p[j] <- p[j] * pl$scale
      } else {
        p[j] <- p[j] / pl$scale
        p[jb] <- p[jb] - drop(pl$cmat %*% p[j])
      }
      pars[[pl$par]] <- p
      next
    }
    if (to == "scaled") {
      shift <- sum(p[j] * pl$center)
      p[j] <- p[j] * pl$scale
      if (!is.na(pl$icpt)) {
        p[pl$idx[pl$icpt]] <- p[pl$idx[pl$icpt]] + shift
      }
    } else {
      p[j] <- p[j] / pl$scale
      if (!is.na(pl$icpt)) {
        p[pl$idx[pl$icpt]] <- p[pl$idx[pl$icpt]] - sum(p[j] * pl$center)
      }
    }
    pars[[pl$par]] <- p
  }
  pars
}

#' autoscale_map() for a block whose slopes are centered
#' (autoscale_center_block()): `Sigma = T Sigma' T'` and `b = T b'` per
#' level toward the user's parameterization, the inverse of `T` toward
#' the pre-fit's. Exact up to rounding, because the block's structure
#' holds every positive definite `Sigma`.
#'
#' @noRd
autoscale_map_block <- function(pars, cb, to) {
  Tm <- if (to == "original") cb$T else solve(cb$T)
  th <- pars[["theta"]]
  if (!is.null(th)) {
    M <- autoscale_theta_root(th[cb$theta], cb$kind, cb$dim)
    pars[["theta"]][cb$theta] <- autoscale_root_theta(Tm %*% M, cb$kind,
                                                      cb$dim)
  }
  if (length(pars[["b"]])) {
    B <- matrix(pars[["b"]][cb$bidx], nrow = cb$dim)
    pars[["b"]][cb$bidx] <- as.numeric(Tm %*% B)
  }
  pars
}

#' Blocks of the outer parameters in which a random-effect block whose
#' slope lies near its intercept's span has its covariance well
#' conditioned, for reparam_basis(): `pos`, the block's `theta` in the
#' outer vector `pn`, and `M`, the Jacobian of the user's `theta` in the
#' centered one (autoscale_center_block()) at `theta` (the whole
#' template vector), with its inverse `Mi`. An empty list where no block
#' qualifies.
#'
#' In a calendar year's own units the correlation of a slope with its
#' intercept is near -1 and its parameter far out (-1047 on a year with
#' sd 3), where the outer Hessian has no digits along it: the
#' standard-error check called it flat, its standard error was NaN, the
#' sds' were 19 percent low, and the fixed intercept's 0.6 percent, on a
#' fit at the maximum of the same model whose centered twin gives them
#' all. Along the columns of `M` the curvature is
#' the centered fit's. A block qualifies where a centered column's ratio
#' is above autoscale_slope_ratio, the rule that engages the pre-fit,
#' whether or not the fit ran one: the coordinates change only what
#' rounding costs, so they are the same for every fit of the model.
#'
#' `M` is a central difference with a step of 1e-6 in the centered
#' coordinates, where every parameter is of order one; any invertible
#' `M` gives the same covariance, and this one only has to condition it.
#'
#' @noRd
autoscale_re_basis <- function(frame, pn, theta) {
  plan <- autoscale_plan(frame, base = FALSE)
  off <- which(pn == "theta")
  keep <- seq_along(frame[["par_template"]][["theta"]])
  mapped <- frame[["map"]][["theta"]]
  if (!is.null(mapped)) keep <- which(!is.na(mapped))
  if (!length(plan) || length(off) != length(keep) ||
        length(theta) != length(frame[["par_template"]][["theta"]])) {
    return(list())
  }
  out <- list()
  done <- integer(0)
  for (pl in plan) {
    for (zz in pl$z) {
      cb <- zz$cblock
      if (is.null(cb) || cb$id %in% done) next
      far <- vapply(pl$z, function(e) {
        identical(e$cblock$id, cb$id) && !is.null(e$center) &&
          isTRUE(e$ratio > autoscale_slope_ratio)
      }, NA)
      if (!any(far)) next
      done <- c(done, cb$id)
      mp <- autoscale_block_maps(cb)
      J <- mp$jac(mp$to_c(theta[cb$theta]))
      Ji <- tryCatch(solve(J), error = keep_missing(NULL))
      if (is.null(Ji) || !all(is.finite(J)) || !all(is.finite(Ji))) next
      out[[length(out) + 1L]] <- c(list(pos = off[match(cb$theta, keep)],
                                        M = J, Mi = Ji), mp)
    }
  }
  out
}

#' The maps of a centered block's `theta` (autoscale_center_block()):
#' `to_raw` from the centered parameters to the user's, `to_c` back,
#' `jac`, the Jacobian of `to_raw` by central differences with a step of
#' 1e-6, where every centered parameter is of order one, and the map `T`.
#'
#' @noRd
autoscale_block_maps <- function(cb) {
  Ti <- solve(cb$T)
  to_raw <- function(v) {
    autoscale_root_theta(cb$T %*% autoscale_theta_root(v, cb$kind, cb$dim),
                         cb$kind, cb$dim)
  }
  to_c <- function(w) {
    autoscale_root_theta(Ti %*% autoscale_theta_root(w, cb$kind, cb$dim),
                         cb$kind, cb$dim)
  }
  jac <- function(v) {
    k <- length(v)
    vapply(seq_len(k), function(j) {
      e <- replace(numeric(k), j, 1e-6)
      (to_raw(v + e) - to_raw(v - e)) / 2e-6
    }, numeric(k))
  }
  list(to_raw = to_raw, to_c = to_c, jac = jac, T = cb$T)
}

#' The outer parameters as a function of the coordinates `q` that
#' fit_outer_hessian() differences in around `at`, where the fit has
#' blocks of autoscale_re_basis() (`U`, outer_re_basis()): each such
#' block's `theta` through its exact map from the centered coordinates,
#' every other parameter as `at + u q`. Its curvature is the centered
#' fit's: a linear step along the Jacobian is not enough, because a
#' correlation parameter at -6.4e5 (a nested year) moved by most of
#' itself over one step of 1e-3. `p(q)` the point, `grad(q, g)` the
#' gradient `g` at `p(q)` taken to `q`, `J` the Jacobian at `q = 0` and
#' `Ji` its inverse.
#'
#' @noRd
outer_re_coords <- function(U, at) {
  np <- length(at)
  u <- diag(U)
  blocks <- attr(U, "blocks")
  rec <- unlist(lapply(blocks, `[[`, "pos"))
  u[rec] <- 1
  tc <- lapply(blocks, function(b) b$to_c(at[b$pos]))
  J <- diag(u, np)
  for (i in seq_along(blocks)) {
    J[blocks[[i]]$pos, blocks[[i]]$pos] <- blocks[[i]]$jac(tc[[i]])
  }
  pt <- function(q) {
    p <- at + u * q
    for (i in seq_along(blocks)) {
      pos <- blocks[[i]]$pos
      p[pos] <- blocks[[i]]$to_raw(tc[[i]] + q[pos])
    }
    p
  }
  grad <- function(q, g) {
    out <- u * g
    for (i in seq_along(blocks)) {
      pos <- blocks[[i]]$pos
      out[pos] <- drop(crossprod(blocks[[i]]$jac(tc[[i]] + q[pos]), g[pos]))
    }
    out
  }
  list(p = pt, grad = grad, J = J, Ji = solve(J))
}

#' The outer Hessian along the whole basis `M` of reparam_basis() (its
#' columns over the parameters `free`), in the form
#' reparam_hessian_refined() gives (`H`, `E`, and `M` with
#' `p = p0 + M q` to first order), for the standard errors' and the
#' headroom's routes (se_reparam_cov(), headroom_reparam_hessian()).
#' Each covariance block of outer_re_basis() follows its exact map,
#' which a straight line through `M` cannot: a correlation parameter far
#' out leaves it within one step. Every other column, a fixed design's
#' among them, is a straight line, as reparam_hessian() takes it; the
#' differences are central with a step of 1e-3 and one Richardson
#' extrapolation. NULL where the fit has no such block, `p` is not its
#' point, or `free` leaves out part of a block.
#'
#' A first build took fit_outer_hessian()'s coordinates here, which have
#' no design block: on `y ~ x + I(x^2) + (1 + x | g)` with x a year the
#' route then refused the Hessian, and the tiers read the natural one, a
#' fixed-effect SE 2.75 times the twin's with no warning (seed 7) or NaN
#' with a false gradient warning (seed 8).
#'
#' @noRd
outer_re_hessian <- function(fit, p, free, M, step = 1e-3) {
  U <- outer_re_basis(fit)
  if (is.null(U) || !identical(unname(as.numeric(fit$opt$par)),
                               unname(as.numeric(p)))) {
    return(NULL)
  }
  # a fit with a centered tape: its curvature, in the centered
  # coordinates (prefit_outer_hessian())
  if (length(free) == length(p)) {
    h <- tryCatch(fit_outer_hessian(fit), error = keep_missing(NULL))
    if (isTRUE(h$centered) && all(is.finite(h$Hq)) && all(diag(h$Hq) > 0)) {
      return(list(H = h$Hq, E = h$Eq, M = h$J))
    }
  }
  blocks <- attr(U, "blocks")
  rec <- unlist(lapply(blocks, `[[`, "pos"))
  k <- length(free)
  if (!all(rec %in% free) || NCOL(M) != k || NROW(M) != length(p)) {
    return(NULL)
  }
  cols <- lapply(blocks, function(b) match(b$pos, free))
  lin <- setdiff(seq_len(k), unlist(cols))
  Ml <- M[, lin, drop = FALSE]
  tc <- lapply(blocks, function(b) b$to_c(p[b$pos]))
  pt <- function(q) {
    x <- p + drop(Ml %*% q[lin])
    for (i in seq_along(blocks)) {
      x[blocks[[i]]$pos] <- blocks[[i]]$to_raw(tc[[i]] + q[cols[[i]]])
    }
    x
  }
  gq <- function(q) {
    g <- tryCatch(se_quiet(as.numeric(fit$obj$gr(pt(q)))),
                  error = function(e) NULL)
    if (length(g) != length(p) || !all(is.finite(g))) return(NULL)
    out <- numeric(k)
    out[lin] <- drop(crossprod(Ml, g))
    for (i in seq_along(blocks)) {
      J <- blocks[[i]]$jac(tc[[i]] + q[cols[[i]]])
      out[cols[[i]]] <- drop(crossprod(J, g[blocks[[i]]$pos]))
    }
    out
  }
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  cd <- function(j, h) {
    e <- replace(numeric(k), j, h)
    a <- gq(e)
    b <- gq(-e)
    if (is.null(a) || is.null(b)) NULL else (a - b) / (2 * h)
  }
  H <- matrix(0, k, k)
  for (j in seq_len(k)) {
    c1 <- cd(j, step)
    c2 <- cd(j, 2 * step)
    if (is.null(c1) || is.null(c2)) return(NULL)
    H[, j] <- (4 * c1 - c2) / 3
  }
  # a direction that curves downward is no basis for these routes
  if (!all(is.finite(H)) || !all(diag(H) > 0)) return(NULL)
  Mq <- M
  for (i in seq_along(blocks)) {
    Mq[, cols[[i]]] <- 0
    Mq[blocks[[i]]$pos, cols[[i]]] <- blocks[[i]]$jac(tc[[i]])
  }
  list(H = (H + t(H)) / 2, E = abs(H - t(H)) / 2, M = Mq)
}

#' The coordinates the outer Hessian of a fit is differenced in where a
#' block's covariance is ill-conditioned in the user's parameterization
#' (autoscale_re_basis()): `U`, the Jacobian of the outer parameters in
#' them at the estimates, with the `par_units` on its diagonal and each
#' such block's Jacobian in its place, attribute `inv`, its inverse, and
#' attribute `blocks`, the blocks' maps (outer_re_coords()); `NULL`
#' where no block qualifies, which leaves every other fit's Hessian as
#' it was. Kept in the fit's cache for its estimates.
#'
#' @noRd
outer_re_basis <- function(fit) {
  th <- fit$estimates[["theta"]]
  p <- fit$opt$par
  np <- length(p)
  if (!length(th) || !np) return(NULL)
  hit <- if (is.environment(fit$cache)) fit$cache$re_basis
  if (!is.null(hit) && identical(hit$th, th) && identical(hit$pn, names(p))) {
    return(hit$U)
  }
  rb <- tryCatch(autoscale_re_basis(fit$frame, names(p), th),
                 error = keep_missing(list()))
  U <- NULL
  rb <- Filter(function(b) !anyNA(b$pos) && length(b$pos), rb)
  if (length(rb)) {
    u <- rep_len(fit$par_units %||% 1, np)
    U <- diag(u, np)
    Ui <- diag(1 / u, np)
    for (b in rb) {
      U[b$pos, b$pos] <- b$M
      Ui[b$pos, b$pos] <- b$Mi
    }
    attr(U, "inv") <- Ui
    attr(U, "blocks") <- rb
  }
  if (is.environment(fit$cache)) {
    fit$cache$re_basis <- list(th = th, pn = names(p), U = U)
  }
  U
}

#' Stage one of `frmtmb_control(autoscale = TRUE)`: fit the standardized
#' frame and return its optimum mapped back to the original
#' parameterization, as the warm-start template for the real fit. User
#' starts are translated into the scaled parameterization so they mean
#' the same model.
#'
#' @noRd
autoscale_prefit <- function(spec, frame, bform, cl, REML, start,
                             control, lower, upper, prior, quadrature,
                             plan) {
  ctl <- control
  ctl$autoscale <- FALSE
  # the caller times and reports this whole stage as one "autoscale
  # pre-fit" line; a nested copy of every stage line would only
  # interleave with the fit that is actually reported
  ctl$verbose <- FALSE
  # the jittered starts of a mixture run once, in the fit that is
  # reported, where their warning is heard; in the pre-fit they ran
  # twice and the warning was muffled (mixture_starts())
  ctl$starts <- 0L
  if (!is.null(start)) {
    # through make_start(), so a partially NAMED start leaves the
    # entries it does not address at the defaults the pre-fit would
    # otherwise have used, rather than at zero
    full <- make_start(frame, start)
    full <- autoscale_map(full, plan, "scaled")
    # theta and b too: a random slope scaled with its column moves them
    for (nm in intersect(names(start), c("beta", "betad", "theta", "b"))) {
      start[[nm]] <- unname(full[[nm]])
    }
  }
  # The pre-fit only supplies a starting point, and the fit that follows
  # re-derives every check on the model the user wrote, so its warnings
  # would be duplicates. They used to be worse: a bound on the Intercept
  # binds on the CENTERED intercept here and not in the model, and the
  # pre-fit then warned "Large maximum absolute gradient" on a fit that
  # converged cleanly. grad_verdict() no longer counts a gradient
  # component a bound holds in place, so that case is gone at its source
  # and the muffling stays only for the duplication. What the outcome
  # means for the reported
  # fit is decided by autoscale_prefit_verdict(), so an error is
  # returned rather than raised.
  sfit <- tryCatch(withCallingHandlers(
    fit_assembled(spec, autoscale_frame(frame, plan), bform, cl,
                  REML = REML, start = start, control = ctl,
                  se = FALSE, lower = lower, upper = upper,
                  prior = prior, quadrature = quadrature),
    warning = function(w) invokeRestart("muffleWarning")),
    error = keep_missing(identity))
  if (inherits(sfit, "error")) return(list(error = sfit))
  list(template = autoscale_map(sfit$estimates, plan, "original"),
       converged = autoscale_prefit_converged(sfit),
       message = sfit$opt$message,
       # kept for the reported point and its curvature (autoscale_route_b())
       fit = sfit)
}

#' Whether a pre-fit reached a point a reported fit may start from.
#'
#' A pre-fit that did not converge IN ITS COEFFICIENTS poisons the fit
#' it seeds. On a completely separated bernoulli fit the pre-fit ran its
#' coefficients to 1e4 to 4.5e5 with code 1 and a gradient of 1e-250;
#' the reported fit then started there, stopped at once with code 0 and
#' said nothing, where autoscale = FALSE warned.
#'
#' A pre-fit whose only trouble is a variance component on its boundary
#' is different: a random slope with no slope variance stops with code 1
#' and a correlation parameter running off, and it is still the right
#' start. Rejecting it on the code alone cost 25.1 log-likelihood units
#' at a spread of 1e-6. So the test is on the coefficient block of the
#' outer Hessian (`beta`, `betad`): it must be finite and positive
#' definite with a reciprocal condition number above 1e-4. Measured on
#' standardized pre-fits: that ratio is at
#' most 3.4e-7, or an eigenvalue is not positive, on all 19 separated
#' fits that returned, and at least 0.041 on all 21 healthy and
#' boundary-variance fits. The block is the whole Hessian when the
#' pre-fit converged with code 0, which is the common case.
#'
#' @noRd
autoscale_prefit_converged <- function(sfit) {
  op <- sfit$opt
  if (!is.finite(op$objective) || !all(is.finite(op$par))) return(FALSE)
  if (!length(op$par)) return(identical(as.integer(op$convergence), 0L))
  # in the pre-fit's own optimizer units, as autoscale_fit_sound() reads
  # a fit: a smooth's null-space column has a small spread in brms's
  # basis (smooth_fx_units()), and in raw units its coefficient alone
  # put the block's condition ratio under the cutoff
  u <- sfit$par_units %||% rep(1, length(op$par))
  H <- tryCatch(stats::optimHess(op$par / u,
                                 function(q) sfit$obj$fn(q * u),
                                 function(q) sfit$obj$gr(q * u) * u),
                error = function(e) NULL)
  if (is.null(H) || !all(is.finite(H))) return(FALSE)
  pd <- function(M) {
    ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values
    all(ev > 0) && min(ev) / max(ev) > 1e-4
  }
  if (identical(as.integer(op$convergence), 0L) && pd(H)) return(TRUE)
  cb <- names(op$par) %in% c("beta", "betad")
  any(cb) && pd(H[cb, cb, drop = FALSE])
}

#' A finished fit that is a verified optimum: code 0, and an outer
#' Hessian, taken in the fit's natural units (`par_units`, as
#' autoscale_sdreport() takes it), that is finite and positive definite
#' with a reciprocal condition number above 1e-8. A separated or
#' otherwise flat fit fails the Hessian test.
#'
#' @noRd
autoscale_fit_sound <- function(fit) {
  op <- fit$opt
  if (!identical(as.integer(op$convergence), 0L)) return(FALSE)
  if (!length(op$par)) return(TRUE)
  u <- fit$par_units %||% rep(1, length(op$par))
  H <- tryCatch(stats::optimHess(op$par / u,
                                 function(q) fit$obj$fn(q * u),
                                 function(q) fit$obj$gr(q * u) * u),
                error = function(e) NULL)
  if (is.null(H) || !all(is.finite(H))) return(FALSE)
  ev <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
  all(ev > 0) && min(ev) / max(ev) > 1e-8
}

#' A finished fit that its own convergence check, taken at fit time in
#' its own coordinates, called a stop at a boundary (se_boundary_stop()):
#' every standard error it loses is a boundary one, a Newton step with
#' the boundary held gains at most `grad_tol`, and nothing else warned;
#' and what it loses is a boundary of the user's coordinates too: the
#' correlation of a two-dimensional `us()` block (a covariance is singular
#' in both or in neither), or a covariance parameter of a block the
#' centering `plan` leaves alone, whose map is at most a shift. The value
#' carries its largest gradient in its own units as attribute `grad` and
#' the standard-error analysis as `se` (prefit_cov_boundary()), with each
#' lost parameter's `kind`.
#'
#' Without the second, a flat `s(w)` beside a year slope, whose sd is at
#' zero, kept the user's tape, and 4 of 8 such fits at the maximum warned
#' that they had stopped short, from gradients of rounding up to 8e4.
#'
#' A random slope proportional to its intercept on a year column stops
#' with the correlation at 1 in the centered coordinates, at code 1 and
#' with one eigenvalue of its curvature at -1.3e-3 to -4.7e-5, so it is
#' never a verified optimum (autoscale_fit_sound()). The standardized
#' twin of that fit gives the boundary message and no warning, and this
#' is the same check on the same point.
#'
#' @noRd
autoscale_fit_boundary <- function(fit, plan = NULL) {
  cc <- fit$cache
  if (!is.environment(cc) || length(cc$conv_classes) ||
        !length(fit$opt$par)) {
    return(FALSE)
  }
  gv <- tryCatch(as.numeric(fit_outer_gr(fit)), error = keep_missing(NULL))
  if (length(gv) != length(fit$opt$par) || !all(is.finite(gv))) {
    return(FALSE)
  }
  g <- max(abs(gv * (fit$par_units %||% 1)))
  # what the Newton step still gains decides, as in the check itself: at a
  # correlation of 1 a gradient above grad_tol left 1e-8 to 3e-6 of
  # log-likelihood, and refusing it by its size sent the fit back to the
  # user's tape, whose noise it then warned of
  room <- tryCatch(conv_headroom(fit, gv), error = keep_missing(NA_real_))
  if (!isTRUE(room <= (fit$control$grad_tol %||% 1e-3))) return(FALSE)
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = keep_missing(NULL))
  lost <- an$lost
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  cor2 <- unlist(lapply(fit$frame[["re_blocks"]] %||% list(), function(bk) {
    if (identical(bk[["covstruct"]], "us") && isTRUE(bk[["dim"]] == 2L)) {
      om$names[thpos[bk[["theta_idx"]][3L]]]
    }
  }))
  # the parameters of the blocks the plan does not center
  inside <- unlist(lapply(plan, function(pl) {
    lapply(pl$z, function(zz) zz$cblock$theta)
  }))
  alone <- if (length(plan) && is.null(fit$frame[["map"]][["theta"]])) {
    om$names[thpos[setdiff(seq_along(thpos), inside)]]
  }
  k <- length(fit$opt$par)
  if (!length(lost) || !all(lost == "boundary") ||
        !all(names(lost) %in% c(cor2, alone)) ||
        !identical(dim(an$V), c(k, k))) {
    return(FALSE)
  }
  kind <- (cc$se_boundary_kind %||% character(0))[names(lost)]
  kind[is.na(kind) | names(lost) %in% cor2] <- "limit"
  structure(TRUE, grad = g,
            se = list(V = an$V, lost = lost,
                      kind = stats::setNames(as.character(kind), names(lost)),
                      cor = names(lost) %in% cor2))
}

#' Whether the reported fit may start from the pre-fit: `TRUE`, `FALSE`
#' (fit as `autoscale = FALSE` does), or `"choose"`. The default
#' (`autoscale = NULL`) was not asked for, so a pre-fit that errors is
#' dropped and the fit runs exactly as `autoscale = FALSE` runs it, and
#' one that did not converge is `"choose"`, settled by
#' autoscale_choose(). `autoscale = TRUE` was asked for, so its error
#' stands, naming `autoscale = FALSE` as a remedy, and a pre-fit that
#' did not converge still seeds the fit, with a warning.
#'
#' @noRd
autoscale_prefit_verdict <- function(pre, control, vb = 0L) {
  asked <- isTRUE(control[["autoscale"]])
  if (!is.null(pre$error)) {
    msg <- conditionMessage(pre$error)
    if (asked) {
      frm_stop(msg, ". This happened in the autoscale pre-fit, the ",
               "standardized copy of the model; ",
               "frmtmb_control(autoscale = FALSE) fits the model as ",
               "written", call. = FALSE,
               class = c("frmtmb_autoscale_prefit_error",
                         "frmtmb_fit_error"))
    }
    if (vb) vb_say("autoscale pre-fit failed (", msg, "); fitting without it")
    return(FALSE)
  }
  if (isTRUE(pre$converged)) return(TRUE)
  if (asked) {
    frm_warning("The autoscale pre-fit did not converge (", pre$message,
                "), and the fit starts from where it stopped. ",
                "frmtmb_control(autoscale = FALSE) fits the model ",
                "without it", call. = FALSE)
    return(TRUE)
  }
  if (vb) {
    vb_say("autoscale pre-fit did not converge (", pre$message,
           "); fitting both from it and without it")
  }
  "choose"
}

#' Under the default, a pre-fit that did not converge cleanly may still
#' be the right start or may be poison, and the pre-fit alone cannot
#' tell which. A completely separated fit and a skew-normal `alpha` on a
#' 1e-6 column both leave a flat coefficient direction; seeding the
#' first hid the separation, and refusing the second lost up to 14.46
#' log-likelihood units that seeding recovers.
#' So the fit is run both ways and the
#' seeded one is reported only if its objective is lower AND either it
#' warns at least as often as the plain one, not counting the plain
#' fit's warnings that it did not converge, or it is a verified optimum
#' (autoscale_fit_sound()). Those were counted for the plain fit up to
#' 0.85.0: on `y ~ x + I(x^2) + (1 + x | g)` with x a
#' year the plain fit's correct gradient warning kept it, 14.3
#' log-likelihood units short, over the seeded fit at the maximum, which
#' a raw quadratic in a year never lets autoscale_fit_sound() call sound
#' The second clause is for the skew-normal
#' case: there the plain fit's only warning is about its own stall,
#' 9.6 to 14.5 units short, and the seeded fit is a clean optimum. A
#' separated fit is never sound, so it keeps the plain fit and its
#' warning. The reported fit's own warnings and messages are replayed, and
#' only those: a message such as the restart's `frmtmb_cert_moved`
#' reports a point of the fit it came from. The seeded fit says where the
#' model's start came from, as the plain fit does (fit_assembled()). Only
#' a questionable pre-fit pays for the two extra fits.
#'
#' @noRd
autoscale_choose <- function(run, control, template, vb = 0L) {
  capture <- function(expr) {
    got <- new.env(parent = emptyenv())
    got$w <- list()
    got$m <- list()
    v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
      warning = function(x) {
        got$w[[length(got$w) + 1L]] <- x
        invokeRestart("muffleWarning")
      },
      message = function(x) {
        got$m[[length(got$m) + 1L]] <- x
        invokeRestart("muffleMessage")
      })
    list(value = v, warnings = got$w, messages = got$m,
         error = inherits(v, "error"))
  }
  plain <- capture(run(utils::modifyList(control, list(autoscale = FALSE)),
                       NULL))
  seeded <- capture(run(control, template))
  obj <- function(r) if (r$error) Inf else r$value$opt$objective
  tol <- 1e-8 * max(1, abs(obj(plain)[is.finite(obj(plain))]))
  # A mixture's jittered starts can leave a higher point on purpose
  # (mixture_starts() leaves a step function for a proper maximum), so
  # when they ran, the tier of the point kept decides before the
  # objective; comparing objectives alone handed the step function back
  tier <- function(r) {
    ms <- if (!r$error) r$value$opt$mixture_starts
    if (is.null(ms) || is.na(ms["tier"])) NA_real_ else ms[["tier"]]
  }
  tp <- tier(plain)
  ts <- tier(seeded)
  # the plain fit's warnings that it did not reach its own maximum are not
  # counted for it: they say it stopped short, which the lower objective
  # of the seeded fit already says
  n_plain <- sum(!vapply(plain$warnings, cert_has_reason, NA,
                         reasons = c("code", "gradient",
                                     "gradient_nonfinite")))
  pick_seeded <- if (!is.na(tp) || !is.na(ts)) {
    !is.na(ts) && (is.na(tp) || ts < tp ||
                     (ts == tp && obj(seeded) < obj(plain) - tol))
  } else {
    !seeded$error &&
      (plain$error || (obj(seeded) < obj(plain) - tol &&
                         (length(seeded$warnings) >= n_plain ||
                            (!length(seeded$warnings) &&
                               autoscale_fit_sound(seeded$value)))))
  }
  chosen <- if (pick_seeded) seeded else plain
  # replayed as the condition objects they were, class and call kept
  for (x in chosen$messages) frm_message(x)
  if (vb) {
    vb_say("kept the fit ", if (pick_seeded) "from the pre-fit" else
             "without the pre-fit")
  }
  for (x in chosen$warnings) frm_warning(x)
  if (chosen$error) frm_stop(chosen$value)
  chosen$value
}

#' The starts of a default fit with a random slope centered exactly
#' (autoscale_center_block(), at any ratio), or NULL: `engaged` (whether
#' the default's own route, autoscale_decide(), runs the pre-fit), `ms`,
#' the plan centered on the mean and scaled by the sd, and `rob`, the plan
#' centered on the median and scaled by the median absolute deviation
#' (autoscale_center_bulk()), NULL where it is `ms`. Only under the
#' default, and not under quadrature or importance sampling, whose
#' objectives the pre-fit does not take.
#'
#' @noRd
autoscale_starts_plans <- function(frame, control, REML, quadrature, n_imp,
                                   ascale) {
  if (!is.null(control[["autoscale"]]) || isTRUE(quadrature) ||
        n_imp > 0L) {
    return(NULL)
  }
  ctl <- utils::modifyList(control, list(autoscale = TRUE))
  ms <- tryCatch(autoscale_decide(frame, ctl, REML), error = keep_missing(NULL))
  centered <- unlist(lapply(ms, function(pl) {
    vapply(pl$z, function(zz) !is.null(zz$cblock), NA)
  }))
  if (!any(centered)) return(NULL)
  rob <- tryCatch(autoscale_decide(frame, ctl, REML, robust = TRUE),
                  error = keep_missing(NULL))
  if (identical(rob, ms)) rob <- NULL
  list(engaged = !is.null(ascale), ms = ms, rob = rob)
}

#' A default fit with a random slope centered exactly, from each of its
#' starts (autoscale_starts_plans()), the highest maximum kept.
#'
#' The likelihood of a random slope on a column far from 0 can have more
#' than one maximum, and which one a fit reaches depends on the
#' coordinates it starts in, so no rule on the column decides it. On a
#' dose of 5 + 0.1 z with 3 of 300 rows at 50, the default stopped at a
#' maximum with the slope's sd near 0 on 29 of 40 seeds, up to 35.2
#' log-likelihood units below one that a fit centered on the median
#' reaches, and that fit was itself short on 12 of 40; a calendar year
#' with more than half its rows 0 stopped up to 1.0 short where the fit
#' centered on the mean did not. Against the best of four fits of the same
#' model (the plain fit, the default, and the fits on the column
#' standardized by its mean and sd and by its median and mad), the default
#' was short by more than 1e-3 on 70 of 240 fits of a sweep of such
#' columns and on 57 of 120 of three outlier and zero-block designs; with
#' the starts, on 21 (16 of them a slope with no intercept, which has no
#' exact centering) and 2. Of the 256 fits whose own start won, 251 were
#' the single fit's bit for bit; the other 5 take the boundary route
#' (autoscale_fit_boundary()), with log-likelihoods within 1.9e-9. The
#' cost is a median of 3.0 times the
#' single fit's time, at worst 5.7 over fits of 0.05 seconds or more, at
#' the same memory.
#'
#' The default's own route runs first and stands unless another start
#' ends lower than it by more than `grad_tol`, the convergence check's
#' own gain in log-likelihood, and, as autoscale_choose() asks, warns at
#' least as often or is a verified optimum. The other starts: the plain
#' fit where the default's route runs the pre-fit, the fit from the
#' pre-fit centered on the mean where it does not, and the fit from the
#' pre-fit centered on the median. Where another start is kept, the gap
#' is a proof that the default's route stopped short, and a message says
#' so (class `frmtmb_cert_moved`).
#'
#' @noRd
autoscale_starts <- function(run, prefit, control, st, vb = 0L) {
  t0 <- vb_now()
  old <- autoscale_capture(run(control, NULL, own = TRUE))
  tol <- control[["grad_tol"]] %||% 1e-3
  # a start is kept only where it ends below this, so one that does not is
  # not checked. A boundary fit's rivals are read on the centered tape,
  # after their runs
  at_pre <- !old$error && !is.null(old$value$opt$prefit_point)
  bnd <- at_pre && isTRUE(old$value$opt$prefit_point$boundary)
  beat <- if (!old$error && !bnd) old$value$opt$objective - tol
  if (isTRUE(is.na(beat))) beat <- NULL
  seeded <- function(plan) {
    pre <- prefit(plan)
    if (!is.null(pre$error) || is.null(pre$template)) return(NULL)
    autoscale_capture(run(control, pre$template, beat = beat))
  }
  cand <- list()
  if (st$engaged) {
    cand$raw <- autoscale_capture(
      run(utils::modifyList(control, list(autoscale = FALSE)), NULL,
          beat = beat))
  } else {
    cand$mean <- seeded(st$ms)
  }
  if (!is.null(st$rob)) cand$median <- seeded(st$rob)
  cand <- Filter(Negate(is.null), cand)
  # a fit reported at a pre-fit's optimum carries the centered
  # tape's value; another start's objective is the user's tape's, which
  # near a singular covariance read up to 1.9e-3 above its point's value
  # on the centered tape, more than grad_tol. So each is read on the
  # centered tape too (autoscale_centered_value()). One that cannot be
  # read there is not kept: its own value is on the other scale, and a
  # gain on that scale is no proof that the default's fit stopped short
  if (at_pre) {
    cand <- lapply(cand, function(r) {
      if (!r$error && (is.null(beat) || r$value$opt$objective < beat)) {
        r$cobj <- autoscale_centered_value(r$value)
      }
      r
    })
  }
  obj <- function(r) {
    v <- if (r$error) Inf else r$cobj %||% r$value$opt$objective
    if (is.na(v)) Inf else v
  }
  n_old <- sum(!vapply(old$warnings, cert_has_reason, NA,
                       reasons = c("code", "gradient", "gradient_nonfinite")))
  ok <- vapply(cand, function(r) {
    !r$error && (old$error || (obj(r) < obj(old) - tol &&
      (length(r$warnings) >= n_old ||
         (!length(r$warnings) &&
            isTRUE(tryCatch(autoscale_fit_sound(r$value),
                            error = keep_missing(FALSE)))))))
  }, NA)
  chosen <- old
  who <- NULL
  if (any(ok)) {
    who <- names(cand)[ok][which.min(vapply(cand[ok], obj, 0))]
    chosen <- cand[[who]]
  }
  for (x in chosen$messages) frm_message(x)
  if (!is.null(who) && !old$error) {
    from <- c(raw = "in the model's own coordinates",
              mean = "centered on the mean of the slope's column",
              median = "centered on the median of the slope's column")
    cert_say("The fit from the start ", from[[who]], " reached a ",
                "maximum ", format(obj(old) - obj(chosen), digits = 3),
                " log-likelihood units above the default's own start, so ",
                "the likelihood has more than one maximum here; the higher ",
                "one is reported", cert = "autoscale_starts")
  }
  # timed, as every stage line after the opening one is
  if (vb) {
    vb_stage("autoscale starts", t0,
             paste0(length(cand) + 1L, " starts, kept ",
                    if (is.null(who)) "the default's" else who))
  }
  for (x in chosen$warnings) frm_warning(x)
  if (chosen$error) frm_stop(chosen$value)
  out <- chosen$value
  # another start's fit has not had its standard-error check (fit_assembled())
  if (!is.null(who)) attr(out, "autoscale_start") <- TRUE
  out
}

#' The value of `expr` with its warnings and messages held, or its error
#' (autoscale_starts()).
#'
#' @noRd
autoscale_capture <- function(expr) {
  got <- new.env(parent = emptyenv())
  got$w <- list()
  got$m <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      got$w[[length(got$w) + 1L]] <- x
      invokeRestart("muffleWarning")
    },
    message = function(x) {
      got$m[[length(got$m) + 1L]] <- x
      invokeRestart("muffleMessage")
    })
  list(value = v, warnings = got$w, messages = got$m,
       error = inherits(v, "error"))
}

#' A fit's objective at its point read on its centered tape
#' (centered_tape()), on the user's scale: under REML less log |det A| of
#' the integrated beta's map (autoscale_reml_logdet()). NA where there is
#' no centered tape (autoscale_starts()). The tape is not kept with the
#' fit, as at the end of fit_assembled().
#'
#' @noRd
autoscale_centered_value <- function(fit) {
  v <- tryCatch({
    ct <- centered_tape(fit)
    as.numeric(ct$obj$fn(ct$pc)) -
      if (isTRUE(fit$REML)) ct$ldA else 0
  }, error = keep_missing(NA_real_))
  if (is.environment(fit$cache)) {
    rm(list = intersect("centered_tape", ls(fit$cache)), envir = fit$cache)
  }
  if (length(v) == 1L && is.finite(v)) v else NA_real_
}

#' log |det A| of the linear map of an integrated beta (`beta = A
#' beta_c`) under `plan`, as centered_tape0() forms `A`; 0 where beta is
#' not integrated or has no entry. A REML criterion on the user's tape is
#' the centered one less this (measured: 1.164898 against 1.164898033 on
#' `y ~ x + (1 + x | g)`, x = 2000 + 3 z, at an interior maximum).
#'
#' @noRd
autoscale_reml_logdet <- function(est, plan) {
  nb <- length(est[["beta"]])
  if (!nb) return(0)
  A <- vapply(seq_len(nb), function(j) {
    e <- est
    e[["beta"]][] <- replace(numeric(nb), j, 1)
    as.numeric(autoscale_map(e, plan, "original")[["beta"]])
  }, numeric(nb))
  log(abs(det(matrix(A, nb, nb))))
}

#' sdreport() is handed the outer Hessian fit_outer_hessian() builds:
#' the AD Hessian without random effects, central differences of the
#' gradient with them.
#'
#' sdreport on the unscaled optimum needs two repairs when non-unit
#' autoscale units are in play: optimHess steps are absolute (far larger
#' than a 1e-6-magnitude coefficient, so the default outer Hessian is
#' NaN or garbage), and no solver can invert a Hessian whose scaled-in
#' condition number exceeds double precision. Both problems vanish in
#' the coordinates `q = par / unit`, the scaled problem, so compute the
#' Hessian there, hand its exact back-map to sdreport (keeping the
#' joint precision and `diag.cov.random` finite), and overwrite
#' `cov.fixed` with the exactly transformed well-conditioned inverse.
#'
#' @noRd
autoscale_sdreport <- function(fit, jp = needs_jp(fit)) {
  u <- fit$par_units
  # the fit-time check (se_check()) built this Hessian already; it is
  # reused only at the point it was taken. Otherwise it is built here,
  # at the cost sdreport() would pay for it, because sdr_rescue() needs
  # its noise to tell a row of noise from curvature
  hc <- if (is.environment(fit$cache)) fit$cache$hessian_fixed
  fresh <- function() {
    h <- tryCatch(fit_outer_hessian(fit), error = function(e) NULL)
    if (!is.null(h) && is.environment(fit$cache)) {
      fit$cache$hessian_fixed <- h
    }
    h
  }
  # the centered coordinates of an ill-conditioned covariance block
  # (outer_re_basis()), which fit_outer_hessian() differences along
  U <- outer_re_basis(fit)
  if ((is.null(u) || all(u == 1)) && is.null(U)) {
    at <- sdr_outer_point(fit$obj)
    if (is.null(hc) || !is.null(hc$Hq) || !identical(hc$at, at)) {
      hc <- if (length(at)) fresh()
    }
    H <- if (!is.null(hc) && is.null(hc$Hq) && identical(hc$at, at)) hc$H
    sdr <- gp_tape_scope(fit$frame, RTMB::sdreport(
      fit$obj, hessian.fixed = H, getJointPrecision = jp))
    return(sdr_rescue(fit, sdr_unwhiten(fit, sdr_name_joint(sdr, fit$obj)),
                      H))
  }
  obj <- fit$obj
  u <- u %||% rep(1, length(fit$opt$par))
  q0 <- fit$opt$par / u
  kept <- function(h) {
    !is.null(h$Hq) && identical(h$at, fit$opt$par) && identical(h$U, U)
  }
  if (!kept(hc)) hc <- fresh()
  # without the differences along U, the diagonal units' route
  if (!kept(hc)) U <- NULL
  Hq <- if (kept(hc)) hc$Hq else {
    stats::optimHess(q0, function(q) obj$fn(q * u),
                     function(q) obj$gr(q * u) * u)
  }
  # an AD Hessian is exact in natural units already, and sdr_rescue()
  # recognizes it there as the one the check kept; along U the natural
  # one is mapped back from the differences (fit_outer_hessian())
  Hn <- if ((!is.null(U) || isTRUE(hc$exact)) && identical(hc$Hq, Hq)) {
    hc$H
  } else {
    Hq / outer(u, u)
  }
  sdr <- gp_tape_scope(fit$frame, RTMB::sdreport(
    obj, par.fixed = fit$opt$par, hessian.fixed = Hn, getJointPrecision = jp))
  # the joint precision and the group effects' variances on the centered
  # tape, mapped exactly, are taken at their first reader (sdr_joint_of()):
  # a fit whose readers never ask for them does not pay for them
  # with the centered Hessian itself where Hn was mapped from it: J' Hn J
  # takes back the cancellation of the map, 2.5e-6 of the intercept's
  # variance at a year's sd of 0.01
  if (!is.null(U)) {
    sdr$joint_pending <- list(H = Hn, Hq = if (isTRUE(hc$centered) &&
                                                identical(hc$H, Hn)) hc$Hq)
  }
  Vq <- try(solve(Hq), silent = TRUE)
  if (!inherits(Vq, "try-error")) {
    V <- if (is.null(U)) Vq * outer(u, u) else hc$J %*% Vq %*% t(hc$J)
    dimnames(V) <- dimnames(sdr$cov.fixed)
    sdr$cov.fixed <- V
    sdr$pdHess <- !inherits(try(chol(Hq), silent = TRUE), "try-error")
  }
  # a fit with a centered tape keeps that covariance as its factor,
  # which the draws and the products of a prediction read: a solve() of
  # it in the column's units takes its digits (prefit_cov())
  pc <- if (!is.null(U)) {
    tryCatch(prefit_cov(fit, Hn), error = keep_missing(NULL))
  }
  if (!is.null(pc$root)) sdr$cov_fixed_root <- pc$root
  sdr_rescue(fit, sdr_unwhiten(fit, sdr_name_joint(sdr, obj)), Hn)
}

#' Name the joint precision when sdreport left it unnamed.
#'
#' TMB names the joint precision only when there is an outer parameter;
#' with none it returns the inner Hessian bare. That is a REML or
#' `profile = TRUE` fit whose family has no free dispersion (poisson,
#' bernoulli) and no random effect: every parameter is a `beta` and
#' inner. Every reader here finds its blocks by row name, so the bare
#' matrix killed `vcov()` with a `dimnames` error. With no outer
#' parameter the rows are exactly the inner parameters in order.
#'
#' @noRd
sdr_name_joint <- function(sdr, obj) {
  Q <- sdr$jointPrecision
  if (is.null(Q) || !is.null(rownames(Q))) return(sdr)
  nm <- names(obj$env$par)[obj$env$random]
  if (length(nm) == nrow(Q) && !length(sdr$par.fixed)) {
    dimnames(sdr$jointPrecision) <- list(nm, nm)
  }
  sdr
}

#' Natural magnitude per outer parameter of the warm-started unscaled
#' fit, aligned with `names(obj$par)`: `1/s_j` for the coefficient of a
#' column with sample SD `s_j`, 1 elsewhere. Multiplying the gradient by
#' these units reproduces the well-conditioned scaled-fit gradient.
#'
#' @noRd
autoscale_units <- function(frame, plan, par_names) {
  unit <- lapply(frame[["par_template"]], function(v) rep(1, length(v)))
  for (pl in plan) {
    if (length(pl$cols)) unit[[pl$par]][pl$idx[pl$cols]] <- 1 / pl$scale
  }
  out <- numeric(0)
  for (cp in unique(par_names)) {
    u <- unit[[cp]]
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      u <- u[-frame[["betad_fixed_idx"]]]
    }
    out <- c(out, u)
  }
  stopifnot(length(out) == length(par_names))
  out
}

#' Optimizer units for the null-space coefficients of the smooths:
#' `1/s_j` for a null-space column with sample SD `s_j`, 1 elsewhere,
#' aligned with `names(obj$par)`; `NULL` when the model has none.
#'
#' brms's basis (`diagonal.penalty = TRUE`, see the frame) gives these
#' columns a small spread, 0.13 to 0.16 on gamSim data, so their
#' coefficients are large. nlminb is not scale invariant, and in that
#' geometry it ran a smoothing SD that belongs at zero far down its log
#' scale, -90 where the old basis stopped at -8.5, until the outer
#' Hessian was singular and every fixed-effect standard error NaN: 17
#' of 140 gamSim fits against 3. The
#' reported coefficient stays brms's; only the steps the optimizer
#' takes, and the gradient its convergence check reads, are in unit-SD
#' coordinates, as autoscale's are.
#'
#' @noRd
smooth_fx_units <- function(frame, par_names) {
  unit <- lapply(frame[["par_template"]], function(v) rep(1, length(v)))
  hit <- FALSE
  for (lp in frame[["linpreds"]]) {
    X <- lp[["X"]]
    idx <- lp[["idx"]]
    if (is.null(X) || length(idx) != ncol(X)) next
    for (si in lp[["smooths"]] %||% list()) {
      for (j in si[["xf_idx"]] %||% integer(0)) {
        s <- stats::sd(as.numeric(X[, j]))
        if (!is.finite(s) || s <= 0) next
        unit[[lp[["par"]]]][idx[j]] <- 1 / s
        hit <- TRUE
      }
    }
  }
  if (!hit) return(NULL)
  out <- numeric(0)
  for (cp in unique(par_names)) {
    u <- unit[[cp]]
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      u <- u[-frame[["betad_fixed_idx"]]]
    }
    out <- c(out, u)
  }
  if (length(out) != length(par_names)) return(NULL)
  out
}

#' The unit of each linear predictor that is on the response's scale,
#' as a named vector over `frame$linpreds` keys; empty when none is.
#'
#' The `mu` of a location-scale family (`predictor_unit_families`) with
#' the identity link is in the units of the response, and its `sigma` is
#' the spread of what that `mu` leaves unexplained, in the same units.
#' The unit is that spread, measured before the fit as the sd of the
#' response (`log y` for the lognormal families) with `mu`'s fixed
#' design taken out (predictor_resid_sd()). It scales with the response
#' by construction. Every other predictor (a log or logit link, a
#' nonlinear parameter, a family with no `sigma`) is in units the
#' response's scale does not reach, and keeps 1.
#'
#' A mixture's components and an extension's family are left out. Their
#' likelihoods have several local maxima, and which one a fit reaches
#' follows its start and its path: with every `mu` with a `sigma` given
#' a unit, 68 fits of the eight suites ended at a lower maximum and 38
#' at a higher one, among them a `mixture(gaussian, gaussian)` that ran
#' a component's sigma to 0 (111 log-likelihood units lower) and
#' frmtmb.latent's hidden Markov models, which reached the optimum
#' `hmm_starts()` is tested to escape from.
#'
#' Without it a fit was not invariant to the units of the response. On
#' `y ~ x + (1 | g)` (20 groups of 5) with `y` in units 1e3 times
#' larger, 20 of 40 fits stopped short of lme4's maximum, by up to 0.67
#' log-likelihood units at optimizer code 0, and 4 of 40 (up to 0.82)
#' with `y` 1e3 times smaller. The group sd
#' started at 1 in the response's units, 1e-3 or 1e3 times the residual
#' sd, and nlminb stepped the mu coefficients in absolute units. Either
#' cure alone left 22 or 24 of the 40 short at 1e3; both together left
#' none: the sds start at the
#' unit (`unit_theta_start()`) and the mu coefficients are stepped in it
#' (`predictor_par_units()`).
#'
#' The unit is a power of two, so a residual spread between 0.71 and
#' 1.41 gives a unit of exactly 1 and the fit is the one 0.69.0 made,
#' and two data sets whose residuals spread alike get the same unit. It
#' does not make the fit of `y * 2^k` bitwise the scaled fit of `y`:
#' the log-scale parameters shift by `k log 2` and the objective by
#' `n k log 2`, neither exactly (13 of 30 fits followed the same path
#' to 1 ulp, 17 another).
#'
#' @noRd
predictor_units <- function(frame, fits = NULL) {
  out <- numeric(0)
  for (key in names(frame[["linpreds"]])) {
    u <- predictor_unit_of(frame, frame[["linpreds"]][[key]], fits[[key]])
    if (is.finite(u) && u > 0 && u != 1) out[[key]] <- u
  }
  out
}

#' The location-scale families whose `sigma` starts on the scale of
#' their identity-link `mu` (predictor_units()).
#'
#' huber() stays in although its fits stop short as often at unit 1 as
#' with a unit: its `k` is in units of sigma, so the unit does not
#' change it, and its Laplace objective jumps where a residual crosses
#' `k` (the inner Hessian is a step function), so a fit can stop on
#' either side of a jump. Without the unit, at y x 1e3 and 1e6 the fits
#' are 17 and 20 of 20 short, by up to 12.4; with it 11 and 10, by up to
#' 0.36.
#'
#' @noRd
predictor_unit_families <- c("gaussian", "student", "lognormal",
                             "shifted_lognormal", "hurdle_lognormal",
                             "skew_normal", "exgaussian", "asym_laplace",
                             "zero_inflated_asym_laplace", "huber",
                             "gen_extreme_value",
                             "quantile_elf")

#' One linear predictor's unit for predictor_units(), or 1.
#'
#' `fit` is the least-squares fit of predictor_unit_input()'s response
#' on this predictor (predictor_ls()), when make_start() has already
#' made it for the starting values (start_ls_plan()), so that the
#' design is solved once.
#'
#' @noRd
predictor_unit_of <- function(frame, lp, fit = NULL) {
  inp <- predictor_unit_input(frame, lp)
  if (is.null(inp)) return(1)
  if (is.null(fit)) {
    fit <- tryCatch(predictor_ls(lp, inp$z, inp$ok, inp$w),
                    error = function(e) NULL)
  }
  raw <- tryCatch(predictor_resid_sd(lp, inp$z, inp$ok, fit = fit),
                  error = function(e) NA)
  if (!is.finite(raw) || raw <= 0) return(1)
  u <- 2^round(log2(raw))
  if (is.finite(u) && u > 0) u else 1
}

#' The response a predictor's unit is measured on, for
#' predictor_unit_of(): `z` (the response on the scale of `mu`), the
#' rows `ok` that set it and their weights `w` (`NULL` without
#' weights); `NULL` when the predictor gets no unit.
#'
#' @noRd
predictor_unit_input <- function(frame, lp) {
  if (!is.null(lp[["constant"]]) || !is.null(lp[["equate"]]) ||
        !is.null(lp[["nl_body"]])) return(NULL)
  if (!identical(lp[["link"]]$name %||% "", "identity")) return(NULL)
  # Not a mixture component's mu<k>: a unit there fixed a measured
  # mixture scale case (0 short at every scale) but broke four files of
  # the mixture suite. A random intercept started at the residual
  # spread, which holds the components' separation, put test-v18's
  # group-level mixture in a multimodal inner problem (false
  # convergence, 111 lower); the rest were the precision of the stop
  if (!identical(lp[["dpar"]], "mu")) return(NULL)
  fam <- frame[["spec"]]$responses[[lp[["resp"]]]]$family
  fname <- fam[["family"]]
  if (!is.character(fname) || length(fname) != 1L ||
        !fname %in% predictor_unit_families) return(NULL)
  # The unit is the scale of an estimated sigma. A sigma held at a
  # constant (se(), or `sigma = 2` in the formula) gives the residual
  # scale itself, and the student fuzz specs with se() that stopped
  # without converging stopped elsewhere with a unit, 64.7 higher on one
  # (test-fuzz.R)
  sig <- Filter(function(l) {
    identical(l[["resp"]], lp[["resp"]]) && identical(l[["dpar"]], "sigma")
  }, frame[["linpreds"]])
  if (length(sig) != 1L || !is.null(sig[[1L]][["constant"]]) ||
        !is.null(sig[[1L]][["equate"]])) return(NULL)
  y <- frame[["y"]][[lp[["resp"]]]]
  if (!is.numeric(y) || !is.null(dim(y))) return(NULL)
  z <- predictor_scale_response(fname, y)
  # an imputed value is not data (response_observed())
  ok <- is.finite(z) & response_observed(frame, lp[["resp"]])
  # a row of weight 0 is not data, so it does not set the unit either:
  # zero weights and the subset they leave fit the same model, and with
  # the unit of the full response the two took different paths
  # (test-open-issues.R, lme4#880)
  w <- frame[["aterm_values"]][[lp[["resp"]]]][["weights"]]
  if (is.numeric(w) && length(w) == length(y)) {
    ok <- ok & w > 0
  } else {
    w <- NULL
  }
  list(z = z, ok = ok, w = w)
}

#' The response of a family with an identity-link `mu` on the scale that
#' `mu` is in, `NA` on a row that does not inform `mu`: log y for the
#' lognormal families, with the shift the shifted lognormal's own start
#' uses, only the positive rows of a hurdle, and only the nonzero rows
#' of a zero-inflated family, whose zeros the inflation explains.
#'
#' @noRd
predictor_scale_response <- function(fname, y) {
  switch(fname,
    lognormal = log(y),
    shifted_lognormal = log(y - min(y) / 2),
    hurdle_lognormal = ifelse(y > 0, log(y), NA_real_),
    zero_inflated_asym_laplace = ifelse(y != 0, y, NA_real_),
    y)
}

#' The spread of `z[ok]` with the predictor's fixed design (and offset)
#' taken out by least squares, for predictor_unit_of().
#'
#' The unit is the spread of what the model leaves to sigma and the
#' random effects, not of the response: `y = 1 + k x + b_g + e` has
#' `sd(y)` near `k`, and a unit that large left fits at lme4's maximum
#' at "false convergence (8)" with a warning (k = 1e4: 33 of 40).
#' Grouping
#' structure is not taken out; its variance stays in the residual,
#' which is the scale the group sds start at.
#'
#' The spread is the MAD of the residuals (`stats::mad()`, the sd for
#' normal residuals), so a few outliers do not set it: on student fits
#' of t(1) data the residuals' sd gave a unit of 64 against a scale
#' near 1, and one seed stopped 29.8 and 39.6 short. Where half the residuals or
#' more are equal,
#' the MAD is 0 and the sd is taken.
#'
#' A design with more than `cells` entries (`n * p`) is fitted on
#' evenly spaced rows up to that size: a spread from a few 1e5 rows is
#' within a percent, far inside the power of two it is rounded to.
#' Skipping the least squares there gave the raw spread of `y`, the
#' rule above, and a fit 101000 by 50 then ran to its evaluation limit about
#' 8.5e3 log-likelihood units short.
#'
#' A residual below 1e-10 of the response's magnitude is the rounding
#' of an exact fit, not a scale, and gives `NA` (no unit): test-
#' edgecases.R's constant response left residuals near 1e-16, a unit of
#' 2^-53, and a fit that stopped at code 0 where 0.69.0's ran on, both
#' toward a sigma of 0. So does
#' a design whose rows do not match the response's.
#'
#' With weights the least squares is weighted (predictor_ls()), the
#' estimate of `mu`'s coefficients that the likelihood weights ask for,
#' and the spread is of its residuals.
#'
#' @noRd
predictor_resid_sd <- function(lp, z, ok, w = NULL,
                               cells = getOption("frmtmb.unit_ls_cells",
                                                 5e6),
                               fit = predictor_ls(lp, z, ok, w, cells)) {
  if (is.null(fit)) return(NA_real_)
  z <- fit[["resid"]]
  mag <- fit[["mag"]]
  s <- stats::mad(z)
  if (!is.finite(s) || !(s > 1e-10 * mag)) s <- stats::sd(z)
  if (!is.finite(s) || !(s > 1e-10 * mag)) NA_real_ else s
}

#' The least-squares fit of `z[ok]` (less the predictor's offset) on the
#' predictor's fixed design, for the unit (predictor_resid_sd()) and the
#' starting values (start_ls_plan()), so that one solve serves both.
#'
#' A list: `rows`, the indices of the rows used; `keep`, the positions
#' within `rows` the design was solved on (all of them up to `cells`
#' design entries, evenly spaced ones above); `coef`, the coefficients
#' (`NA` for an aliased column; `NULL` for a predictor without a design);
#' `resid`, the residuals on the rows kept; `mag`, the largest `|z|`
#' over `rows`. `NULL` when fewer than two rows are usable or the design
#' does not match the response's rows.
#'
#' `w`, the likelihood weights, gives the weighted fit. Equal weights
#' give the unweighted fit, so that a weight of 1 on every row changes
#' nothing.
#'
#' @noRd
predictor_ls <- function(lp, z, ok, w = NULL,
                         cells = getOption("frmtmb.unit_ls_cells", 5e6)) {
  rows <- which(ok)
  if (length(rows) < 2L) return(NULL)
  z <- z[rows]
  mag <- max(abs(z))
  X <- if (is.null(lp[["constant"]])) lp[["X"]]
  off <- lp[["offset"]]
  if (is.numeric(off) && length(off) == length(ok) && all(is.finite(off))) {
    z <- z - off[rows]
  }
  out <- list(rows = rows, keep = seq_along(rows), coef = NULL, resid = z,
              mag = mag)
  if (!design_ok(X)) return(out)
  if (nrow(X) != length(ok)) return(NULL)
  p <- ncol(X)
  m <- max(2L, floor(cells / p))
  keep <- if (length(rows) > m) {
    unique(round(seq(1, length(rows), length.out = m)))
  } else {
    seq_along(rows)
  }
  Xk <- as.matrix(X[rows[keep], , drop = FALSE])
  zk <- z[keep]
  wk <- if (is.numeric(w) && length(w) == length(ok)) w[rows[keep]]
  if (is.null(wk) || all(wk == wk[1L])) {
    q <- base::qr(Xk)
    out$resid <- as.numeric(base::qr.resid(q, zk))
    out$coef <- as.numeric(base::qr.coef(q, zk))
  } else {
    sw <- sqrt(wk)
    q <- base::qr(Xk * sw)
    out$coef <- as.numeric(base::qr.coef(q, zk * sw))
    b <- out$coef
    b[is.na(b)] <- 0
    out$resid <- as.numeric(zk - Xk %*% b)
  }
  out$keep <- keep
  out
}

#' The largest condition number among the fixed designs of a frame, each
#' with its columns scaled to unit length and its exactly aliased columns
#' left out (the QR's rank), estimated from the R factor (base::rcond()),
#' on evenly spaced rows up to `cells` as in predictor_resid_sd(). For
#' newton_polish(): raw polynomials on x in `[1, 2]` give 3e5 at degree 5
#' and 4e6 at degree 6, where nlminb stopped short in silence; sleepstudy
#' gives 3.4. 1 for a frame with no design.
#'
#' @noRd
predictor_design_kappa <- function(frame,
                                   cells = getOption("frmtmb.unit_ls_cells",
                                                     5e6)) {
  out <- 1
  for (lp in frame[["linpreds"]] %||% list()) {
    k <- lp_design_kappa(lp, cells)
    if (is.finite(k) && k > out) out <- k
  }
  out
}

#' One linear predictor's condition number for predictor_design_kappa(),
#' or 1 for a predictor without a design of two columns or more. The
#' least-squares start (start_ls_one()) reads the same number for `mu`,
#' so the start and newton_polish() take the same side of their bound:
#' an estimate of its own, from the start's QR, differed from this one
#' by 2.8e-7 at 1e5 and put one design on both sides.
#'
#' @noRd
lp_design_kappa <- function(lp,
                            cells = getOption("frmtmb.unit_ls_cells", 5e6)) {
  X <- if (is.null(lp[["constant"]])) lp[["X"]]
  if (!design_ok(X) || ncol(X) < 2L) return(1)
  tryCatch({
    p <- ncol(X)
    n <- nrow(X)
    m <- max(2L, floor(cells / p))
    rows <- if (n > m) unique(round(seq(1, n, length.out = m))) else
      seq_len(n)
    Xk <- as.matrix(X[rows, , drop = FALSE])
    nrm <- sqrt(colSums(Xk^2))
    Xk <- Xk[, nrm > 0, drop = FALSE] / rep(nrm[nrm > 0], each = nrow(Xk))
    q <- base::qr(Xk, tol = design_alias_tol)
    if (q$rank < 2L) 1 else {
      R <- qr.R(q)[seq_len(q$rank), seq_len(q$rank), drop = FALSE]
      1 / base::rcond(R, triangular = TRUE)
    }
  }, error = function(e) 1)
}

#' Start every random-effect standard deviation on the scale of the
#' predictor its column enters (`predictor_units()`), so that a group
#' sd starts at the response's spread as lme4's relative-covariance
#' start does, whatever the response's units. A structure whose sds are
#' shared across columns is moved only when all of its columns agree;
#' an entry the frame maps to a constant is never moved.
#'
#' @noRd
unit_theta_start <- function(frame, tpl, units = predictor_units(frame)) {
  if (!length(units) || !length(tpl[["theta"]])) return(tpl)
  mapped <- frame[["map"]][["theta"]]
  for (bk in frame[["re_blocks"]]) {
    sdi <- tryCatch(as.integer(block_sd_idx(bk)),
                    error = keep_missing(integer(0)))
    D <- bk[["dim"]] %||% 0L
    if (!length(sdi) || !D) next
    col_u <- rep(1, D)
    for (cp in bk[["components"]] %||% list()) {
      u <- units[cp[["lp_key"]] %||% ""]
      if (is.null(cp[["offset"]]) || is.null(cp[["dim"]]) ||
            is.na(u)) next
      cols <- cp[["offset"]] + seq_len(cp[["dim"]])
      col_u[cols[cols <= D]] <- u
    }
    shift <- if (length(sdi) == D) log(col_u) else
      if (all(col_u == col_u[1L])) rep(log(col_u[1L]), length(sdi)) else
        rep(0, length(sdi))
    pos <- bk[["theta_idx"]][sdi]
    keep <- shift != 0 & !is.na(pos)
    if (!is.null(mapped)) keep <- keep & !is.na(mapped[pos])
    tpl[["theta"]][pos[keep]] <- tpl[["theta"]][pos[keep]] + shift[keep]
  }
  tpl
}

#' The natural units of the coefficients of each predictor on the
#' response's scale (`predictor_units()`), aligned with
#' `names(obj$par)`; `NULL` when every unit is 1. A coefficient moves
#' the predictor by its column's spread per unit, so its natural unit is
#' the response's unit over that spread: `u / sd(x_j)` (each to a power
#' of two) for a numeric column with more than two values, `u` for the
#' intercept and a binary column, and for a `mo()` coefficient
#' `u / sd(codes * mult)`, the spread of the term at equal weights.
#' `scaled` marks coefficients that
#' already carry their column's unit (autoscale_units(),
#' smooth_fx_units()); those get `u` alone.
#'
#' Multiplied into `par_units`, so nlminb steps these coefficients in
#' their natural units and the standard-error check reads their Hessian
#' in them. The response's unit alone was too coarse for a large
#' column: on `ls ~ mo(income) * age` (age near 40, unit 16) the
#' interaction's coefficient, whose maximum is near 0.03, was stepped in
#' units of 16, and 6 of 200 fits ended in
#' the wrong sign's cone, up to 0.95 short.
#'
#' @noRd
predictor_par_units <- function(frame, par_names,
                                units = predictor_units(frame),
                                scaled = NULL) {
  if (!length(units)) return(NULL)
  unit <- lapply(frame[["par_template"]], function(v) rep(1, length(v)))
  for (key in names(units)) {
    lp <- frame[["linpreds"]][[key]]
    if (is.null(unit[[lp[["par"]]]])) next
    s <- predictor_col_spread(lp, frame)
    if (length(s) != length(lp[["idx"]])) s <- rep(1, length(lp[["idx"]]))
    unit[[lp[["par"]]]][lp[["idx"]]] <- units[[key]] / s
  }
  out <- numeric(0)
  for (cp in unique(par_names)) {
    u <- unit[[cp]]
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      u <- u[-frame[["betad_fixed_idx"]]]
    }
    out <- c(out, u)
  }
  if (length(out) != length(par_names) || all(out == 1)) return(NULL)
  # a coefficient already in its column's units keeps that and gains
  # the response's unit only
  if (length(scaled) == length(out)) {
    resp_only <- predictor_par_units_resp(frame, par_names, units)
    out[scaled] <- resp_only[scaled]
  }
  out
}

#' The response's unit alone per coefficient (no column spread), aligned
#' like predictor_par_units().
#'
#' @noRd
predictor_par_units_resp <- function(frame, par_names, units) {
  unit <- lapply(frame[["par_template"]], function(v) rep(1, length(v)))
  for (key in names(units)) {
    lp <- frame[["linpreds"]][[key]]
    if (is.null(unit[[lp[["par"]]]])) next
    unit[[lp[["par"]]]][lp[["idx"]]] <- units[[key]]
  }
  out <- numeric(0)
  for (cp in unique(par_names)) {
    u <- unit[[cp]]
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      u <- u[-frame[["betad_fixed_idx"]]]
    }
    out <- c(out, u)
  }
  out
}

#' The spread of each column of a linear predictor's design, for
#' predictor_par_units(): the sample sd of a numeric column with more
#' than two values, of `codes * mult` for a `mo()` placeholder, of the
#' observed values times `mult` for a `mi()` placeholder and of the
#' measured values times `mult` for an `me()` placeholder (`frame`
#' supplies those two), and 1 for the intercept, a binary column and
#' any other placeholder.
#'
#' A `mi()` or `me()` column is a zero placeholder in `X`, so it read as
#' spread 1, and its coefficient got the response's unit itself where its
#' natural unit is that over the spread of the variable: on brms_missings'
#' `bmi | mi() ~ age * mi(chl)` (sd of chl 45) `bmi_michl` was stepped
#' in units of 8 against a standard error of 0.034. The outer Hessian
#' the standard errors come from is taken by finite differences in those
#' units, and steps that large across the latent missing values gave a
#' Hessian that was not positive definite: every standard error NaN at
#' the optimum of 0.67.0, or the sigmas "flat" and the rest up to 35%
#' too large.
#'
#' @noRd
predictor_col_spread <- function(lp, frame = NULL) {
  X <- lp[["X"]]
  if (is.null(X)) return(numeric(0))
  k <- ncol(X)
  s <- rep(1, k)
  cn <- colnames(X)
  mos <- lp[["mo"]] %||% list()
  mo_cols <- vapply(mos, function(m) as.integer(m[["col"]]), 0L)
  mis <- lp[["mi"]] %||% list()
  mi_cols <- vapply(mis, function(m) as.integer(m[["col"]]), 0L)
  mes <- lp[["me"]] %||% list()
  me_cols <- vapply(mes, function(m) as.integer(m[["col"]]), 0L)
  for (j in seq_len(k)) {
    if (identical(cn[j], "(Intercept)")) next
    m <- match(j, mo_cols)
    i <- match(j, mi_cols)
    e <- match(j, me_cols)
    xj <- if (!is.na(m)) {
      tryCatch(suppressWarnings(as.numeric(mos[[m]][["codes"]]) *
                                  as.numeric(mos[[m]][["mult"]] %||% 1)),
               error = function(e) NA_real_)
    } else if (!is.na(i)) {
      placeholder_values(spread_mi_values(mis[[i]], frame), mis[[i]],
                         nrow(X))
    } else if (!is.na(e)) {
      placeholder_values(spread_me_values(mes[[e]], frame), mes[[e]],
                         nrow(X))
    } else {
      as.numeric(X[, j])
    }
    # a placeholder whose codes or multiplier do not line up with the
    # rows (a structure this function does not know) keeps spread 1,
    # the step 0.69.0 took, rather than a spread of recycled values
    if (length(xj) != nrow(X)) next
    # a mi() value is missing where it is imputed; the observed rows set
    # its spread
    if (!is.na(m) || is.na(i)) {
      if (anyNA(xj)) next
    } else {
      xj <- xj[!is.na(xj)]
    }
    if (length(unique(xj)) <= 2L) next
    sj <- stats::sd(xj)
    # a power of two, as the response's unit is, so that two data sets
    # whose columns spread alike step their coefficients alike
    if (is.finite(sj) && sj > 0) s[j] <- 2^round(log2(sj))
  }
  s
}

#' The values a `mi()` placeholder stands for, on the rows of its
#' predictor: the observed response `var` (missing where imputed), read
#' through `idxl` when the two responses do not share their rows.
#' `NULL` where `frame` does not have them.
#'
#' @noRd
spread_mi_values <- function(info, frame) {
  v <- frame[["y"]][[info[["var"]]]]
  if (!is.numeric(v) || !is.null(dim(v))) return(NULL)
  v[!response_observed(frame, info[["var"]])] <- NA
  idx <- info[["idxl"]]
  if (!is.null(idx)) {
    if (!is.numeric(idx) || anyNA(idx) || any(idx < 1) ||
          any(idx > length(v))) return(NULL)
    v <- v[idx]
  }
  as.numeric(v)
}

#' The measured values an `me()` placeholder stands for: the product of
#' its terms' observed values (`frame$me$terms[[k]]$Xn`). `NULL` where
#' `frame` does not have them.
#'
#' @noRd
spread_me_values <- function(info, frame) {
  terms <- frame[["me"]][["terms"]]
  ks <- info[["terms"]]
  if (is.null(terms) || !length(ks) || anyNA(ks)) return(NULL)
  out <- NULL
  for (k in ks) {
    xn <- terms[[k]][["Xn"]]
    if (!is.numeric(xn)) return(NULL)
    if (is.null(out)) {
      out <- as.numeric(xn)
    } else {
      if (length(xn) != length(out)) return(NULL)
      out <- out * as.numeric(xn)
    }
  }
  out
}

#' The values of a placeholder column times its multiplier, or `NA` when
#' they do not line up with the predictor's `n` rows.
#'
#' @noRd
placeholder_values <- function(v, info, n) {
  if (is.null(v) || length(v) != n) return(NA_real_)
  mult <- info[["mult"]]
  if (is.null(mult)) return(v)
  mult <- suppressWarnings(as.numeric(mult))
  if (length(mult) != n) return(NA_real_)
  v * mult
}

#' The inner (random-effect) solver's control for a fit whose response
#' units are `units` (`predictor_units()`).
#'
#' TMB's inner Newton solver returns without a step once the largest
#' absolute gradient in the random effects is below `grad.tol`, 1e-8 by
#' default, and it starts from the last solution. That gradient is per
#' unit of a random effect, so with random effects in units `u` it is
#' `1/u` as large for the same relative error: at `u = 2^20` a mode can
#' be left of the order of 1e3 units (in an sd near 1e6) from where it
#' belongs, an error of the order of 1e-5 in the Laplace objective.
#' Without this, with the response in units 1e6 times larger, 6 of 40
#' ri20 fits and 3 of 40 sleepstudy-like fits ended at a nonzero code,
#' up to 2.6e-6 short of lme4. The tolerance is
#' divided by the largest unit, which leaves it at TMB's default when no
#' unit is above 1.
#' `maxit` is TMB's default, which an `inner.control` list replaces.
#'
#' @noRd
predictor_inner_control <- function(units) {
  u <- max(c(1, units))
  if (u == 1) return(list(maxit = 1000))
  list(maxit = 1000, grad.tol = 1e-8 / u)
}

#' The reported point of a fit whose random slope lies far out in its
#' column's units: the pre-fit's optimum mapped back exactly, unless the
#' fit on the user's objective from there gains more than that
#' objective's own noise, since a smaller gain does not tell the two
#' points apart. Returns the `opt`
#' to report, with
#' `prefit_point` set when it is the mapped optimum, or NULL to keep
#' `opt` as it is.
#'
#' In the column's own units the `us()` density forms Sigma and
#' factorizes it, and near a singular Sigma that loses digits: along the
#' centered coordinates the user's objective was noisy at 5e-5 to 1.1e-4
#' where the centered twin's was at 3e-10.
#' The optimizer then stopped
#' in that noise, at "false convergence (8)", and the gradient and the
#' Hessian it left were noise too, so fits at the maximum warned. The
#' pre-fit's objective is the same model in other coordinates, exact in
#' arithmetic, and carries none of it. So the point is the pre-fit's,
#' and so are its objective, its curvature and its gradient, taken
#' through the exact map (centered_tape(), prefit_outer_hessian(),
#' fit_outer_gr()). The user's objective at the point agreed with the
#' pre-fit's to 8e-9 where its noise was measured, and is kept as
#' `user_objective`.
#'
#' The noise is measured at the mapped point (autoscale_tape_noise()).
#' Where the polish on the user's objective gains more than
#' `se_noise_mult` times it, the factor by which the SE check asks a
#' curvature to exceed its noise, its point is reported, as before. On
#' design `grby3`, seed 1, the noise was 2.3e-8 and
#' the polish gained 5.4e-8 with "false convergence (8)" and four
#' standard errors lost.
#'
#' Only where the two objectives are the same model up to a constant:
#' the caller asks this only without a prior, without a bound, with
#' nlminb, and without quadrature or importance sampling
#' (fit_assembled()); a prior or bound acts on the pre-fit's own
#' coordinates, so there the two are different models and the present
#' route stands. Under REML and `profile` the point is the outer one and
#' beta is the inner solve's; a REML criterion differs by a constant, so
#' the user's objective at the point is reported.
#'
#' @noRd
autoscale_route_b <- function(pre, obj, opt, frame, plan = NULL) {
  sf <- pre$fit
  if (is.null(sf) || !isTRUE(pre$converged) || is.null(sf$obj)) return(NULL)
  # an interior maximum of the pre-fit, or a stop at a boundary that the
  # pre-fit's own check, in the centered coordinates, called one. Such a
  # stop is at code 7 or 1 or has a singular curvature, and its gradient
  # taken to the user's coordinates reads as a large gradient along the
  # boundary's direction, which runs off there; so the reported fit
  # keeps the pre-fit's verdict (check_convergence())
  sound <- tryCatch(autoscale_fit_sound(sf), error = keep_missing(FALSE))
  bnd <- if (!isTRUE(sound)) {
    tryCatch(autoscale_fit_boundary(sf, plan), error = keep_missing(FALSE))
  }
  if (!isTRUE(sound) && !isTRUE(bnd)) return(NULL)
  ps <- tryCatch(outer_from_template(pre$template, obj, frame),
                 error = keep_missing(NULL))
  if (is.null(ps) || !all(is.finite(ps)) ||
        length(sf$opt$par) != length(ps)) {
    return(NULL)
  }
  # a boundary stop's correlations must be past the clamp in the user's
  # coordinates too, where the SE check holds them (prefit_cov_boundary()).
  # A centered one at 148 (rho 1 - 2.3e-5) was at 23.2 there (x = 2 +
  # trt + 0.01 z), and the user's own check then read its SEs 0.6
  # percent off the twin's
  if (isTRUE(bnd)) {
    se <- attr(bnd, "se")
    L <- match(names(se$lost), outer_par_names(sf))
    if (anyNA(L) || !all(abs(ps[L[se$cor]]) > se_cor_clamp_theta())) {
      return(NULL)
    }
  }
  rb <- tryCatch(autoscale_re_basis(frame, names(ps), pre$template[["theta"]]),
                 error = keep_missing(list()))
  rb <- Filter(function(b) !anyNA(b$pos) && length(b$pos), rb)
  if (!length(rb)) return(NULL)
  saved <- obj_state_save(obj)
  fs <- tryCatch(as.numeric(se_quiet(obj$fn(ps))), error = keep_missing(NA))
  noise <- if (is.finite(fs)) {
    tryCatch(autoscale_tape_noise(obj, ps, rb), error = keep_missing(NA))
  }
  gain <- fs - opt$objective
  # a gain counts above its noise as the SE check counts a curvature
  if (!isTRUE(is.finite(noise)) || !isTRUE(gain <= se_noise_mult * noise)) {
    obj_state_restore(obj, saved)
    try(obj$fn(opt$par), silent = TRUE)
    return(NULL)
  }
  # the tape's inner solve at the reported point
  try(obj$fn(ps), silent = TRUE)
  out <- opt
  out$par <- ps
  # under REML the pre-fit's criterion is the user's less log |det A| of
  # beta's map, so the user's own objective at the point is reported
  out$objective <- if (isTRUE(sf$REML)) fs else sf$opt$objective
  # at a boundary stop the user's tape read that criterion 6.7e-6 to
  # 1.95e-4 off the centered one at the same point (y ~ 1 + (1 + x | g),
  # a year slope proportional to its intercept); the centered one is
  # taken to the user's scale instead (autoscale_reml_logdet())
  if (isTRUE(sf$REML) && isTRUE(bnd) && !is.null(plan)) {
    ld <- tryCatch(autoscale_reml_logdet(sf$estimates, plan),
                   error = keep_missing(NA_real_))
    if (is.finite(ld)) out$objective <- sf$opt$objective - ld
  }
  out$convergence <- sf$opt$convergence
  out$message <- sf$opt$message
  # what the readers need: the point and estimates in the pre-fit's
  # coordinates; its tape is rebuilt from them on demand (centered_tape()),
  # since a kept tape and frame doubled the fit's size at n = 300
  out$prefit_point <- list(pc = sf$opt$par, est = sf$estimates,
                           user_objective = fs, noise = noise, gain = gain)
  if (isTRUE(bnd)) {
    out$prefit_point$boundary <- TRUE
    out$prefit_point$grad <- attr(bnd, "grad")
    out$prefit_point$se <- attr(bnd, "se")
  }
  out
}

#' The noise of an objective at `p` along the centered coordinates of
#' the blocks `rb` (autoscale_re_basis()): the largest residual of a
#' quadratic fitted to it at 13 points `h` apart along each coordinate,
#' as it was measured.
#'
#' @noRd
autoscale_tape_noise <- function(obj, p, rb, h = 1e-5) {
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  s <- -6:6
  Q <- base::qr(cbind(1, s, s^2))
  out <- 0
  for (b in rb) {
    tc <- b$to_c(p[b$pos])
    for (j in seq_along(tc)) {
      fx <- vapply(s, function(k) {
        w <- tc
        w[j] <- w[j] + k * h
        q <- p
        q[b$pos] <- b$to_raw(w)
        tryCatch(as.numeric(se_quiet(obj$fn(q))), error = function(e) NA)
      }, 0)
      if (!all(is.finite(fx))) return(NA_real_)
      out <- max(out, abs(base::qr.resid(Q, fx)))
    }
  }
  out
}

#' The inverse of outer_from_template(): `tpl` with its outer components
#' set from the vector `p` (named as `obj$par`).
#'
#' @noRd
outer_into_template <- function(tpl, p, frame) {
  pn <- names(p)
  for (cp in unique(pn)) {
    pos <- seq_along(tpl[[cp]])
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      pos <- setdiff(pos, frame[["betad_fixed_idx"]])
    }
    tpl[[cp]][pos] <- unname(p[pn == cp])
  }
  tpl
}

#' The objective of a fit in the centered coordinates of its plan, taped
#' on demand and kept in the fit's cache: `list(obj, pc, est, plan, J,
#' Ji)`, with `obj` the tape of the same model on the centered frame,
#' `pc` and `est` the fit's point there, and `J` the Jacobian of the
#' user's outer parameters in the centered ones at `pc` (extrapolated
#' central differences of the exact map; every centered parameter is of
#' order one), `Ji` its inverse, and under REML or `profile` `A`, the
#' linear map of the integrated beta (`beta = A beta_c`), and `ldA`, its
#' part in the REML criterion. An integrated beta on an ill-conditioned
#' design is taped in the design's coordinates, as on the user's tape
#' (beta_whitener()), and `A` maps from those: on the centered powers
#' x..x^6 themselves the REML criterion was 1e-4 off at its own maximum
#' and its Hessian's noise 300 times the standardized twin's. NULL where
#' the fit has no block of outer_re_basis(), or where the centered
#' objective is not the same model: under quadrature or importance
#' sampling, or a prior on an integrated component. The tape carries no
#' prior; a prior on the outer parameters is added to its Hessian in the
#' centered coordinates (centered_prior_hessian(), `prior`, `raw_tpl`),
#' and does not reach the inner block of the joint precision.
#'
#' A fit reported at the pre-fit's optimum (autoscale_route_b()) is at
#' its `pc`; any other such fit is at its estimates mapped into the
#' centered coordinates (`at`, the user's point it was taken for). The
#' tape is not kept with the fit: a fit carrying the pre-fit's tape and frame at
#' 2.3 MB against
#' 1.3 MB. During the fit the pre-fit's own tape serves
#' (`fit$cache$prefit_obj`), both are dropped at its end, and a reader
#' afterwards tapes it again.
#'
#' @noRd
centered_tape <- function(fit) {
  hit <- if (is.environment(fit$cache)) fit$cache$centered_tape
  # a tape taken at another point of the same fit (an escape or a polish
  # moved it) is taken again
  if (!is.null(hit) && (isFALSE(hit) ||
                          identical(hit$at, unname(fit$opt$par)))) {
    return(if (isFALSE(hit)) NULL else hit)
  }
  out <- tryCatch(centered_tape0(fit), error = keep_missing(NULL))
  if (is.environment(fit$cache)) {
    fit$cache$centered_tape <- if (is.null(out)) FALSE else out
  }
  out
}

#' @noRd
centered_tape0 <- function(fit) {
  # REML and `profile` integrate or profile beta, and the centered tape
  # does so over the centered beta: the same model, the REML criterion up
  # to the constant log |det A| of beta's linear map. A box bounds the
  # optimizer and not the objective. Without the tape, REML fits gave the
  # lossy joint covariance warning at fitted() SE errors of 1.8e-10 at a
  # slope ratio of 7
  if (is.null(outer_re_basis(fit)) || isTRUE(fit$quadrature) ||
        !is.null(fit$importance)) {
    return(NULL)
  }
  # a prior on the outer parameters is added in the user's coordinates
  # (centered_prior_hessian()); one on an integrated component is not
  pri <- fit$resolved_prior %||% list()
  if (length(pri) && length(intersect(
    unique(unlist(lapply(pri, function(e) c(e$comp, e$offset$comp)))),
    fit_integrated_comps(fit)))) {
    return(NULL)
  }
  ctl <- utils::modifyList(fit$control, list(autoscale = TRUE))
  plan <- autoscale_decide(fit$frame, ctl, fit$REML)
  if (is.null(plan)) return(NULL)
  pp <- fit$opt$prefit_point
  est <- pp$est %||% autoscale_map(fit$estimates, plan, "scaled")
  # at fit time the pre-fit's own tape is the same model (no prior):
  # taping it again cost 8 percent of the default's fit time on the
  # engaged designs
  po <- if (is.environment(fit$cache) && !length(pri)) fit$cache$prefit_obj
  obj <- if (identical(po$plan, plan)) po$obj
  bw <- po$beta_whiten
  if (is.null(obj) || !identical(names(obj$par), names(fit$opt$par))) {
    ctl$autoscale <- FALSE
    ctl$verbose <- FALSE
    u <- withCallingHandlers(
      fit_assembled(fit$spec, autoscale_frame(fit$frame, plan), fit$bform,
                    fit$call, REML = fit$REML, start = NULL, control = ctl,
                    se = FALSE, lower = NULL, upper = NULL, prior = NULL,
                    quadrature = FALSE, template = est, data2 = fit$data2,
                    objective_only = TRUE, whiten = TRUE),
      warning = function(w) invokeRestart("muffleWarning"),
      message = function(m) invokeRestart("muffleMessage"))
    obj <- u$obj
    bw <- u$beta_whiten
  }
  if (is.null(obj) || !identical(names(obj$par), names(fit$opt$par))) {
    return(NULL)
  }
  pc <- pp$pc %||% outer_from_template(est, obj, fit$frame)
  if (is.null(pc) || !all(is.finite(pc))) return(NULL)
  pc <- stats::setNames(as.numeric(pc), names(fit$opt$par))
  raw_tpl <- function(v) {
    autoscale_map(outer_into_template(est, v, fit$frame), plan, "original")
  }
  raw <- function(v) outer_from_template(raw_tpl(v), fit$obj, fit$frame)
  k <- length(pc)
  # central differences at 1e-3 and 5e-4, extrapolated (truncation of
  # order 1e-12, rounding 1e-13 of the raw values): at a step of 1e-6 the
  # rounding was 1e-10 of a raw coefficient, and it reached the joint
  # precision's coupling block through K and its inverse. On the
  # quadratic in a year (repaired covariance) the fitted() SEs were
  # 2.0e-5 to 3.8e-5 off the twin's there and are 2.9e-6 to 6.1e-6 here
  dif <- function(j, h) {
    e <- replace(numeric(k), j, h)
    (raw(pc + e) - raw(pc - e)) / (2 * h)
  }
  J <- vapply(seq_len(k), function(j) {
    (4 * dif(j, 5e-4) - dif(j, 1e-3)) / 3
  }, numeric(k))
  Ji <- tryCatch(solve(J), error = keep_missing(NULL))
  if (is.null(Ji) || !all(is.finite(J)) || !all(is.finite(Ji))) return(NULL)
  # an inner beta (REML, profile) is not in J; its map is linear, column j
  # the image of the j-th unit vector
  A <- NULL
  ldA <- 0
  nb <- length(est[["beta"]])
  if (nb && !"beta" %in% names(fit$opt$par)) {
    A <- vapply(seq_len(nb), function(j) {
      e <- est
      e[["beta"]][] <- replace(numeric(nb), j, 1)
      as.numeric(autoscale_map(e, plan, "original")[["beta"]])
    }, numeric(nb))
    A <- matrix(A, nb, nb)
    if (!all(is.finite(A)) ||
          is.null(tryCatch(solve(A), error = keep_missing(NULL)))) {
      return(NULL)
    }
    ldA <- log(abs(det(A)))
    # the tape holds beta in the design's coordinates (beta_whitener()),
    # whose own determinant is in its value already
    for (blk in bw[["blocks"]]) {
      A[, blk[["idx"]]] <- A[, blk[["idx"]], drop = FALSE] %*% blk[["T"]]
    }
  }
  # the inner solve at the point, before any reader asks
  if (!is.finite(as.numeric(obj$fn(pc)))) return(NULL)
  list(obj = obj, pc = pc, est = est, plan = plan, J = J, Ji = Ji, A = A,
       ldA = ldA,
       raw_tpl = raw_tpl, prior = pri, at = unname(fit$opt$par))
}

#' The Hessian in the centered coordinates of the prior a fit's centered
#' tape leaves out (centered_tape0()), `d2/dc2 nlp(raw(c))` at `pc`, by
#' central differences of its value (step 1e-4; every centered parameter
#' is of order one). Added to the tape's Hessian it is the whole
#' objective's, map curvature included, so `J Hq^-1 J'` is the
#' covariance of the fit under its prior. Zero without a prior.
#'
#' Under a prior there was no centered tape and the readers of the joint
#' covariance warned on every such fit, accurate or not: at slope ratios
#' of 7 and 70 the fitted() SEs were within 4.4e-6 of the twin's and the
#' warning was false.
#'
#' @noRd
centered_prior_hessian <- function(ct, h = 1e-4) {
  k <- length(ct$pc)
  if (!length(ct$prior)) return(matrix(0, k, k))
  nlp <- neg_log_prior_fn(ct$prior)
  f <- function(v) as.numeric(nlp(ct$raw_tpl(v)))
  H <- matrix(0, k, k)
  f0 <- f(ct$pc)
  for (i in seq_len(k)) {
    ei <- replace(numeric(k), i, h)
    H[i, i] <- (f(ct$pc + ei) - 2 * f0 + f(ct$pc - ei)) / h^2
    if (i > 1L) for (j in seq_len(i - 1L)) {
      ej <- replace(numeric(k), j, h)
      H[i, j] <- H[j, i] <- (f(ct$pc + ei + ej) - f(ct$pc + ei - ej) -
                               f(ct$pc - ei + ej) + f(ct$pc - ei - ej)) /
        (4 * h^2)
    }
  }
  H
}

#' The objective of a fit in its centered coordinates, its prior included:
#' the centered tape (centered_tape()) plus the prior's term at the
#' user's parameters, whose gradient is taken by central differences.
#' The tape itself where there is no prior.
#'
#' On `y ~ x + (1 + x | g)` with x = 2000 + 0.03 z and a normal(0, 0.1)
#' prior on the slope, every start on the user's tape stopped 1.98 or more
#' below the maximum that the standardized twin reaches.
#'
#' @noRd
centered_prior_obj <- function(ct, h = 1e-4) {
  obj <- ct$obj
  if (!length(ct$prior)) return(obj)
  nlp <- neg_log_prior_fn(ct$prior)
  f <- function(v) as.numeric(nlp(ct$raw_tpl(v)))
  k <- length(ct$pc)
  # the map reads the parameters by name
  nm <- function(v) stats::setNames(as.numeric(v), names(ct$pc))
  list(par = obj$par, env = obj$env,
       fn = function(v) as.numeric(obj$fn(v)) + f(nm(v)),
       gr = function(v) {
         as.numeric(obj$gr(v)) + vapply(seq_len(k), function(j) {
           e <- replace(numeric(k), j, h)
           (f(nm(v + e)) - f(nm(v - e))) / (2 * h)
         }, 0)
       })
}

#' The Jacobian of the user's outer parameters in the pre-fit's at the
#' pre-fit's optimum, for a fit reported there (autoscale_route_b()),
#' and its inverse (centered_tape()).
#'
#' @noRd
prefit_jacobian <- function(fit) {
  if (is.null(fit$opt$prefit_point)) return(NULL)
  ct <- centered_tape(fit)
  if (is.null(ct)) NULL else ct[c("J", "Ji")]
}

#' fit_outer_hessian() for a fit with a centered tape (centered_tape()):
#' central differences of the tape's gradient at the fit's point in the
#' centered coordinates, `Hq` (under a prior, plus its Hessian there,
#' centered_prior_hessian()), and the user's Hessian from it through the
#' exact map, `H = J^-T Hq J^-1` (at a stationary point the map's second
#' derivatives drop out). NULL where the map or the differences fail,
#' and the user's objective is differenced as before.
#'
#' Differenced on the user's tape instead, a fit that did not take route
#' (b) had fixed-effect SEs 0.7 to 2.1 percent off at a year's sd of 1 and
#' conditional SDs 1.2 to 2.5 percent, with no warning.
#'
#' @noRd
prefit_outer_hessian <- function(fit, U) {
  ct <- centered_tape(fit)
  if (is.null(ct)) return(NULL)
  sobj <- ct$obj
  saved <- obj_state_save(sobj)
  on.exit(obj_state_restore(sobj, saved), add = TRUE)
  h <- tryCatch(fd_hessian(ct$pc, function(q) as.numeric(sobj$gr(q)),
                           eps = 1e-3),
                error = keep_missing(NULL))
  if (is.null(h) || !all(is.finite(h$H))) return(NULL)
  # a row the differences do not resolve, measured by the objective as
  # se_axis_remeasure() does on the user's tape: a cumulative REML
  # threshold beside raw powers and a year's slope had a standard error
  # 0.88 to 1.28 times the standardized twin's, or none
  ax <- tryCatch(se_axis_measure(fit, h$H, h$E, ct$pc,
                                 function(q) sobj$fn(q),
                                 function(q) sobj$gr(q), sobj,
                                 rep(1, length(ct$pc))),
                 error = keep_missing(NULL))
  if (!is.null(ax)) h <- ax
  Hp <- tryCatch(centered_prior_hessian(ct), error = keep_missing(NULL))
  if (is.null(Hp) || !all(is.finite(Hp))) return(NULL)
  Hq <- h$H + Hp
  # off route (b) the fit's point is not the pre-fit's interior maximum:
  # the centered tape's curvature is taken only where it is positive
  # definite and well conditioned there. On the quadratic in a year its
  # fixed design is not centered away (normalized condition 7e-7 to 1e-6,
  # seeds 7 and 8; indefinite at seed 9), and a fit short of the maximum
  # is indefinite; those keep the user tape's route along U, which holds
  # the design's own coordinates
  if (is.null(fit$opt$prefit_point)) {
    D <- sqrt(pmax(diag(Hq), 0))
    ev <- if (all(is.finite(D)) && all(D > 0)) {
      eigen(Hq / outer(D, D), symmetric = TRUE, only.values = TRUE)$values
    }
    if (is.null(ev) || min(ev) <= se_reparam_floor * max(ev)) return(NULL)
  }
  Hn <- crossprod(ct$Ji, Hq %*% ct$Ji)
  Hn <- (Hn + t(Hn)) / 2
  at <- fit$opt$par
  dimnames(Hn) <- list(names(at), names(at))
  list(H = Hn, at = at, Hq = Hq, U = U, J = ct$J, Eq = h$E,
       E = crossprod(abs(ct$Ji), h$E %*% abs(ct$Ji)), centered = TRUE)
}

#' The outer gradient of a fit at `p`: for a fit reported at the
#' pre-fit's optimum (autoscale_route_b()) and asked at that point, the
#' pre-fit's gradient there through the exact map, `J^-T g`; the user's
#' objective's own gradient at that point is the noise the route avoids.
#' Elsewhere the objective's gradient.
#'
#' @noRd
fit_outer_gr <- function(fit, p = fit$opt$par) {
  if (!is.null(fit$opt$prefit_point) &&
        identical(unname(as.numeric(p)), unname(as.numeric(fit$opt$par)))) {
    ct <- centered_tape(fit)
    gc <- if (!is.null(ct)) {
      tryCatch(as.numeric(ct$obj$gr(ct$pc)), error = keep_missing(NULL))
    }
    if (length(gc) == length(p) && all(is.finite(gc))) {
      return(stats::setNames(drop(crossprod(ct$Ji, gc)), names(p)))
    }
  }
  drop(fit$obj$gr(p))
}

#' The joint precision of a fit with a block of outer_re_basis(), taken on
#' its centered tape (centered_tape()) and mapped exactly into the user's
#' coordinates, for autoscale_sdreport(): `list(Q, K)` with the user's
#' joint parameters `z = K c` in the centered ones `c` (each level's
#' effects by its block's `T`, a rescaled block's by its scale, the outer
#' parameters by `J`) and `Q = K^-T Q_c K^-1`. `H` is the outer Hessian
#' sdreport() is handed in the user's coordinates; the centered tape gets
#' `Hq`, the centered Hessian `H` was mapped from (prefit_outer_hessian()),
#' or else `J' H J`. NULL where the fit has no centered tape.
#'
#' TMB builds the joint precision from the inner Hessian of the user's
#' tape, which near a singular Sigma carries the same lost digits as its
#' gradient: in-sample fitted() standard errors with the group effects
#' were 2e-3 to 1e-2 off at a year's sd of 0.3, up to 116 percent at 0.1
#' and up to 1280 times at 0.03, with no warning.
#'
#' @noRd
centered_joint <- function(fit, H, Hq = NULL) {
  ct <- centered_tape(fit)
  if (is.null(ct)) return(NULL)
  Hc <- if (!is.null(Hq) && identical(dim(Hq), dim(H))) Hq else {
    crossprod(ct$J, H %*% ct$J)
  }
  Hc <- (Hc + t(Hc)) / 2
  sobj <- ct$obj
  saved <- obj_state_save(sobj)
  on.exit(obj_state_restore(sobj, saved), add = TRUE)
  sc <- RTMB::sdreport(sobj, par.fixed = ct$pc, hessian.fixed = Hc,
                       getJointPrecision = TRUE)
  Qc <- sc$jointPrecision
  np <- length(fit$obj$env$par)
  if (is.null(Qc) || nrow(Qc) != np) return(NULL)
  r <- fit$obj$env$random
  f <- setdiff(seq_len(np), r)
  if (length(f) != nrow(ct$J)) return(NULL)
  rn <- names(fit$obj$env$par)
  rbp <- r[rn[r] == "b"]
  blocks <- list(list(pos = f, M = ct$J, Mi = ct$Ji))
  # an inner beta (REML, profile) by its own linear map
  rbe <- r[rn[r] == "beta"]
  if (length(rbe)) {
    if (is.null(ct$A) || nrow(ct$A) != length(rbe)) return(NULL)
    blocks[[2L]] <- list(pos = rbe, M = ct$A, Mi = solve(ct$A))
  }
  lev <- list()
  done <- integer(0)
  for (pl in ct$plan) {
    for (zz in pl$z) {
      cb <- zz$cblock
      if (!is.null(cb)) {
        if (cb$id %in% done) next
        done <- c(done, cb$id)
        Ti <- solve(cb$T)
        for (l in seq_len(ncol(cb$bidx))) {
          blocks[[length(blocks) + 1L]] <-
            list(pos = rbp[cb$bidx[, l]], M = cb$T, Mi = Ti)
        }
        # the first and the last level, which joint_probe() loads
        lev <- c(lev, list(rbp[cb$bidx[, 1L]]),
                 list(rbp[cb$bidx[, ncol(cb$bidx)]]))
      } else if (length(zz$bcols)) {
        for (k in zz$bcols) {
          blocks[[length(blocks) + 1L]] <-
            list(pos = rbp[k], M = matrix(1 / zz$scale), Mi = matrix(zz$scale))
        }
      }
    }
  }
  K <- joint_block_matrix(blocks, np, "M")
  Ki <- joint_block_matrix(blocks, np, "Mi")
  Q <- Matrix::forceSymmetric(Matrix::crossprod(Ki, Qc %*% Ki))
  list(Q = Q, K = K, Ki = Ki, Qc = Qc, r = r, f = f, lev = lev,
       beta = which(rn == "beta"))
}

#' A sparse `np x np` matrix: each block's matrix `which` at its
#' positions, the identity elsewhere (centered_joint()).
#'
#' @noRd
joint_block_matrix <- function(blocks, np, which) {
  ii <- integer(0)
  jj <- integer(0)
  xx <- numeric(0)
  set <- integer(0)
  for (b in blocks) {
    M <- as.matrix(b[[which]])
    ii <- c(ii, rep(b$pos, times = ncol(M)))
    jj <- c(jj, rep(b$pos, each = nrow(M)))
    xx <- c(xx, as.numeric(M))
    set <- c(set, b$pos)
  }
  rest <- setdiff(seq_len(np), set)
  Matrix::sparseMatrix(i = c(ii, rest), j = c(jj, rest),
                       x = c(xx, rep(1, length(rest))), dims = c(np, np))
}

#' The cached sdreport of a fit with its joint precision, group-effect
#' variances and joint factor taken on the centered tape (centered_joint(),
#' sdr_centered_joint()), at the first reader that asks for them:
#' autoscale_sdreport() leaves `joint_pending` (the outer Hessian it
#' handed sdreport), and this replaces the cached sdreport once. Every
#' reader of `jointPrecision`, `joint_root`, `diag.cov.random` or
#' `joint_center` reads through it; summary() and vcov() do not.
#'
#' `joint_center` (the map `K`, its inverse, the centered precision held
#' sparse, the positions) is what joint_reader_check() and
#' interop_joint_from_outer() read. Without a centered tape the readers
#' say that they read the user's tape (`joint_lossy`, joint_lossy_warn()).
#'
#' At fit time the centered joint ran inside every sdreport, and the
#' default's time over `autoscale = FALSE` on the grids rose from 1.33 to
#' 1.50 at the median.
#'
#' @noRd
sdr_joint_of <- function(fit) {
  sdr <- sdr_of(fit)
  jp <- sdr$joint_pending
  if (is.null(jp)) return(sdr)
  sdr$joint_pending <- NULL
  cj <- tryCatch(centered_joint(fit, jp$H, jp$Hq),
                 error = keep_missing(NULL))
  if (is.null(cj)) {
    sdr$joint_lossy <- TRUE
  } else {
    sdr <- sdr_centered_joint(sdr, cj, fit)
    sdr$joint_center <- cj[c("K", "Ki", "r", "f", "lev", "beta")]
    sdr$joint_center$Qc <- Matrix::Matrix(as.matrix(cj$Qc), sparse = TRUE)
  }
  if (is.environment(fit$cache)) fit$cache$sdr <- sdr
  sdr
}

#' The sdreport of autoscale_sdreport() with the joint precision taken on
#' the centered tape (centered_joint()): its `jointPrecision`, the
#' variances of the random effects (`diag.cov.random`, by sparse solves of
#' each block), all exact maps of the centered ones. Every reader of the
#' joint precision, the covariance or the random effects' variances then
#' reads digits the user's tape does not have; a reader of the covariance
#' solves `Qc` sparse (jcs_center_wanted()).
#'
#' No dense factor of the joint covariance is kept, at any size: at 3510
#' joint parameters forming one took the first joint read 30.1 s and a
#' saved fit 191 MB after fitted(), against 3.67 s and 4.8 MB for the
#' sparse route, which agreed with it to 5.6e-11.
#'
#' @noRd
sdr_centered_joint <- function(sdr, cj, fit) {
  Q0 <- sdr$jointPrecision
  dn <- if (!is.null(Q0)) dimnames(Q0) else {
    list(names(fit$obj$env$par), names(fit$obj$env$par))
  }
  Q <- cj$Q
  if (is.matrix(Q0)) Q <- as.matrix(Q)
  dimnames(Q) <- dn
  sdr$jointPrecision <- Q
  # a REML fit's whitened precision and factor (sdr_unwhiten()) are the
  # user tape's, whose group effects are the ones in the slope's units
  sdr$joint_precision_white <- NULL
  sdr$joint_root <- NULL
  np <- nrow(cj$Qc)
  r <- cj$r
  # each block's own covariance by sparse solves
  L <- tryCatch(Matrix::Cholesky(Matrix::forceSymmetric(cj$Qc)),
                error = keep_missing(NULL))
  if (is.null(L) || length(sdr$diag.cov.random) != length(r)) return(sdr)
  dv <- sdr$diag.cov.random
  K <- cj$K
  Kr <- K[r, , drop = FALSE]
  for (ch in split(seq_along(r), ceiling(seq_along(r) / 500))) {
    cols <- which(Matrix::colSums(abs(Kr[ch, , drop = FALSE])) > 0)
    E <- Matrix::sparseMatrix(i = cols, j = seq_along(cols), x = 1,
                              dims = c(np, length(cols)))
    Vc <- as.matrix(Matrix::solve(L, E))[cols, , drop = FALSE]
    Kc <- as.matrix(Kr[ch, cols, drop = FALSE])
    dv[ch] <- rowSums((Kc %*% Vc) * Kc)
  }
  sdr$diag.cov.random <- dv
  sdr
}

#' How many digits a reader loses that reads `a' V a` from `W`, its own
#' dense inverse of the block `idx` of the joint precision in the user's
#' coordinates (joint_reader_check()), against the same form on the
#' centered tape mapped exactly (centered_joint()): the largest relative
#' error over the loads `a` of the fit's own in-sample rows
#' (joint_probe_rows(), the rows fitted() reads; without them, the fixed
#' effects and one level's effects at the first and the last level of
#' each centered block, in two sign patterns). NULL where a solve fails.
#'
#' With joint_root_max = 10, fitted() SEs on a year's sd of 0.03 came
#' out 2.4e-3 off and 5.8e-2 at 0.01, with no warning. A solve of `Q`
#' along such a load is accurate (7.8e-7); the dense inverse loses
#' 1.7e-5 on the diagonal, and `a' V a` multiplies that by the
#' cancellation of loads near the year (7e-4), so probes of solves
#' alone missed it. Only the reader's own
#' inverse carries the reader's loss. The synthetic loads then read 1.8
#' to 8.6 times less than fitted() lost; the rows themselves are what it reads.
#'
#' @noRd
joint_probe <- function(jc, idx, W, L = NULL) {
  # [[ ]]: `jc$K` partly matches `Ki` where `K` is absent
  if (is.null(jc[["K"]])) return(NULL)
  K <- jc[["K"]][idx, idx, drop = FALSE]
  Qc <- Matrix::forceSymmetric(jc$Qc[idx, idx, drop = FALSE])
  n <- length(idx)
  if (!identical(dim(W), c(n, n))) return(NULL)
  A <- if (!is.null(L) && ncol(L) >= max(idx)) {
    L[, idx, drop = FALSE]
  }
  if (!is.null(A)) A <- A[rowSums(A != 0) > 0, , drop = FALSE]
  if (is.null(A) || !nrow(A)) {
    Ki <- jc$Ki[idx, idx, drop = FALSE]
    fb <- match(jc$beta, idx)
    fb <- fb[!is.na(fb)]
    loads <- list()
    for (pos in jc$lev) {
      li <- match(pos, idx)
      for (sg in list(1, c(1, -1.5))) {
        u <- numeric(n)
        u[fb] <- rep_len(sg, length(fb))
        u[li] <- rep_len(sg, length(li))
        loads[[length(loads) + 1L]] <- u
      }
    }
    if (!length(loads)) return(NULL)
    U <- do.call(cbind, loads)
    if (anyNA(U)) return(NULL)
    A <- t(as.matrix(Matrix::crossprod(Ki, U)))
  }
  # the exact form: a' V a = u' Qc^-1 u with u = K' a
  Uc <- as.matrix(A %*% K)
  qe <- tryCatch(rowSums(Uc * t(as.matrix(Matrix::solve(Qc, t(Uc))))),
                 error = keep_missing(NULL))
  if (length(qe) != nrow(A) || !all(is.finite(qe)) || any(qe <= 0)) {
    return(NULL)
  }
  qu <- rowSums((A %*% as.matrix(W)) * A)
  out <- max(abs(qu - qe) / qe)
  if (is.finite(out)) out
}

#' The loads of a fit's in-sample rows over its joint parameters, named
#' `names` (the joint precision's rows): each linear predictor's design
#' row, fixed and group-level parts, as lp_delta_A() builds it for
#' fitted(), at most 1000 rows per predictor (evenly spaced). NULL where
#' a predictor is nonlinear or a design cannot be built; joint_probe()
#' then takes synthetic loads.
#'
#' @noRd
joint_probe_rows <- function(fit, names) {
  stub <- list(names = names)
  out <- list()
  for (lp in fit$frame[["linpreds"]]) {
    if (!is.null(lp[["nl_body"]])) return(NULL)
    ed <- lp_eta_design(fit, lp, NULL, TRUE, FALSE)
    da <- lp_delta_A(fit, lp, ed, NULL, TRUE, stub,
                     isTRUE(fit$frame[["has_rr"]]), NULL)
    A <- da$A
    pos <- da$coef_pos
    if (is.null(A) || ncol(A) != length(pos) || anyNA(pos)) return(NULL)
    sel <- unique(round(seq(1, nrow(A), length.out = min(1000L, nrow(A)))))
    A <- as.matrix(A[sel, , drop = FALSE])
    L <- matrix(0, nrow(A), length(names))
    for (j in seq_along(pos)) L[, pos[j]] <- L[, pos[j]] + A[, j]
    out[[length(out) + 1L]] <- L
  }
  if (!length(out)) NULL else do.call(rbind, out)
}

#' A reader of a fit with a centered block that inverts the joint
#' precision in the user's coordinates (sdr_joint_of() keeps
#' `joint_center` for it): that inverse, formed as the reader forms it,
#' is measured by joint_probe() on the fit's own rows, and a loss above
#' joint_probe_tol, or none measured, is said (joint_lossy_warn()). Once
#' per fit; the cost is the reader's own inverse once more. Such a fit
#' reads its covariance in the centered coordinates (jcs_center_wanted()),
#' so get_joint_cov() reaches this only where that route fails; predict()'s
#' draws of the group effects (predict_b_drawer()) and the fallback of
#' interop_joint_from_outer() still invert the mapped precision and ask
#' it. A fit read through a dense factor (`joint_root`) is not checked:
#' that reader inverts nothing.
#'
#' @noRd
joint_reader_check <- function(fit, sdr, Q) {
  jc <- sdr$joint_center
  if (is.null(jc) || is.null(Q) || !is.environment(fit$cache) ||
        isTRUE(fit$cache$joint_checked)) {
    return(invisible(NULL))
  }
  if (is.null(sdr$cov_fixed_prop) && !is.null(sdr$joint_root)) {
    return(invisible(NULL))
  }
  fit$cache$joint_checked <- TRUE
  L <- tryCatch(joint_probe_rows_of(fit, rownames(Q)),
                error = keep_missing(NULL))
  loss <- tryCatch({
    if (!is.null(sdr$cov_fixed_prop)) {
      # joint_cov_repair()'s inverse of the inner block
      W <- as.matrix(Matrix::solve(Q[jc$r, jc$r, drop = FALSE]))
      joint_probe(jc, jc$r, W, L)
    } else {
      W <- as.matrix(solve_joint_precision(Q))
      joint_probe(jc, seq_len(nrow(Q)), W, L)
    }
  }, error = keep_missing(NULL))
  fit$cache$joint_probe_loss <- loss
  if (is.null(loss) || loss > joint_probe_tol) joint_lossy_warn(fit)
  invisible(NULL)
}

#' The loss joint_reader_check() allows a reader that inverts the joint
#' precision in the user's coordinates, as a relative error of a
#' variance: 1e-5, a standard error's 5e-6, below the four significant
#' digits it is printed with.
#'
#' @noRd
joint_probe_tol <- 1e-5
#' The covariance of the outer parameters of a fit with a centered tape
#' (prefit_outer_hessian(); on route (b), autoscale_route_b(), at the
#' pre-fit's optimum), for cov_from_hessian(): `J Hq^-1 J'`, the
#' covariance autoscale_sdreport() already gave, at
#' tier 1 so that sdr_rescue() keeps sdreport()'s own, where `H` is the
#' one fit_outer_hessian() mapped from the centered tape and `Hq` is positive
#' definite with every curvature above `se_reparam_floor` of the largest
#' and above `se_noise_mult` times its noise. NULL otherwise, and the
#' tiers read `H` as before. At tier 4 the rescue kept a propagated
#' copy, and a prediction then read the group effects through the
#' inverse of the joint precision's inner block in the column's units
#' rather than through the exact factor sdr_centered_joint() keeps.
#'
#' The natural `H` carries the condition number of the user's
#' coordinates, and tier 3 read it as flat: on `trt * year` (fac_year,
#' seed 3) four covariance parameters lost
#' their standard errors at a point whose pre-fit curvature is well
#' conditioned.
#'
#' @noRd
prefit_cov <- function(fit, H) {
  h <- tryCatch(fit_outer_hessian(fit), error = keep_missing(NULL))
  if (!isTRUE(h$centered) || is.null(h$J) || !identical(H, h$H)) return(NULL)
  k <- NROW(h$Hq)
  D <- sqrt(pmax(diag(h$Hq), 0))
  if (!all(is.finite(h$Hq)) || !all(D > 0)) return(NULL)
  e <- eigen(h$Hq / outer(D, D), symmetric = TRUE)
  Eq <- h$Eq %||% matrix(0, k, k)
  nk <- sqrt(colSums(((Eq / outer(D, D)) %*% e$vectors)^2))
  if (min(e$values) <= se_reparam_floor * max(e$values) ||
        any(e$values <= se_noise_mult * nk)) {
    return(NULL)
  }
  R <- tryCatch(chol(h$Hq), error = keep_missing(NULL))
  if (is.null(R)) return(NULL)
  root <- h$J %*% backsolve(R, diag(k))
  V <- tcrossprod(root)
  dimnames(V) <- dimnames(H)
  rownames(root) <- rownames(H)
  # whether a' V a formed from the whole matrix keeps its digits on the
  # fit's own rows is measured by the reader that is handed it
  # (root_lossy())
  attr(root, "centered") <- TRUE
  attr(root, "J") <- h$J
  none <- stats::setNames(character(0), character(0))
  list(V = V, shown = V, lost = none, tier = 1L, root = root,
       ev = e$values)
}

#' The covariance of the outer parameters of a fit reported at a
#' pre-fit's boundary stop (autoscale_route_b(), autoscale_fit_boundary()),
#' for cov_from_hessian(): the pre-fit's own analysis, which held each
#' boundary parameter in the centered coordinates, taken through
#' the exact map, `J V J'`, with the same parameters held in the
#' user's coordinates. A two-dimensional block's covariance is singular
#' in both coordinates or in neither, so each such correlation is at its
#' limit in the user's too, and its parameter is past the clamp there.
#' NULL where the fit is not such a fit or that does not hold; the tiers
#' then read `H`.
#'
#' Read in the user's coordinates instead, the boundary direction loads
#' on every covariance parameter of the block through the map, and the
#' check lost both log sds of the block as flat on a year slope
#' proportional to its intercept, where the twin keeps them.
#'
#' @noRd
prefit_cov_boundary <- function(fit, H) {
  pp <- fit$opt$prefit_point
  se <- pp$se
  if (!isTRUE(pp$boundary) || is.null(se)) return(NULL)
  # the fit's own curvature only, as prefit_cov() asks
  h <- tryCatch(fit_outer_hessian(fit), error = keep_missing(NULL))
  if (!identical(H, h$H)) return(NULL)
  nm <- outer_par_names(fit)
  k <- length(nm)
  J <- centered_tape(fit)$J
  L <- match(names(se$lost), nm)
  if (!identical(dim(J), c(k, k)) || !identical(dim(se$V), c(k, k)) ||
        !identical(dim(H), c(k, k)) || !length(L) || anyNA(L) ||
        !all(abs(fit$opt$par[L[se$cor]]) > se_cor_clamp_theta())) {
    return(NULL)
  }
  # a parameter outside the centered blocks is the same one in both
  # coordinates: no other moves it, and it moves no other
  own <- L[!se$cor]
  off <- J
  diag(off) <- 0
  if (any(abs(off[own, ]) > 1e-8) || any(abs(off[, own]) > 1e-8)) return(NULL)
  V <- J %*% se$V %*% t(J)
  V <- (V + t(V)) / 2
  V[L, ] <- 0
  V[, L] <- 0
  if (!all(is.finite(V))) return(NULL)
  dimnames(V) <- dimnames(H)
  shown <- V
  shown[L, ] <- NaN
  shown[, L] <- NaN
  D <- sqrt(abs(diag(H)))
  sc <- D
  sc[L] <- NA_real_
  # held at its estimate, as a parameter at its limit is
  # (se_null_drop_held()): a quantity is asked how far it moves along the
  # direction, not its cosine there. Out at 1.9e5 in the user's
  # coordinates the parameter's curvature is 6e-8 on the unit diagonal,
  # and VarCorr()'s differences of the slope's sd along it, 3.7e-18 of
  # rounding, read as a cosine of 2e-6 and made its error NaN
  null <- diag(k)[, L, drop = FALSE]
  attr(null, "limit") <- rep(TRUE, length(L))
  # what the boundary message names them (se_boundary_message())
  if (is.environment(fit$cache)) {
    kd <- fit$cache$se_boundary_kind %||% character(0)
    kd[names(se$lost)] <- se$kind
    fit$cache$se_boundary_kind <- kd
  }
  list(V = V, shown = shown, lost = se$lost, null = null,
       flat = list(cols = integer(0), scale = sc, tol = NA_real_,
                   dscale = D),
       tier = 3L)
}

#' The cancellation of a fit's in-sample rows in its joint covariance,
#' `max |a| |V| |a|' / a' V a` (joint_probe_rows(), get_joint_cov()),
#' for a fit with a block of outer_re_basis(); NA where it cannot be
#' formed. Cached.
#'
#' marginaleffects forms `J V J'` from the whole matrix with `J` taken
#' by finite differences, and on y ~ x + (1 + x | g) with x = 2000 + s z
#' its predictions() SEs were off by about 3e-9 sqrt(kappa) against the
#' twin, with V itself exact: 6e-6 at kappa 5e6 (s = 3), 6.6e-5 at 5e8,
#' 1.8e-4 at 4e9, 7.5e-4 at 5e10; with vcov = ~ g up to 7.5e-4 at 4.5e9
#' and 2.1 at 3.8e11, all with no warning.
#'
#' @noRd
centered_cancellation <- function(fit) {
  hit <- if (is.environment(fit$cache)) fit$cache$centered_cancellation
  if (!is.null(hit)) return(hit)
  out <- tryCatch({
    jc <- get_joint_cov(fit)
    V <- if (!is.null(jc$root) && is.null(jc$Vrest)) tcrossprod(jc$root) else
      as.matrix(jc$V)
    L <- joint_probe_rows_of(fit, jc$names)
    if (is.null(L) || ncol(L) != ncol(V)) NA_real_ else {
      L <- L[rowSums(L != 0) > 0, , drop = FALSE]
      max(rowSums((abs(L) %*% abs(V)) * abs(L)) / rowSums((L %*% V) * L))
    }
  }, error = function(e) NA_real_)
  if (is.environment(fit$cache)) fit$cache$centered_cancellation <- out
  out
}

#' Whether a fit with a block of outer_re_basis() hands marginaleffects a
#' covariance whose products its numerical Jacobian cannot carry to four
#' digits: cancellation above `centered_cancellation_max`, or none
#' measured. FALSE for a fit without such a block.
#'
#' @noRd
centered_mfx_refused <- function(fit) {
  if (is.null(tryCatch(outer_re_basis(fit), error = keep_missing(NULL)))) {
    return(FALSE)
  }
  k <- centered_cancellation(fit)
  !is.finite(k) || k > centered_cancellation_max
}

#' The largest cancellation centered_mfx_refused() lets through: 1e9,
#' where marginaleffects' SEs on the year design were within 6.6e-5 of
#' the twin's (3e-9 sqrt(kappa) below 1e-4, four digits).
#'
#' @noRd
centered_cancellation_max <- 1e9

#' Whether `V = root root'`, formed as a whole matrix, loses more than
#' joint_probe_tol of `a' V a` on the fit's own in-sample rows
#' (joint_probe_rows(); over the outer parameters with `outer`), against
#' the same form through the factor. TRUE where the rows cannot be built.
#' A reader that is handed the whole matrix (marginaleffects, insight;
#' cov_held_as_factor(), cov_products_lossy()) reads it only where this
#' is FALSE.
#'
#' Every centered fit's covariance was refused there before: with a
#' factor present, marginaleffects' predictions() were NaN on every row
#' down to an age slope of ratio 4, where 0.84.0 gave them within 5e-6
#' of the twin's.
#'
#' @noRd
centered_root_lossy <- function(fit, root, outer = FALSE) {
  nm <- names(fit$obj$env$par)
  L <- tryCatch(joint_probe_rows_of(fit, nm), error = keep_missing(NULL))
  if (is.null(L)) return(TRUE)
  if (outer) L <- L[, setdiff(seq_along(nm), fit$obj$env$random), drop = FALSE]
  if (ncol(L) != nrow(root)) return(TRUE)
  L <- L[rowSums(L != 0) > 0, , drop = FALSE]
  if (!nrow(L)) return(TRUE)
  root <- unname(as.matrix(root))
  qe <- rowSums((L %*% root)^2)
  qu <- rowSums((L %*% tcrossprod(root)) * L)
  loss <- max(abs(qu - qe) / qe)
  !is.finite(loss) || loss > joint_probe_tol
}

#' Whether a covariance factor `root` (sdreport's `cov_fixed_root` or
#' `joint_root`) cannot be handed out as its whole matrix: the
#' attribute `lossy` of a factor of se_reparam_cov() or sdr_unwhiten();
#' for one taken on a centered tape, centered_root_lossy(), measured at
#' the first reader that asks and kept in the fit's cache for that factor.
#'
#' Measured for every such factor when it was made, the products cost
#' each fit with a centered block, and the first fitted() at 6000 rows
#' took 7.5 to 8.8 s against 2.8 to 3.3 on 0.84.0.
#'
#' @noRd
root_lossy <- function(fit, root) {
  if (is.null(root)) return(FALSE)
  if (!isTRUE(attr(root, "centered"))) return(isTRUE(attr(root, "lossy")))
  outer <- nrow(root) == length(fit$opt$par) &&
    nrow(root) != length(fit$obj$env$par)
  key <- if (outer) "root_lossy_outer" else "root_lossy_joint"
  hit <- if (is.environment(fit$cache)) fit$cache[[key]]
  if (!is.null(hit) && identical(hit$root, root)) return(hit$lossy)
  out <- centered_root_lossy(fit, root, outer = outer)
  if (is.environment(fit$cache)) {
    assign(key, list(root = root, lossy = out), envir = fit$cache)
  }
  out
}

#' joint_probe_rows(), kept in the fit's cache for its names: the probes
#' of one fit read the same rows.
#'
#' @noRd
joint_probe_rows_of <- function(fit, names) {
  hit <- if (is.environment(fit$cache)) fit$cache$probe_rows
  if (!is.null(hit) && identical(hit$names, names)) return(hit$L)
  L <- joint_probe_rows(fit, names)
  if (is.environment(fit$cache)) {
    fit$cache$probe_rows <- list(names = names, L = L)
  }
  L
}

#' The warning of a fit whose joint covariance is read in the units of a
#' random slope's column far from zero (a block of outer_re_basis()) and
#' has no centered tape to take it on (centered_tape(): importance
#' sampling, a prior on an integrated component, or a tape that failed;
#' quadrature integrates only one coefficient per level, so no block of
#' its fits is centered). There the inner
#' Hessian near a singular Sigma loses digits, and in-sample fitted()
#' standard errors with the group effects came out up to 1280 times off
#' with no warning. Said by its
#' readers (joint_precision(), ranef() and coef()) and not by
#' sdreport, so that summary() and vcov(), which do not read it, stay
#' quiet. Once per fit, class `frmtmb_cert_se`. ranef() and coef() of
#' a centered fit with nothing repaired read the centered joint and keep
#' their digits (re_centered_exact()), so the message names them only
#' where they read the lossy joint: at x = 2000 + 0.1 z the check's loss
#' was 1.7e-4 for fitted() where ranef() was exact to 1e-12.
#'
#' @noRd
joint_lossy_warn <- function(fit) {
  if (is.environment(fit$cache)) {
    if (isTRUE(fit$cache$joint_lossy_said)) return(invisible(NULL))
    fit$cache$joint_lossy_said <- TRUE
  }
  sdr <- if (is.environment(fit$cache)) fit$cache$sdr
  readers <- if (re_centered_exact(fit, sdr)) {
    "in-sample predictions with the group effects"
  } else {
    paste("in-sample predictions with the group effects, the Est.Error",
          "of ranef() and coef()")
  }
  cert_say("The joint covariance of this fit's group effects is taken ",
              "in the units of a random slope's column far from zero, ",
              "where it is near singular, so the standard errors that ",
              "read it (", readers, ") can lose digits. ",
              "Center the column before the fit; without importance ",
              "sampling or a prior on an integrated coefficient they are ",
              "taken in centered coordinates", cert = "joint_lossy")
  invisible(NULL)
}
