# brms's return shapes for a maximum-likelihood fit (since 0.61.0).
#
# brms summarizes posterior draws and reports `Estimate`, `Est.Error`
# and two quantile columns. A maximum-likelihood fit has no draws, so
# the columns are kept and their CONTENT is the frequentist analogue:
# `Est.Error` is a standard error and the `Q` columns are the ends of a
# Wald interval at those probabilities. The alternative, inventing new
# column names, would break every ported brms script for a difference
# that the documentation can state once.

#' Validate brms's `probs` and give the column names it implies.
#'
#' brms writes `Q2.5`, `Q97.5`, `Q10`, `Q65`: the letter Q and the
#' probability in percent, with no padding and no trailing zeros. Two
#' probabilities is brms's default and not a rule; `probs = 0.65` is one
#' column and `probs = NULL` is none.
#'
#' @noRd
brms_prob_cols <- function(probs) {
  if (is.null(probs) || !length(probs)) return(character(0))
  if (!is.numeric(probs) || anyNA(probs) || any(probs < 0) ||
      any(probs > 1)) {
    frm_stop("`probs` must be probabilities in [0, 1], not ",
             arg_desc(probs), call. = FALSE)
  }
  paste0("Q", format(probs * 100, trim = TRUE, scientific = FALSE,
                     drop0trailing = TRUE))
}

#' brms's summary columns from a point estimate and a standard error.
#'
#' The Q columns are a Wald interval, `est + qnorm(p) * se`, which is
#' the interval [confint.frmtmb_fit()] reports for a coefficient. A row
#' whose standard error could not be recovered gets `NA` there rather
#' than a bound built from `NaN`.
#'
#' @noRd
brms_summary_matrix <- function(est, se, probs = c(0.025, 0.975),
                                rownames = NULL) {
  est <- as.numeric(est)
  se <- if (is.null(se)) rep(NA_real_, length(est)) else as.numeric(se)
  qs <- lapply(probs %||% numeric(0),
               function(p) est + stats::qnorm(p) * se)
  out <- cbind(Estimate = est, `Est.Error` = se)
  if (length(qs)) out <- cbind(out, do.call(cbind, qs))
  colnames(out) <- c("Estimate", "Est.Error", brms_prob_cols(probs))
  rownames(out) <- rownames
  out
}

#' The same summary for a matrix-valued prediction: one `Estimate`,
#' `Est.Error` and quantile layer per column of `m`, stacked into brms's
#' `n x ncol x K` array.
#'
#' @noRd
brms_summary_array <- function(m, se, probs = c(0.025, 0.975),
                               third = NULL) {
  m <- as.matrix(m)
  if (is.null(se)) se <- array(NA_real_, dim(m))
  cn <- c("Estimate", "Est.Error", brms_prob_cols(probs))
  out <- array(NA_real_, c(nrow(m), length(cn), ncol(m)),
               dimnames = list(rownames(m), cn, third %||% colnames(m)))
  for (k in seq_len(ncol(m))) {
    out[, , k] <- brms_summary_matrix(m[, k], se[, k], probs)
  }
  out
}

#' Summarize simulated draws the way brms summarizes posterior draws:
#' the mean (or median under `robust`), the spread, and the empirical
#' quantiles of the draws themselves.
#'
#' The quantiles here are NOT a Wald interval: `predict()` has real
#' draws, because it simulates, so its interval is the simulation's own
#' and carries the family's skew and its discreteness.
#'
#' @noRd
brms_summarize_draws <- function(d, probs = c(0.025, 0.975),
                                 robust = FALSE) {
  d <- as.matrix(d)
  # na.rm throughout: a simulated replicate that drew a non-finite
  # distributional parameter is NA in the draws matrix, and the
  # summary is taken over the replicates that are there. With no NAs
  # these are the same numbers.
  ctr <- if (robust) {
    function(x) stats::median(x, na.rm = TRUE)
  } else {
    function(x) mean(x, na.rm = TRUE)
  }
  spr <- if (robust) {
    function(x) stats::mad(x, na.rm = TRUE)
  } else {
    function(x) stats::sd(x, na.rm = TRUE)
  }
  est <- apply(d, 2L, ctr)
  err <- apply(d, 2L, spr)
  out <- cbind(Estimate = est, `Est.Error` = err)
  for (p in probs %||% numeric(0)) {
    out <- cbind(out, apply(d, 2L, stats::quantile, probs = p,
                            names = FALSE, na.rm = TRUE))
  }
  colnames(out) <- c("Estimate", "Est.Error", brms_prob_cols(probs))
  # brms leaves the row dimnames NULL on fitted(), residuals() and
  # predict()
  rownames(out) <- NULL
  out
}

#' The population-level parameters that are NOT rows of
#' `brms_coef_table()`: an ordinal fit's thresholds and its `cs()`
#' coefficients.
#'
#' Both live in `extra_names` components of the parameter template
#' rather than in `beta` or `betad`, so the coefficient machinery never
#' saw them and `fixef()` on `bf(ord ~ x) + cumulative()` reported one
#' row where brms reports three. brms treats them as population-level
#' parameters: `fixef()`, `vcov()` and `summary()$fixed` all carry
#' `Intercept[1]`, `Intercept[2]`, `x`, and `z[1]`, `z[2]` for `cs(z)`.
#'
#' Each block names the template component it reads, the reported
#' values, and the map from the internal vector to them, which is the
#' identity for a `cs()` coefficient and the family's threshold map
#' otherwise. The covariance needs that map's derivative, so it is
#' carried rather than the values alone. `inv` is the inverse map, from
#' the reported values back to the internal vector, or `NULL` when the
#' family declares none (`post$ord_thresholds_raw`); frmtmb.sample reads
#' it to store draws under the reported names.
#'
#' In a multivariate model each ordinal response has its own
#' threshold block, stored under a name that carries the response
#' (`extra_tpl_name()`), so each gets its own rows,
#' `o_Intercept[1]` in brms's spelling.
#'
#' @noRd
brms_extra_fixef <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  est <- fit$estimates
  out <- list()
  lp_dp <- function(lp) {
    paste(lp[["resp"]] %||% NA_character_, lp[["dpar"]], sep = ":")
  }
  # one block per ordinal predictor: an ordinal mixture's components
  # each report their thresholds, b_mu1_Intercept[k], b_mu2_Intercept[k],
  # and under order = "mu" two of them read the same template component
  for (ob in ord_lp_blocks(fit$frame, fit$spec)) {
    lp <- ob$lp
    comp <- ob$comp
    raw <- est[[comp]]
    # an EMPTY block still has thresholds, all at 0: sum-to-zero
    # vectors of one threshold each, which brms reports as 0
    if (is.null(tpl[[comp]]) || is.null(raw)) next
    fam <- ob$fam
    map <- local({
      fam_ <- fam
      function(r) ord_threshold_values(fam_, r)
    })
    # a family with no forward map reports the internal vector itself,
    # so its inverse is the identity; one that maps without declaring
    # the way back gets none, and its draws keep the internal names
    inv <- if (is.null(fam[["post"]][["ord_thresholds"]])) identity else
      fam[["post"]][["ord_thresholds_raw"]]
    v <- map(as.numeric(raw))
    pre <- brms_lp_prefix(fit, lp)
    out[[length(out) + 1L]] <- list(
      comp = comp, cls = "b", is_int = TRUE, dp = lp_dp(lp),
      key = coef_block_key(fit, lp),
      names = paste0(brms_usc(pre, "Intercept"), "[",
                     thres_labels(fam, length(v)), "]"),
      values = v, raw = as.numeric(raw), map = map, inv = inv)
  }
  for (lp in fit$frame[["linpreds"]]) {
    for (ct in lp[["cs"]] %||% list()) {
      v <- as.numeric(est[[ct[["par"]]]])
      if (!length(v)) next
      lab <- brms_rename(sub("^cs", "", ct[["label"]]))
      pre <- brms_lp_prefix(fit, lp)
      out[[length(out) + 1L]] <- list(
        comp = ct[["par"]], cls = "bcs", is_int = FALSE, dp = lp_dp(lp),
        key = coef_block_key(fit, lp),
        names = paste0(brms_usc(pre, lab), "[", seq_along(v), "]"),
        values = v, raw = v, map = identity, inv = identity)
    }
  }
  out
}

#' brms's population-level rows: which rows of `brms_coef_table()` they
#' are, which come from `brms_extra_fixef()` instead, their brms names
#' with the class prefix dropped, and brms's own ORDER.
#'
#' The order is brms's Stan parameter order and is not frmtmb's
#' linear-predictor order: brms holds each predictor's intercept in a
#' scalar of its own ahead of the `b` vector, so every intercept comes
#' first, then the ordinary coefficients predictor by predictor, then
#' the spline (`bs_`), monotonic (`bsp_`) and category-specific
#' (`bcs_`) blocks. A ported script indexes `fixef(fit)[3, ]`, so the
#' order is part of the shape.
#'
#' `idx` indexes the coefficient table and is `NA` on an extra row;
#' `blk` and `pos` index `extra` and are `NA` on a coefficient row.
#'
#' @noRd
brms_fixef_rows <- function(fit) {
  tab <- brms_coef_table(fit)
  keep <- which(!tab$natural)
  ex <- brms_extra_fixef(fit)
  nm <- sub("^(b|bs|bsp|bcs)_", "", tab$brms[keep])
  cls <- sub("^(b|bs|bsp|bcs)_.*$", "\\1", tab$brms[keep])
  cls[!cls %in% c("b", "bs", "bsp", "bcs")] <- "b"
  # the internal name is the design column, which is where "(Intercept)"
  # is written; the brms name would also match a covariate called
  # Intercept
  is_int <- grepl("[(]Intercept[)]$", tab$internal[keep])
  # brms's `0 + Intercept` (or center = FALSE) intercept is an element of
  # the b vector, so it keeps its column's place instead of leading. So
  # is a nonlinear parameter's, whose sub-formula brms never centers
  for (lp in fit$frame[["linpreds"]]) {
    nlp <- if (!is.null(lp[["resp"]])) {
      fit$spec$responses[[lp[["resp"]]]][["nlpars"]]
    }
    if (isFALSE(lp[["center"]]) || lp[["dpar"]] %in% nlp) {
      is_int[keep %in% brms_lp_rows(lp, tab)] <- FALSE
    }
  }
  dp <- paste(tab$resp[keep], tab$dpar[keep], sep = ":")
  idx <- keep
  blk <- rep(NA_integer_, length(keep))
  pos <- rep(NA_integer_, length(keep))
  # a threshold is an intercept of the predictor it belongs to and
  # sorts ahead of that predictor's other intercepts, which is where
  # brms puts it; the tie-break below is what places it
  tie <- rep(0L, length(keep))
  # brms numbers its special terms in terms() order, every main effect
  # ahead of every interaction. The frame already sorts mo() columns
  # that way; a mi(x) * z design keeps mi(x):z ahead of mi(x), so the
  # interaction order is a tie-break of its own
  sp_ord <- ifelse(cls == "bsp",
                   1L + lengths(regmatches(tab$internal[keep],
                                           gregexpr(":", tab$internal[keep],
                                                    fixed = TRUE))),
                   0L)
  for (b in seq_along(ex)) {
    e <- ex[[b]]
    k <- length(e$names)
    nm <- c(nm, e$names)
    cls <- c(cls, rep(e$cls, k))
    is_int <- c(is_int, rep(e$is_int, k))
    dp <- c(dp, rep(e$dp, k))
    idx <- c(idx, rep(NA_integer_, k))
    blk <- c(blk, rep(b, k))
    pos <- c(pos, seq_len(k))
    tie <- c(tie, rep(-1L, k))
    sp_ord <- c(sp_ord, rep(0L, k))
  }
  if (!length(nm)) {
    return(list(idx = integer(0), names = character(0),
                blk = integer(0), pos = integer(0), extra = ex))
  }
  rank <- match(cls, c("b", "bs", "bsp", "bcs"))
  dpr <- match(dp, unique(dp))
  # brms declares a multivariate model's parameters response by
  # response, each response's predictors together: sigma_yn_Intercept
  # before y_Intercept when yn comes first
  rp <- sub(":.*$", "", dp)
  rr <- match(rp, unique(c(names(fit$spec$responses), rp)))
  ord <- order(rank, !is_int, rr, dpr, tie, sp_ord, seq_along(nm))
  list(idx = idx[ord], names = nm[ord], blk = blk[ord], pos = pos[ord],
       extra = ex)
}

#' The estimates of every `brms_fixef_rows()` row, in that order.
#'
#' @noRd
brms_fixef_values <- function(fit, rows = brms_fixef_rows(fit)) {
  cf <- fixef_estimated(fit)
  out <- numeric(length(rows$names))
  co <- !is.na(rows$idx)
  out[co] <- cf[rows$idx[co]]
  for (i in which(!co)) {
    out[i] <- rows$extra[[rows$blk[i]]]$values[rows$pos[i]]
  }
  stats::setNames(out, rows$names)
}

#' The covariance of the `brms_fixef_rows()` rows, when some of them
#' are `brms_extra_fixef()` blocks.
#'
#' `vcov_estimated()` covers `beta` and `betad` only, so a joint matrix
#' has to come from somewhere that also holds `tau_raw` and the `cs()`
#' components. `hyp_par_cov()` is that place: it already assembles them
#' under both the maximum-likelihood and the REML parameterization, and
#' `hypothesis()` reads the same matrix.
#'
#' A threshold is a nonlinear function of the internal vector when the
#' family estimates increments, so the block is a delta method rather
#' than a subset. The derivative is taken numerically from the map the
#' FAMILY declares, so an ordinal family shipped by another package is
#' covered; a hand-written derivative for the four built-in ones would
#' not be.
#'
#' @noRd
brms_fixef_extra_vcov <- function(fit, rows) {
  pc <- hyp_par_cov(fit)
  tab <- brms_coef_table(fit)
  n_beta <- attr(tab, "n_beta")
  cpos <- function(cp) which(pc$comp == cp)
  A <- matrix(0, length(rows$names), length(pc$comp))
  for (i in seq_along(rows$names)) {
    j <- rows$idx[i]
    if (!is.na(j)) {
      p <- if (j <= n_beta) cpos("beta")[j] else cpos("betad")[j - n_beta]
      if (is.na(p)) return(NULL)
      A[i, p] <- 1
      next
    }
    e <- rows$extra[[rows$blk[i]]]
    p <- cpos(e$comp)
    if (length(p) != length(e$raw)) return(NULL)
    A[i, p] <- fd_gradient_row(e$map, e$raw, rows$pos[i])
  }
  # the covariance without the lost directions, and NaN for a row that
  # moves along one, so a lost parameter does not take the others (RB2)
  V <- if (is.null(pc$root)) A %*% pc$Vp %*% t(A) else {
    tcrossprod(A %*% pc$root)
  }
  bad <- attr(hyp_prop_var(pc, A), "lost")
  # a variance of 0 on a row that reads estimated parameters is never a
  # standard error (sdr_nan_nonpos()): the factor's rows of a lost
  # parameter are 0, and where jc_nonest() does not mark the row, a lost
  # threshold showed 0 and an interval of zero width (reference BLAS)
  bad <- bad | (rowSums(A != 0) > 0 & !(diag(V) > 0))
  V[bad, ] <- NaN
  V[, bad] <- NaN
  dimnames(V) <- list(rows$names, rows$names)
  V
}

#' Row `k` of the Jacobian of `f` at `x`, by central differences.
#'
#' @noRd
fd_gradient_row <- function(f, x, k, eps = 1e-6) {
  g <- numeric(length(x))
  for (j in seq_along(x)) {
    h <- eps * max(1, abs(x[j]))
    xp <- xm <- x
    xp[j] <- x[j] + h
    xm[j] <- x[j] - h
    g[j] <- (f(xp)[k] - f(xm)[k]) / (2 * h)
  }
  g
}

#' brms's `pars` filter: keep the named rows, in the order given, and
#' error on a name the object does not have.
#'
#' brms matches exactly, so `pars = "Trt1"` does not also take
#' `Trt1:Age`.
#'
#' @noRd
brms_pars_filter <- function(x, pars, what) {
  if (is.null(pars)) return(x)
  if (!is.character(pars) || anyNA(pars)) {
    frm_stop("`pars` must be a character vector of row names, or NULL ",
             "for all of them, not ", arg_desc(pars), call. = FALSE)
  }
  hit <- match(pars, rownames(x))
  if (anyNA(hit)) {
    frm_stop(what, ": no such parameter(s): ",
             paste0("'", pars[is.na(hit)], "'", collapse = ", "),
             ". Available: ", paste(rownames(x), collapse = ", "),
             call. = FALSE)
  }
  x[hit, , drop = FALSE]
}

#' The outer parameter vector of a fit, and the inverse.
#'
#' `outer_par_map()` already names the outer vector in the order
#' `vcov(full = TRUE)` and `confint()` use, so a value vector in that
#' order can be written back into the estimate list component by
#' component. This is the seam a delta method or a joint draw needs: it
#' perturbs the parameters and re-reads whatever function of them is
#' wanted, instead of a second, hand-written derivative for each one.
#'
#' The cache is dropped with the values, because a stored `sdreport`
#' belongs to the estimates it was computed at.
#'
#' @noRd
fit_outer_vector <- function(fit, map = outer_par_map(fit)) {
  est <- fit$estimates
  out <- numeric(length(map$names))
  for (cp in unique(map$comp)) {
    k <- which(map$comp == cp)
    v <- est[[cp]]
    if (cp == "betad" && length(fx <- fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fx]
    }
    out[k] <- as.numeric(v)
  }
  stats::setNames(out, map$names)
}

#' @noRd
fit_set_outer <- function(fit, v, map = outer_par_map(fit)) {
  est <- fit$estimates
  for (cp in unique(map$comp)) {
    k <- which(map$comp == cp)
    if (cp == "betad" && length(fx <- fit$frame[["betad_fixed_idx"]])) {
      pos <- setdiff(seq_along(est[[cp]]), fx)
      est[[cp]][pos] <- v[k]
    } else {
      est[[cp]][] <- v[k]
    }
  }
  fit$estimates <- est
  fit$cache <- new.env(parent = emptyenv())
  fit
}

#' The parameters a draw from the estimates' asymptotic law perturbs,
#' and their joint covariance.
#'
#' Under ML these are the outer parameters and `vcov(full = TRUE)`,
#' unchanged. Under REML or `control(profile = TRUE)` the fixed effects
#' are integrated out, so they are NOT outer parameters, and a draw over
#' the outer vector alone left them at their estimates: `predict()`'s
#' interval dropped the fixed-effect uncertainty on every such fit
#' (1.0147 against the analytic 1.1611 at an extrapolated point). Here
#' `beta` joins the draw, with its covariance taken jointly with the
#' outer parameters from the joint precision, the source
#' `vcov_estimated()` reads under the same modes.
#'
#' Returns `list(map, V)`; `V` is `NULL` when the covariance is not
#' usable.
#'
#' @noRd
fit_draw_space <- function(fit) {
  # the catches below read any failure as a covariance that did not come
  # back, and predict() then warns and draws at the estimates; a part of
  # the model from an absent package is a refusal instead
  require_model_packages(fit)
  require_structure_packages(fit)
  se_flush_deferred(fit)
  map <- outer_par_map(fit)
  V <- tryCatch(suppressWarnings(vcov(fit, full = TRUE)),
                error = keep_missing(NULL))
  nb <- length(fit$frame[["par_template"]][["beta"]])
  if (!(fit$REML || isTRUE(fit$control$profile)) || nb == 0L) {
    # a lost standard error is NaN in vcov(), and a product of it is NaN
    # in every row; the covariance sdr_rescue() keeps for propagation
    # holds the lost directions at their estimates, and `null` spans
    # them so that a row moving along one gets NaN (jc_nonest())
    sdr <- tryCatch(sdr_of(fit), error = keep_missing(NULL))
    Vp <- sdr$cov_fixed_prop
    if (length(sdr$se_lost) && !is.null(Vp) && !is.null(V) &&
          all(dim(Vp) == dim(V))) {
      dimnames(Vp) <- dimnames(V)
      # the coefficient of a mo() term on one value is lost, and no
      # prediction reads it: the term is 0 on every row of any data it
      # takes. Held at its estimate (variance 0), it leaves every draw
      # right, where its loss sent predict() to the plug-in fallback
      cpos <- mo_const_outer_pos(fit, map)
      lost_pos <- match(names(sdr$se_lost), map$names)
      if (length(cpos)) {
        Vp[cpos, ] <- 0
        Vp[, cpos] <- 0
      }
      return(list(map = map, V = Vp,
                  jc = list(null = sdr$se_null, flat = sdr$se_null_flat,
                            units = fit$par_units,
                            boundary = se_null_boundary(fit, sdr)),
                  # a family's limiting case ("limit", draw_limit_quiet())
                  # is held like a variance component at zero, and
                  # predict() puts the raw row of a parameter at its end
                  # back (draw_limit_restore()); any other "limit" is a
                  # fit with no maximum, which no law describes
                  boundary_only = all(
                    sdr$se_lost == "boundary" |
                      (sdr$se_lost == "limit" &
                         draw_limit_quiet(fit, sdr$se_lost))),
                  raw = sdr$cov_fixed_raw, lost = sdr$se_lost,
                  # nor does a prediction move along the shift that the
                  # theta<k> of a mixture(refcat = NA) share
                  unread_only = !anyNA(lost_pos) &&
                    ((length(cpos) > 0L && all(lost_pos %in% cpos)) ||
                       mixture_shift_only(fit, map, lost_pos,
                                          NCOL(sdr$se_null)))))
    }
    # a covariance held as a factor (se_reparam_cov()) is drawn and
    # propagated through it
    return(list(map = map, V = V, root = sdr$cov_fixed_root))
  }
  bn <- names(fit$frame[["par_template"]][["beta"]])
  if (is.null(bn)) bn <- paste0("beta_", seq_len(nb))
  map <- list(names = c(bn, map$names), comp = c(rep("beta", nb), map$comp))
  Q <- joint_precision(fit)
  jw <- tryCatch(joint_cov_whole(fit, Q), error = keep_missing(NULL))
  Vall <- jw$V
  rn <- rownames(Q)
  keep <- c(which(rn == "beta"),
            unlist(lapply(unique(map$comp[-seq_len(nb)]),
                          function(cp) which(rn == cp))))
  if (is.null(Vall) || length(keep) != length(map$names)) {
    return(list(map = map, V = NULL))
  }
  V <- as.matrix(Vall[keep, keep, drop = FALSE])
  dimnames(V) <- list(map$names, map$names)
  root <- if (!is.null(jw$root)) {
    square_root_rows(jw$root[keep, , drop = FALSE])
  }
  if (!is.null(root)) rownames(root) <- map$names
  sdr <- sdr_of(fit)
  if (is.null(jw$jc) || !length(sdr$se_lost)) {
    return(list(map = map, V = V, root = root))
  }
  # the repaired covariance (joint_cov_whole()) holds the lost directions
  # at their estimates, as the branch above does; `jc` lets a row that
  # moves along one get NaN, and predict() reads it as that branch's
  list(map = map, V = V, root = root,
       jc = jc_at(jw$jc, keep, V, se_null_boundary(fit, sdr)),
       boundary_only = all(
         sdr$se_lost == "boundary" |
           (sdr$se_lost == "limit" & draw_limit_quiet(fit, sdr$se_lost))),
       lost = sdr$se_lost)
}

#' Delta-method standard errors of a matrix-valued function of the outer
#' parameters, by central differences.
#'
#' Used where no analytic gradient exists: the ordinal and categorical
#' category probabilities, which depend on the thresholds and the
#' category-specific coefficients as well as on the linear predictor.
#' The step is relative to each parameter's own scale so that a
#' threshold and a log standard deviation are perturbed comparably, and
#' it falls back to the absolute step at a parameter estimated near
#' zero.
#'
#' Returns `NULL` when there is no covariance, so that the caller reports
#' `NA`, and `NaN` for every output when the covariance is not finite: the
#' standard errors are lost, as vcov() and frm_linpred() show them.
#'
#' Three routes for the group-effect columns, cheapest first:
#'
#' - `b_chain`, the chain rule through one linear predictor: each entry
#'   names a predictor (`key`), the effects it carries (`idx`) and their
#'   design rows (`Z`). An output row depends on those effects only
#'   through its own `eta`, which is linear in them, so
#'   `d out / d b = (d out / d eta) Z`, and `d out / d eta` on EVERY row
#'   is one pair of evaluations with that predictor's `eta` moved by a
#'   step (`fit$eta_shift`, read by `lp_eta_design()`). A smooth or a
#'   `gp()` block whose rows load every column, which no batch can
#'   attribute, costs one pair here instead of one per coefficient.
#'   `extra` entries add `(d out / d eta)^2` times the variance that is
#'   not coefficient uncertainty, an exact `gp()`'s kriging variance or a
#'   new level's, on that predictor.
#' - `b_batch`, from `re_b_batches()`: a block whose rows each load at
#'   most one of its effects, perturbed together and attributed by row.
#' - one pair per effect for whatever is left.
#'
#' The routes mix: the quadratic form is taken over the whole joint
#' covariance, the batched effects held as one (column, value) pair per
#' output position.
#'
#' @noRd
fit_fd_se <- function(fit, f, eps = 1e-5, b_idx = NULL, b_batch = NULL,
                      b_chain = NULL, extra = NULL) {
  ds <- fit_draw_space(fit)
  V <- ds$V
  map <- ds$map
  nbd <- 0L
  if (length(b_idx)) {
    # the group effects at the levels the fit saw join the perturbed
    # vector, with their covariance taken JOINTLY with the parameters
    # from the joint precision: the delta-method twin of the conditional
    # draw predict() takes (predict_b_drawer())
    Vb <- fd_joint_cov(fit, map, b_idx)
    if (!is.null(Vb)) {
      V <- Vb
      nbd <- length(b_idx)
    } else {
      # a marginalized (quadrature) objective has no b rows to pair the
      # perturbation with; the standard error is then conditional on the
      # modes, which is a missing variance component and is said out loud
      warn_modes_conditional_se()
    }
  }
  if (is.null(V)) return(NULL)
  if (!all(is.finite(V))) return(fd_se_nonfinite(fit, f))
  jc <- ds$jc
  v0 <- fit_outer_vector(fit, map)
  b0 <- fit$estimates[["b"]]
  m0 <- as.matrix(f(fit))
  p <- length(v0)
  # On a covariance held as a factor (se_reparam_cov()) a column per
  # parameter fails twice: a relative step on a raw polynomial's top
  # coefficient moves the predictor by many standard errors, and J V J'
  # loses every digit. The output is differenced along each column of
  # the factor instead, a step of a thousandth of a standard error, and
  # V keeps only what the factor does not carry (the group effects'
  # conditional covariance).
  K <- NULL
  if (!is.null(ds$root)) {
    K <- if (nbd) fd_joint_root(fit, map, b_idx) else {
      list(K = ds$root, Vrest = matrix(0, p, p))
    }
    if (!is.null(K)) V <- K$Vrest
  }
  # J is (n * K) x p: one column per outer parameter, flattened the way
  # as.vector() flattens the prediction, so the quadratic form below is
  # elementwise over the same flattening. The group effects do NOT get a
  # column each unless they have to: a column per level made this matrix
  # (n * K) x (p + levels), which is where the time and the memory went
  # on a fit with many levels.
  J <- matrix(if (is.null(K)) NA_real_ else 0, length(m0), p)
  # the factor's columns replace these (below), but for the estimability
  # test (jc_nonest()), which reads the whole gradient: a lost parameter
  # is held, and carries nothing in the factor
  jn <- if (is.null(K) || !is.null(jc)) seq_len(p)
  for (j in jn) {
    h <- eps * max(1, abs(v0[j]))
    vp <- v0; vp[j] <- vp[j] + h
    vm <- v0; vm[j] <- vm[j] - h
    up <- as.vector(as.matrix(f(fit_set_outer(fit, vp, map))))
    dn <- as.vector(as.matrix(f(fit_set_outer(fit, vm, map))))
    J[, j] <- (up - dn) / (2 * h)
  }
  if (!is.null(K) && !is.null(jc) && NCOL(jc$null)) {
    J <- fd_null_exact(fit, f, J, jc, v0, map)
  }
  nr <- nrow(m0)
  nk <- max(1L, length(m0) %/% max(1L, nr))
  # d out / d eta of one predictor on every row, from ONE pair of
  # evaluations with its eta moved; memoized, since the chain columns
  # and the extra variance of one predictor read the same derivative
  geta <- new.env(parent = emptyenv())
  g_of <- function(key) {
    if (is.null(geta[[key]])) {
      shifted <- function(step) {
        g <- fit
        g[["eta_shift"]] <- list(key = key, h = step)
        g$cache <- new.env(parent = emptyenv())
        as.vector(as.matrix(f(g)))
      }
      geta[[key]] <- (shifted(eps) - shifted(-eps)) / (2 * eps)
    }
    geta[[key]]
  }
  Jx <- NULL
  dense_k <- integer(0)
  parts <- list()
  if (nbd) {
    # a fresh cache with the perturbed values, for the reason
    # fit_set_outer() gives: a stored sdreport, joint precision or
    # covariance belongs to the estimates it was computed at, and a
    # list copy shares the ORIGINAL fit's cache environment
    perturb <- function(idx, step) {
      g <- fit
      g$estimates[["b"]][idx] <- b0[idx] + step
      g$cache <- new.env(parent = emptyenv())
      as.vector(as.matrix(f(g)))
    }
    covered <- rep(FALSE, nbd)
    for (ch in b_chain %||% list()) {
      k <- match(ch$idx, b_idx)
      if (anyNA(k) || any(covered[k]) || nrow(ch$Z) != nr) next
      # the output's flattening is column-major over n x K, so the
      # design row of output position (r, k) is row r
      Zr <- ch$Z[rep(seq_len(nr), times = nk), , drop = FALSE]
      Jx <- cbind(Jx, g_of(ch$key) * Zr)
      dense_k <- c(dense_k, k)
      covered[k] <- TRUE
    }
    for (bt in b_batch %||% list()) {
      k <- match(bt$idx, b_idx)
      if (anyNA(k) || any(covered[k]) || length(bt$owner) != nr) next
      h <- eps * pmax(1, abs(b0[bt$idx]))
      up <- perturb(bt$idx, h)
      dn <- perturb(bt$idx, -h)
      # each row belongs to at most one effect of this batch
      # (re_b_batches() checks it), so the difference seen on that row is
      # that effect's alone and every other entry of its column is
      # exactly zero. The column index and the value are kept per output
      # position instead of a column of zeros per level, which is what
      # made the dense Jacobian (n * K) x (p + levels).
      own <- rep(bt$owner, times = nk)
      val <- numeric(length(up))
      ok <- !is.na(own)
      val[ok] <- (up[ok] - dn[ok]) / (2 * h[own[ok]])
      col <- ifelse(ok, k[own], NA_integer_)
      parts[[length(parts) + 1L]] <- list(col = col, val = val)
      covered[k] <- TRUE
    }
    # one effect at a time for what neither route covers (a
    # multi-membership term, an rr block): the small ones
    for (k in which(!covered)) {
      j <- b_idx[k]
      h <- eps * max(1, abs(b0[j]))
      Jx <- cbind(Jx, (perturb(j, h) - perturb(j, -h)) / (2 * h))
      dense_k <- c(dense_k, k)
    }
  }
  Jd <- if (is.null(Jx)) J else cbind(J, Jx)
  dpos <- c(seq_len(p), p + dense_k)
  var_out <- rowSums((Jd %*% V[dpos, dpos, drop = FALSE]) * Jd)
  if (length(parts)) {
    # var = Jd' Vdd Jd + 2 Jd' Vdb Jb + Jb' Vbb Jb, with the b part held
    # as one (column, value) pair per batch per output position rather
    # than as a matrix of mostly zeros
    Vdb <- V[dpos, p + seq_len(nbd), drop = FALSE]
    Vbb <- V[p + seq_len(nbd), p + seq_len(nbd), drop = FALSE]
    for (a in parts) {
      ca <- ifelse(is.na(a$col), 1L, a$col)
      var_out <- var_out +
        2 * a$val * rowSums(Jd * t(Vdb)[ca, , drop = FALSE])
      for (b in parts) {
        cb <- ifelse(is.na(b$col), 1L, b$col)
        var_out <- var_out + a$val * b$val * Vbb[cbind(ca, cb)]
      }
    }
  }
  # the variance that is not coefficient uncertainty, through the same
  # derivative: an exact gp()'s kriging variance at an unseen position,
  # a new level's draw
  for (ex in extra %||% list()) {
    if (length(ex$var) != nr || !any(ex$var > 0)) next
    var_out <- var_out + g_of(ex$key)^2 * rep(ex$var, times = nk)
  }
  if (!is.null(K)) {
    along <- function(k, s) {
      g <- fit_set_outer(fit, v0 + s * K$K[seq_len(p), k], map)
      if (nbd) g$estimates[["b"]][b_idx] <- b0[b_idx] +
          s * K$K[p + seq_len(nbd), k]
      as.vector(as.matrix(f(g)))
    }
    for (k in seq_len(ncol(K$K))) {
      var_out <- var_out +
        ((along(k, fd_root_step) - along(k, -fd_root_step)) /
           (2 * fd_root_step))^2
    }
  }
  se <- sqrt(pmax(0, var_out))
  if (!is.null(jc) && (NCOL(jc$null) || length(jc$lost_pos))) {
    # an output that moves along a lost direction has no standard error;
    # one warning, unless the directions are only variance components at
    # their boundary, which the fit's boundary message named
    # the J of a lost direction holds an exact gp()'s field, as
    # gp_null_at_field() says, and the columns above hold its z
    Jn <- J
    th_p <- which(map$comp == "theta")
    for (bk in fit$frame[["re_blocks"]] %||% list()) {
      if (identical(bk[["covstruct"]], "gp") && length(th_p)) {
        Jn[, th_p[bk[["theta_idx"]]]] <- 0
      }
    }
    # but a length scale the data do not determine moves an output at an
    # unseen position, by how much is read over its whole range and not at
    # the estimate (gp_krig_reads())
    gone <- th_p[gp_lost_scales(fit)]
    if (length(gone) && length(jc$boundary) == NCOL(jc$null)) {
      # no boundary message names it
      jc$boundary <- jc$boundary &
        colSums(as.matrix(jc$null)[gone, , drop = FALSE] != 0) == 0
    }
    for (j in gone) {
      mv <- vapply(c(-gp_far_log, gp_far_log), function(t) {
        v <- v0
        v[j] <- t
        abs(as.vector(as.matrix(f(fit_set_outer(fit, v, map)))) -
              as.vector(m0))
      }, numeric(length(m0)))
      Jn[, j] <- pmax(mv[seq_along(m0)], mv[length(m0) + seq_along(m0)])
    }
    bad <- jc_nonest(jc, Jn, seq_len(p))
    se[bad] <- NaN
    warn <- bad
    if (any(bad) && any(jc$boundary)) {
      warn <- bad & jc_nonest(jc_drop_boundary(jc), Jn, seq_len(p))
    }
    se_pred_warn(warn, fit = fit)
  }
  matrix(se, nrow(m0), ncol(m0), dimnames = dimnames(m0))
}

#' The answer of fit_fd_se() when the covariance it would propagate is
#' not finite: `NaN` for every output, with a warning worded by the
#' reasons the joint covariance carries (se_pred_warn()). A cumulative
#' REML fit that stopped with every outer parameter lost ("nocurv") gave
#' fitted() NaN in 900 of 900 entries with only the fit's convergence
#' warning.
#'
#' @noRd
fd_se_nonfinite <- function(fit, f) {
  m0 <- as.matrix(f(fit))
  jc <- tryCatch(get_joint_cov(fit), error = keep_missing(NULL))
  why <- jc$lost_why
  bad <- rep(TRUE, length(m0))
  if (any(why %in% "repair")) attr(bad, "repair") <- bad
  if (length(why) && all(why %in% c("nocurv", ald_se_reason))) {
    attr(bad, "nocurv") <- bad
  }
  se_pred_warn(bad, fit = fit)
  m0[] <- NaN
  m0
}

#' `J` with its product along each lost direction (`jc$null`, over the
#' drawn parameters `v0`) replaced by a difference of the output along the
#' direction itself, `J + (D - J N) N^+`, so that `J N = D`.
#'
#' Under REML the direction is lifted into the coefficients
#' (joint_cov_lift()), and an estimable prediction's `J N` is a
#' cancellation of terms the size of the coefficients of a raw
#' polynomial: differenced one coefficient at a time, its error was
#' larger than the cosine jc_nonest() tests. Along the direction the
#' output barely moves, and one pair of evaluations a thousandth of a
#' unit-diagonal unit out measures it. Each column of `J` keeps its own
#' differences; `|J|` is the test's denominator.
#'
#' @noRd
fd_null_exact <- function(fit, f, J, jc, v0, map) {
  N <- as.matrix(jc$null)
  p <- length(v0)
  if (nrow(N) != p) return(J)
  s <- if (length(jc$flat$dscale) == p) jc$flat$dscale else {
    1 / (jc$units %||% rep(1, p))
  }
  s[!is.finite(s) | !(s > 0)] <- 1
  D <- matrix(0, nrow(J), ncol(N))
  for (k in seq_len(ncol(N))) {
    nn <- sqrt(sum((N[, k] * s)^2))
    if (!(nn > 0)) next
    h <- fd_root_step / nn
    up <- as.vector(as.matrix(f(fit_set_outer(fit, v0 + h * N[, k], map))))
    dn <- as.vector(as.matrix(f(fit_set_outer(fit, v0 - h * N[, k], map))))
    D[, k] <- (up - dn) / (2 * h)
  }
  Np <- tryCatch(solve(crossprod(N), t(N)), error = function(e) NULL)
  if (is.null(Np) || !all(is.finite(D))) return(J)
  J + (D - J %*% N) %*% Np
}

#' The joint covariance of the drawn parameters and the group effects
#' `b_idx`, from the inverse of the joint precision, in the order
#' `c(map$names, b_idx)`. `NULL` when the joint precision has no `b`
#' rows (a quadrature fit) or does not line up with the parameters.
#'
#' @noRd
fd_joint_cov <- function(fit, map, b_idx) {
  jc <- get_joint_cov(fit)
  rn <- jc$names
  if (is.null(rn) || !any(rn == "b")) return(NULL)
  pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))
  pos_b <- which(rn == "b")
  if (length(pos_d) != length(map$names) ||
        length(pos_b) != length(fit$estimates[["b"]])) {
    return(NULL)
  }
  pos <- c(pos_d, pos_b[b_idx])
  as.matrix(jc$V[pos, pos, drop = FALSE])
}

#' The factor of the joint covariance over the drawn parameters and the
#' group effects `b_idx` (fd_joint_cov()'s rows), and the part it does
#' not carry: `list(K, Vrest)` with that block of the joint covariance
#' equal to `Vrest + K K'`, or NULL.
#'
#' @noRd
fd_joint_root <- function(fit, map, b_idx) {
  jc <- get_joint_cov(fit)
  rn <- jc$names
  white <- jc_is_sparse(jc) && !is.null(jc$V[["M"]])
  if (is.null(rn) || (is.null(jc$root) && !white) || !any(rn == "b")) {
    return(NULL)
  }
  pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))
  pos_b <- which(rn == "b")
  if (length(pos_d) != length(map$names) ||
        length(pos_b) != length(fit$estimates[["b"]])) {
    return(NULL)
  }
  pos <- c(pos_d, pos_b[b_idx])
  # held sparse in the whitened coordinates, it has no root rows at the
  # group effects (jcs_fd_root())
  if (white) return(jcs_fd_root(jc$V, pos, length(pos_d)))
  Vr <- if (is.null(jc$Vrest)) matrix(0, length(pos), length(pos)) else {
    as.matrix(jc$Vrest[pos, pos, drop = FALSE])
  }
  list(K = jc$root[pos, , drop = FALSE], Vrest = Vr)
}

#' The step fit_fd_se() takes along a column of the covariance's factor,
#' in units of that column: a thousandth of a standard error.
#'
#' @noRd
fd_root_step <- 1e-3

#' brms's `P(Y = k)` labels: the response's own categories, or their
#' positions when the response carries no labels.
#'
#' @noRd
brms_category_labels <- function(labels, k) {
  paste0("P(Y = ", labels %||% as.character(seq_len(k)), ")")
}
