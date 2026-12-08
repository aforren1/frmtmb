# The draws method's DISPLAY is core's display. Every column, every
# grid decision and every default here comes from the shared engine
# (`?frmtmb::"frmtmb-sampling-api"`), because what differs between a
# fit and a posterior is where the curves come from, not what is being
# drawn. Assembling a second frame here is what left the two surfaces
# disagreeing in both directions: this method silently inherited every
# grid change core made through ce_grids_build() while keeping its own
# older column set, cond__ rule and ordinal key.

#' The expected category NUMBER of each grid row, per draw.
#'
#' brms's ordinal default display, `sum_k k p_k`. Taken from the drawn
#' probability matrices rather than from a delta method, so its band is
#' a posterior quantile like every other band on this surface. `k` is
#' the category CODE, which starts at `code0`: 0 for a hurdle family
#' (the family field `extra_cat`), whose first category is the hurdle.
#'
#' @noRd
ce_cat_mean <- function(seg, n, K, code0 = 1L) {
  # ce_boot_one() flattens the n x K matrix column-major, so category k
  # occupies columns (k - 1) n + 1:n of every draw's row
  out <- matrix(0, nrow(seg), n)
  for (k in seq_len(K)) {
    out <- out + (code0 + k - 1L) *
      seg[, (k - 1L) * n + seq_len(n), drop = FALSE]
  }
  out
}

#' @exportS3Method brms::conditional_effects
#' @export
conditional_effects.frmtmb_draws <- function(x, effects = NULL,
                                             conditions = NULL,
                                             int_conditions = NULL,
                                             re_formula = NA,
                                             prob = 0.95, robust = TRUE,
                                             method = "posterior_epred",
                                             spaghetti = FALSE,
                                             surface = FALSE,
                                             categorical = NULL,
                                             ordinal = FALSE,
                                             transform = NULL,
                                             resolution = 100,
                                             select_points = 0,
                                             too_far = 0, probs = NULL,
                                             ...,
                                             resp = NULL, dpar = NULL,
                                             ndraws = NULL, data = NULL,
                                             seed = NULL) {
  # brms:::conditional_effects.brmsfit's slots in its order, so a
  # positional brms call lands where brms puts it: `conditions` is third
  # there and used to be `resp` here. The frmtmb-only arguments follow
  # `...` and are reached by name.
  # same recycling trap as the fit method: prob and resolution index a
  # grid, and a length-2 value silently alternated or truncated it
  check_probability(prob, "prob")
  check_flag(robust, "robust")
  check_count(resolution, "resolution", min = 1L)
  if (!is.null(ndraws)) check_count(ndraws, "ndraws", min = 1L)
  # a latent residual's rows are its fitted rows, which a grid does not have,
  # and brms's incl_autocor = FALSE drops the term here
  x$fit <- autocor_cond_strip_latent(x$fit)
  # brms's default for both is NULL, which a ported call may spell out
  conditions <- conditions %||% list()
  int_conditions <- int_conditions %||% list()
  check_named_list(conditions, "conditions", "conditions = list(z = 0)")
  check_named_list(int_conditions, "int_conditions",
                   "int_conditions = list(z = c(-1, 0, 1))")
  # brms's names and core's: "posterior_epred" and "epred" draw the
  # expected response, "posterior_predict" and "predict" one response
  # per posterior draw, which is brms's posterior predictive band
  method <- ce_method(method)
  predict <- identical(method, "predict")
  check_flag(spaghetti, "spaghetti")
  check_flag(surface, "surface")
  ce_check_distance(select_points, "select_points")
  ce_check_distance(too_far, "too_far")
  unsupported <- c(ordinal = !isFALSE(ordinal),
                   transform = !is.null(transform) && !predict)
  if (any(unsupported)) {
    nm <- names(unsupported)[unsupported][1L]
    why <- switch(nm,
      ordinal = "brms deprecated it for `categorical`, which this takes",
      transform = paste("brms applies it only with method =",
                        "\"posterior_predict\", to the predicted draws"),
      "this method does not implement it, so leave it at its default")
    frm_stop("conditional_effects() on draws cannot honor `", nm, "`: ", why,
             call. = FALSE)
  }
  if (!is.null(transform)) transform <- match.fun(transform)
  band_p <- c((1 - prob) / 2, 1 - (1 - prob) / 2)
  if (!is.null(probs)) {
    frm_warning("Argument 'probs' is deprecated. Please use 'prob' instead.",
                call. = FALSE)
    if (length(probs) != 2L) {
      frm_stop("Arguments 'probs' must be of length 2.", call. = FALSE)
    }
    band_p <- as.numeric(probs)
  }
  dots <- list(...)
  re_formula <- ce_re_formula(re_formula, dots)
  if (!is.null(dots$band)) {
    frm_stop("conditional_effects() on draws has no band =: the band IS ",
             "the posterior quantile band of the drawn curves, so there is ",
             "no wald/profile/boot choice to make", call. = FALSE)
  }
  # core's own dots reader, not a second one: it accepts the two
  # allow_new_levels spellings the fit method accepts and reports the
  # rest. Hand-rolling the check here made the SAME argument work on a
  # fit and warn on draws, which is the argument-surface divergence this
  # method exists to remove.
  allow_new_levels <- ce_dots(dots)
  fit <- draws_base_fit(x)
  mv <- length(fit$spec$responses) > 1L
  resp <- draws_resp_read(x, resp)
  if (mv && length(resp) != 1L) {
    # brms's layout: one panel set per response, in the order asked
    want <- draws_resp_set(fit, resp)
    return(ce_by_response(want, effects = effects, function(r, effects) {
      conditional_effects(x, effects = effects, conditions = conditions,
                          int_conditions = int_conditions,
                          re_formula = re_formula, prob = prob,
                          robust = robust, method = method,
                          spaghetti = spaghetti, surface = surface,
                          categorical = categorical, ordinal = ordinal,
                          transform = transform, resolution = resolution,
                          select_points = select_points, too_far = too_far,
                          probs = probs, ..., resp = r, dpar = dpar,
                          ndraws = ndraws, data = data, seed = seed)
    }))
  }
  if (mv) resp <- draws_resp_set(fit, resp)
  resp <- resp %||% names(fit$spec$responses)[1L]
  rspec <- fit$spec$responses[[resp]]
  ce_structure_check(rspec)
  if (predict) ce_predict_family_check(rspec)
  # the three displays, resolved core's way: `categorical =` used to be
  # neither honored nor a formal here, so the expected category number
  # could not be asked for at all. A category-valued response refuses
  # method = "predict" there, in the fit method's words
  kind <- ce_display_kind(rspec, dpar, categorical, method)
  categorical <- identical(kind, "cats")
  cats_mean <- identical(kind, "cats_mean")
  poly <- categorical || cats_mean
  dpar_given <- !is.null(dpar)
  dpar <- dpar %||% if ("mu" %in% names(rspec$dpars)) "mu" else
    rspec$primary_dpars[1]
  lp <- find_linpred(fit, resp, dpar)
  # WHAT IS PREDICTED, which is not always the dpar the display is
  # labeled with. Passing the resolved `dpar` here instead drew the mu
  # predictor on every family whose mean is not the inverse link of mu:
  # (1 - zi) too little on a zero-inflated fit, one component's mean on
  # a mixture, and a negative mean on a trunc(lb = 0) response. Core's
  # fit method has made this call since 0.52.0; the decision is shared
  # rather than re-derived so the two surfaces cannot drift again.
  pred_dpar <- ce_pred_dpar(rspec, dpar, dpar_given, categorical,
                            cats_mean)
  # re_formula = NULL means a NEW group here exactly as it does on the
  # fit side: the grid's grouping column says so with NA. Where the fit
  # method draws that group's effects per BOOTSTRAP replicate, this one
  # draws them per POSTERIOR DRAW, from that draw's own parameters (an
  # observed level's effects under brms's default "uncertainty", a draw
  # from that draw's theta under "gaussian") - which is brms's
  # construction, and the reason its curve for an unobserved group is
  # not the population curve under another name.
  pop_level <- !inherits(re_formula, "formula") &&
    length(re_formula) == 1L && is.na(re_formula)
  # a grouping variable the grid sets keeps its value; core's
  # ce_level_plan() decides per row and per block whether it is a level
  # the fit saw, as brms does with allow_new_levels = TRUE
  na_vars <- ce_na_vars(fit, pop_level)
  gb <- ce_grids_build(fit, rspec, lp, effects, resp, dpar, resolution,
                       conditions, data, int_conditions, na_vars,
                       surface = surface, too_far = too_far,
                       re_formula = re_formula)
  ce_spaghetti_check(spaghetti, surface, gb$grids, gb$base)
  # a display holds a me(gr = ) group at NA, a new level per row
  anl <- allow_new_levels || !pop_level || length(ce_na_vars(fit, TRUE)) > 0L
  # brms's sample_new_levels, "uncertainty" by default: a new level lends
  # an observed level's effects in each draw
  plan <- if (!pop_level) {
    ce_level_plan(fit, gb$grids, gb$base, re_formula, ce_snl(dots))
  }
  # a laplace refusal names the gaussian rule where the plan lends a level
  if (!is.null(plan) && ce_plan_has_new(plan) &&
        !identical(plan$snl, "gaussian")) {
    old_lends <- draws_call_state$snl_lends
    draws_call_state$snl_lends <- TRUE
    on.exit(draws_call_state$snl_lends <- old_lends, add = TRUE)
  }
  # the seed governs every random number the call takes: the new-level
  # draws of a plan, and the simulated responses of method = "predict"
  if (!is.null(seed) &&
        (predict || (!is.null(plan) && ce_plan_has_new(plan)))) {
    if (!exists(".Random.seed", envir = globalenv())) stats::runif(1)
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
            add = TRUE)
    set.seed(seed)
  }

  # the same per-parameter-vector grid evaluation the bootstrap band
  # runs per refit, here run per posterior draw. The estimate and the
  # band both come from the draws, so a nonlinear predictor or a
  # nominal category display needs no delta method here
  idx <- draws_index(x)
  rows <- draws_subsample(x, ndraws)
  # laplace draws hold no random effects; the curves are computed from
  # them only when they read none (see draws_laplace_probe())
  # (the level plan decides per row, as the loop below does; at
  # re_formula = NA there is no level to place)
  ce_at <- function(fill, rf) {
    fi <- draws_fit_at(x, rows[1L], idx, fill)
    cache <- new.env(parent = emptyenv())
    unlist(lapply(seq_along(gb$grids), function(gi) {
      if (is.null(plan) || is_na_re_form(rf)) {
        ce_boot_one(fi, gb$grids[[gi]]$nd, poly, resp, pred_dpar, rf, anl)
      } else {
        ce_plan_eval(fi, plan, gi, cache, poly, resp, pred_dpar, rf, anl)
      }
    }), use.names = FALSE)
  }
  lap <- draws_is_laplace(x)
  # the cells whose grid row's design reads no group-level value, one per
  # cell of the curves (a level plan places the same rows, and a new
  # level's effect meets the same design); a grid that does not build
  # skips none
  skip <- if (lap) {
    tryCatch({
      f0 <- draws_fit_at(x, rows[1L], idx, 0)
      unlist(lapply(gb$grids, function(g) {
        len <- length(ce_boot_one(f0, g$nd, poly, resp, pred_dpar,
                                  re_formula, anl))
        s <- draws_design_skip(x, g$nd, resp)
        k <- len %/% max(length(s), 1L)
        if (length(s) && k * length(s) == len) rep(s, k) else rep(FALSE, len)
      }), use.names = FALSE)
    }, error = function(e) NULL)
  }
  draws_laplace_probe(x, "conditional_effects()",
                      function(fill) ce_at(fill, re_formula),
                      function(fill) ce_at(fill, NA), skip)
  watch <- draws_laplace_watch(x, "conditional_effects()",
                               function(fill) ce_at(fill, NA), skip)
  f1 <- draws_fit_at(x, rows[1L], idx)
  cats <- if (poly) {
    colnames(frm_linpred(f1, newdata = gb$grids[[1L]]$nd,
                         type = "response", resp = resp,
                         re_formula = re_formula, allow_new_levels = anl))
  }
  lens <- vapply(gb$grids, function(g) {
    length(ce_boot_one(f1, g$nd, poly, resp, pred_dpar, re_formula, anl))
  }, 1L)
  offsets <- cumsum(c(0L, lens))
  # method = "predict": one response drawn per grid row and posterior
  # draw, at that draw's parameters, so the band is a quantile of the
  # posterior predictive draws, as brms's posterior_predict() band is
  sim_one <- if (predict) {
    function(fit, nd) ce_sim_one(fit, nd, resp, re_formula, anl)
  }
  # every predicted dpar at one grid, on the link scale, one column per
  # dpar: what a simulated response reads besides its expected value
  dp_names <- names(rspec$dpars)[vapply(names(rspec$dpars), function(d) {
    !is.null(fit$frame[["linpreds"]][[paste(resp, d, sep = ".")]])
  }, NA)]
  dp_one <- function(fit, nd) {
    vapply(dp_names, function(d) {
      rep_len(as.vector(frm_linpred(fit, newdata = nd, dpar = d, resp = resp,
                                    re_formula = re_formula,
                                    allow_new_levels = anl, type = "link")),
              nrow(nd))
    }, numeric(nrow(nd)))
  }
  # on laplace draws the watch reads the expected values, which the
  # probe read too: whether a simulated value is missing says less about
  # what it read. With method = "predict" it reads every dpar as well,
  # as posterior_predict()'s does: the expected value of a gaussian does
  # not read sigma, so `sigma ~ (1 | h)` drew an all-NA band unrefused.
  # Each dpar's cells are in the expected values' order,
  # so the design skip applies to them cell by cell.
  M <- matrix(NA_real_, length(rows), sum(lens))
  for (i in seq_along(rows)) {
    one <- watch(function(fill) {
      fi <- if (i == 1L && is.na(fill)) f1 else {
        draws_fit_at(x, rows[i], idx, fill)
      }
      # one draw per new level per posterior draw, shared by the panels
      cache <- new.env(parent = emptyenv())
      grid_vals <- function(sim) {
        unlist(lapply(seq_along(gb$grids), function(gi) {
          if (is.null(plan)) {
            if (!is.null(sim)) return(sim(fi, gb$grids[[gi]]$nd))
            ce_boot_one(fi, gb$grids[[gi]]$nd, poly, resp, pred_dpar,
                        re_formula, anl)
          } else {
            ce_plan_eval(fi, plan, gi, cache, poly, resp, pred_dpar,
                         re_formula, anl, one = sim)
          }
        }), use.names = FALSE)
      }
      # each grid's rows x dpars, regrouped dpar by dpar across the grids
      grid_dp <- function() {
        per <- lapply(seq_along(gb$grids), function(gi) {
          v <- if (is.null(plan)) {
            dp_one(fi, gb$grids[[gi]]$nd)
          } else {
            ce_plan_eval(fi, plan, gi, cache, poly, resp, pred_dpar,
                         re_formula, anl, one = dp_one)
          }
          matrix(v, ncol = length(dp_names))
        })
        lapply(seq_along(dp_names), function(j) {
          unlist(lapply(per, function(m) m[, j]), use.names = FALSE)
        })
      }
      list(val = grid_vals(sim_one),
           ev = if (lap && predict) c(list(grid_vals(NULL)), grid_dp()))
    }, function(o) if (predict) o$ev else o$val)
    M[i, ] <- one$val
  }
  # brms hands `transform` to posterior_predict(), which applies it to
  # the predicted draws before they are summarized
  if (!is.null(transform)) {
    # brms passes it to posterior_predict(), which warns this
    warn_transform_deprecated()
    M[] <- transform(M)
  }

  # brms's frame always carries cond__, with one level when there is
  # one condition set: its own plot() facets on the column, so a ported
  # faceting call has nothing to facet on without it
  clev <- names(gb$cond_sets) %||% as.character(seq_along(gb$cond_sets))
  dfs_by_eff <- list()
  draws_by_eff <- list()
  for (gi in seq_along(gb$grids)) {
    g <- gb$grids[[gi]]
    seg <- M[, offsets[gi] + seq_len(lens[gi]), drop = FALSE]
    if (cats_mean) {
      seg <- ce_cat_mean(seg, g$n, length(cats),
                         if (isTRUE(rspec$family[["extra_cat"]])) 0L else 1L)
    }
    if (spaghetti) {
      draws_by_eff[[g$eff]] <- c(draws_by_eff[[g$eff]], list(seg))
    }
    # brms's estimate__ and se__: the median and MAD under its default
    # robust = TRUE, the mean and SD otherwise
    est <- if (robust) apply(seg, 2, stats::median) else colMeans(seg)
    lo <- ce_pctl(seg, band_p[1L])
    up <- ce_pctl(seg, band_p[2L])
    se <- apply(seg, 2, if (robust) stats::mad else stats::sd)
    cond <- factor(clev[g$ci], levels = clev)
    if (categorical) {
      df <- do.call(rbind, lapply(seq_along(cats), function(k) {
        d <- ce_frame(g$nd, g$ev, g$v2, cond,
                      cats = factor(cats[k], levels = cats))
        kk <- (k - 1L) * g$n + seq_len(g$n)
        d$estimate__ <- est[kk]
        d$se__ <- se[kk]
        d$lower__ <- lo[kk]
        d$upper__ <- up[kk]
        d
      }))
    } else {
      df <- ce_frame(g$nd, g$ev, g$v2, cond, surface = isTRUE(g$surface))
      df$estimate__ <- est
      df$se__ <- se
      df$lower__ <- lo
      df$upper__ <- up
    }
    dfs_by_eff[[g$eff]] <- c(dfs_by_eff[[g$eff]], list(df))
  }
  ce_finalize(dfs_by_eff, gb$effects, rspec, resp, dpar, "posterior",
              gb$base, categorical, gb$cond_sets, gb$groups, categorical,
              select_points = select_points, pred_vars = gb$pred_vars,
              draws_by_eff = if (spaghetti) draws_by_eff,
              resp_prefix = mv)
}
