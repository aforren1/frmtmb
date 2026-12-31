#' Exact Gaussian processes and their nugget
#'
#' @description
#' `gp(x)` in a formula fits an exact Gaussian process, and `gp(x, k = )` its
#' Hilbert-space approximation, with the arguments of [brms::gp()]. This page
#' states where the exact form is not brms's model.
#'
#' @section The nugget:
#' A squared exponential kernel is near singular, so a nugget on its diagonal
#' keeps it factorable. `frm()` and `frm_sample()` read one tape, the field
#' `sdgp * L z`, with `L` the Cholesky factor of the kernel plus `1e-12` on the
#' correlation: a nugget of `1e-12 * sdgp^2`. brms adds an absolute `1e-12`. At
#' `sdgp` near 1 the two are one number. A relative nugget does not depend on
#' the units of y. brms's does: at y times 1000 its kernel does not factor at
#' the estimates (its run reads Rhat 3.77), and at y divided by 1000 its nugget
#' floors `sigma`.
#'
#' The two nuggets give one model until the noise reaches the nugget, near
#' `sigma = 1e-6 * sdgp`:
#'
#' * With one row per position and an estimated `sigma`, `sigma` can read low.
#' * Where positions repeat, or `sigma` is known through `se()`, or the family
#'   has no `sigma`, `sdgp` and the length scale can read low.
#'
#' @section The warning:
#' `frm()` warns with class `frmtmb_gp_nugget`, on top of `frmtmb_warning`, when
#' the 90th percentile over the positions of the nugget's variance over the
#' noise at a position reaches `sqrt(2 / m)` for `m` positions, which is about
#' one standard error of `sigma`. The noise at a position is read from the
#' likelihood's curvature, so the rule is the same for every family and route.
#' `frm()` does not check an `importance =` or `integrate =` fit.
#' `frm_sample(fit)` on a fit with this warning starts at random, because chains
#' started at that mode stay pinned.
#'
#' @section What to do about it:
#' `frm_sample(laplace = TRUE)` integrates the field out, and it mixes fast at
#' low noise, for the outer parameters only (`sigma`, `sdgp`, the length
#' scales): it refuses `posterior_epred()`, `posterior_linpred()`,
#' `posterior_predict()`, `fitted()`, `predict()`, `log_lik()`, `loo()` and
#' `conditional_effects()`. The drawn route, the default, is the one for the
#' field and for predictions, and at low noise it needs long chains (at sigma
#' 1e-3 and 15 rows, Rhat on `sdgp` read 1.04 to 2.37 on short chains, and 1.03
#' on `sigma` and 1.07 on `sdgp` after an hour, and not yet converged).
#' `gp(x, k = )` has no nugget and reaches brms's numbers when `k` is large
#' enough for the field. Too small a `k` is a different failure. Where the
#' length scale runs below a tenth of the spacing the basis resolves, every
#' basis function gets nearly the same prior weight, and the data determine
#' `sdgp^2` times the product of the length scales but not each one. Where the
#' likelihood stays level from the estimate to a length scale of 0, the white
#' limit of the basis, the fit is a boundary fit: `sdgp` and the length scales
#' have no standard error, `summary()` says why, `hypothesis()` reports the
#' product (for example `"2 * log(sdgp_gpx) + log(lscale_gpx) = 0"`), and
#' `frm()` tells it with a message of class `frmtmb_cert_edge` (see
#' [`frmtmb-certificate`]), which `frmtmb_control(check_se = )` governs. Where
#' it does not stay level, `frm()` warns: with class `frmtmb_cert_short` at a
#' stop on the way to the limit, and with class `frmtmb_cert_undetermined`
#' under a prior on `lscale`. The standard errors that remain read the prior
#' or the stop, not the field. The fitted
#' field and its predictions hold in both cases; only its
#' smoothness is not read. A modest `k` ends there often: `sin(x)` on 0 to 10
#' at `k = 10` reads its highest log-likelihood at that limit. Short of that
#' there is no warning and `convergence` is 0:
#' `sin(8 * x)` on 0 to 6 with noise 1e-3 at `k = 30` has a basis that stops
#' at frequency 6.5, so it reads `sigma` 720 times high; `k = 60` reads it.
#' Compare several `k`. A smooth trend written as fixed effects also lowers what
#' the field has to carry.
#'
#' The exact `gp()` has a white limit too. Where its length scale runs so far
#' below the distances between its positions that the kernel correlates no two
#' of them by more than 0.05, and the likelihood stays level from there to a
#' length scale of 0, the field is an independent effect per position with
#' standard deviation `sdgp`. The length scale then has no standard error, and
#' `frm()` tells it with a message of class `frmtmb_cert_edge`. Where the
#' likelihood still rises toward a longer length scale, the fit stopped short
#' of its maximum, and `frm()` warns with class `frmtmb_cert_short`.
#'
#' Beside a predictor of another parameter, as in `bf(y ~ gp(x), sigma ~ z)`,
#' the likelihood can have maxima that differ in the length scale and in that
#' predictor's coefficients together, which no start for the field alone
#' reaches. On such a model `frm()` reads the profile of the exact field's
#' length scale at its optimum, in steps of 1.5 down to half the median
#' distance between neighboring positions and two steps up, and descends
#' again from the first step that is higher. This runs on your own call
#' without `start`, and in `refit()` without `start`. On one simulated
#' grid of 150 fits of `bf(y ~ gp(x), sigma ~ z)` it reached the higher
#' maximum on the 7 that had stopped 1.4 to 24 below it. At n 40 and 80
#' it added 3 to 17 percent to the time of a fit under `sigma ~ z`,
#' `sigma ~ s(z, k = 5)` and, for a Gamma response, `shape ~ z`. Without
#' the start check (`frmtmb_control(starts = 0)`), which takes most of
#' that time, it multiplied the time by 1.4 to 2.4.
#' Short stops remain: other noise can leave a fit short, and
#' `gp(by = )` fits can stop short by much more, so compare fits from
#' other starts (`start = list(theta = )`).
#'
#' A model with two or more exact length scales gets more starts: the
#' levels of `gp(x, by = g)`, several `gp()` terms, or one `gp()` term
#' with `iso = FALSE`. The first start moves one field's length scale at a
#' time. The levels of a factor `by` share sigma, so the fields not yet
#' moved inflate the noise, and every level can start long. With two or
#' more fields, a second start moves every field's length scales at once.
#' One more start begins at the best of those and moves one unit at a
#' time: every length scale of one term, then of one level, and each
#' coordinate of an `iso = FALSE` field on its own. So one field with
#' `iso = FALSE` gets one more start, and two or more fields get two. The
#' fit descends from every start and keeps the highest end. On one
#' simulated grid of 660 such fits, the first two starts alone left 59
#' short with no warning, by up to 25.9; with the new start 42 stop
#' short, by up to 7.3. The starts multiply the time of a fit by 1.28,
#' and by 1.48 for `gp(by = g)` with `iso = FALSE`.
#' An approximate field (`k =`) beside an exact one is in the gaussian
#' marginal that these starts read, and the working response's start
#' stays a start beside it.
#'
#' @section Kernels:
#' `cov =` takes brms's four kernels: `"exp_quad"` (the default), `"matern52"`,
#' `"matern32"` and `"exponential"`, which `"matern12"` also names. Each is
#' brms's, exact and approximate: an isotropic exact field reads the Euclidean
#' distance, an anisotropic one (`iso = FALSE`) is the product of one kernel per
#' dimension, and the approximate form takes brms's spectral densities, which
#' for an anisotropic Matern field weigh each frequency by its own length
#' scale. So, as in brms, an anisotropic Matern field is not one kernel in its
#' exact and its approximate form. A `"matern32"` field has no second
#' derivative and an `"exponential"` field has none at all, so
#' [frm_extra_cov_deriv()] refuses those.
#'
#' @section A level with one position:
#' With `scale = FALSE`, a level of `gp(x, by = g)` can have rows at one
#' distinct position only. The likelihood of such a level does not depend on
#' its length scale, so `frm()` leaves the length scale at its start, gives
#' it no standard error, and says so in a message (class `frmtmb_cert_edge`,
#' reason "boundary"). The estimate shown for it has no meaning.
#' The level's `sdgp` and every other parameter are at the maximum. A prediction
#' in that level at a position with no rows depends on the length scale, so it
#' has no standard error (`NaN`) unless `sdgp` is at 0, and `predict()` names
#' the row in a warning. A prior on
#' the length scale ([set_prior()], class `lscale`) determines it, as brms's
#' default prior does. With `scale = TRUE` such a level stops with brms's error.
#'
#' @section The Laplace check:
#' The field of a family that is not gaussian is integrated out by the Laplace
#' approximation, which can fail. On a `student()` response with a step in the
#' field, the Laplace value stood 2.7 below the marginal likelihood that
#' importance sampling reads at the same point, and on bernoulli rows where
#' the field turns to white noise, far above it. `frm()` warns with class
#' `frmtmb_gp_laplace` where the inner Hessian at the optimum has an eigenvalue
#' below 0.01 (a field's coefficients and their unit prior give 1 or more), or
#' where the first-order correction to the approximation is more than 1 in
#' log-likelihood. The inner Hessian holds every random effect of the model,
#' so its reading runs only where each one sits in a linear predictor that
#' holds an exact field. The correction runs where they all sit in one such
#' predictor, on one response with no residual term. On a gaussian or
#' lognormal mean with the identity link neither runs: the approximation is
#' exact there. The correction tracks importance sampling within a factor of
#' about 1.5: on 20 bernoulli fits of `2 * sin(3 * x)` it warned on 2, where
#' importance sampling read the Laplace value 0.90 and 0.70 off.
#' Where it warns, the estimates and the log-likelihood rest on the
#' approximation, and the model's maximum can be elsewhere:
#' `frmtmb.sample::frm_sample()` reads the model without it.
#'
#' @section The order of the field:
#' `frm_sample()`'s `zgp_<term>[i]` columns (brms's name, `zgp_gpx[1]`) and
#' `fit$estimates$b` of an exact term hold z, in a farthest-first order of the
#' positions. brms's own `zgp` is z in the order the positions first appear,
#' through a Cholesky factor in that order, so the two are not equal element by
#' element. [ranef()], [coef()] and
#' `getME(fit, "b")` read the field, at the sorted distinct positions, where
#' brms keeps first appearance. None of these is in the order of the rows of
#' the data. Read a field at the data through `posterior_epred()` or
#' `frm_linpred()`, which are right row by row.
#'
#' @return `gp()` is a formula term, not a free-standing function: `bf()`
#'   reads it at parse time. Its estimates, `sdgp` and the length scales, are
#'   in the Gaussian Process Hyperparameters section of `summary()`. This page
#'   itself documents the term and returns nothing.
#' @name frmtmb-gp
#' @aliases frmtmb_gp_nugget frmtmb_gp_laplace
#' @seealso [frm()], [frmtmb_control()], `vignette("brms-migration")`
#' @examples
#' set.seed(1)
#' d <- data.frame(x = seq(0, 6, length.out = 25))
#' d$y <- sin(d$x) + rnorm(25, 0, 0.3)
#' fit <- frm(bf(y ~ gp(x)), data = d)
#' summary(fit)
#'
#' # the field at the rows of the data, in their order
#' head(fitted(fit))
#'
#' # noise far below the field reaches the nugget, and frm() says so
#' d$y_low <- sin(d$x) + rnorm(25, 0, 1e-7)
#' fit_low <- withCallingHandlers(
#'   frm(bf(y_low ~ gp(x)), data = d),
#'   frmtmb_gp_nugget = function(w) {
#'     message("nugget warning: ", conditionMessage(w))
#'     invokeRestart("muffleWarning")
#'   }
#' )
NULL

# brms's gp(..., by = ), read from brms 2.23.0 (R/formula-gp.R and
# brms:::data_gp()).
#
# A factor `by` splits the term into one GP per column of the by-factor's
# design matrix: one per level under cmc = TRUE (cell means), and an
# intercept GP plus one contrast GP per remaining level under cmc =
# FALSE. Each sub-GP sees only the rows its column is nonzero on, is
# scaled and centered over those rows alone, and carries its own sd and
# lengthscales; the column's value multiplies it. A numeric `by`
# multiplies a single GP over every row.
#
# frmtmb builds each sub-GP as its own gp or hsgp block, so the
# objective, the Laplace machinery, the sampler and the covariance
# summaries read them with no by branch, exactly as gr(g, by = f) is
# built (R/gr-by.R). What knows about the split is the naming (brms's
# `sdgp_gpxfa`), the multiplier a prediction reads off newdata, and the
# refusal of a by-level the fit never saw, which brms makes too.

#' frmtmb's label for a `gp()` term, which names its blocks.
#'
#' @noRd
gp_term_label <- function(ge, vnames) {
  paste0("gp(", paste(vnames, collapse = ", "),
         if (!is.null(ge$by)) paste0(", by = ", deparse1(ge$by)),
         if (!is.null(ge$k)) paste0(", k = ", ge$k),
         ")")
}

#' brms's `label` of a gp term in `frame_gp()`: `gp` with the renamed
#' covariates and the renamed `by` variable pasted on.
#'
#' @noRd
gp_brms_label <- function(ge, vnames) {
  paste0("gp", brms_rename(paste(vnames, collapse = "")),
         if (!is.null(ge$by)) brms_rename(deparse1(ge$by)))
}

#' The sub-GPs of one `gp()` term: their rows, the multiplier on those
#' rows, a label suffix, brms's `sfx1` (the `sdgp` and `zgp` name) and
#' `sfx2` (the `lscale` names), and what a prediction needs to rebuild
#' the multiplier on new data.
#'
#' brms's `sfx2` is `outer(sfx1, covars, paste0)` for a non-isotropic GP,
#' with the covariates as written and not renamed, and `sfx1` itself
#' when isotropic.
#'
#' @noRd
gp_sub_terms <- function(ge, byv, vnames, iso, n) {
  base <- gp_brms_label(ge, vnames)
  sfx2_of <- function(s1) if (iso) s1 else paste0(s1, vnames)
  if (is.null(ge$by)) {
    return(list(list(rows = seq_len(n), mult = rep(1, n), lab_sfx = "",
                     sfx1 = base, sfx2 = sfx2_of(base), by = NULL)))
  }
  blab <- deparse1(ge$by)
  if (!brms_like_factor(byv)) {
    if (!is.numeric(byv)) {
      frm_stop("gp(by = ", blab, "): a by variable is a factor, which ",
               "splits the term into one GP per level, or numeric, which ",
               "multiplies the GP; this one is ", class(byv)[1L],
               call. = FALSE)
    }
    return(list(list(rows = seq_len(n), mult = as.numeric(byv),
                     lab_sfx = "", sfx1 = base, sfx2 = sfx2_of(base),
                     by = list(type = "numeric", expr = ge$by,
                               label = blab))))
  }
  # brms drops unused levels from the data before it builds the term
  # (brm(drop_unused_levels = TRUE)), so a level with no row has no GP
  fac <- droplevels(as.factor(byv))
  lev <- levels(fac)
  C <- gp_by_contrasts(fac, isTRUE(ge$cmc), attr(byv, "contrasts"))
  cons <- by_rm_wsp(sub("^byval", "", brms_rename(colnames(C))))
  out <- list()
  for (j in seq_len(ncol(C))) {
    mult <- unname(C[as.integer(fac), j])
    rows <- which(mult != 0)
    if (!length(rows)) {
      # a contrast column that is zero on every row: only a contrast
      # matrix with a zero column gets here, the levels being in use
      frm_stop("gp(by = ", blab, "): the design column '", colnames(C)[j],
               "' of the by variable is zero on every row, so its GP has ",
               "nothing to be fitted to", call. = FALSE)
    }
    s1 <- paste0(base, cons[j])
    out[[j]] <- list(
      rows = rows, mult = mult[rows],
      lab_sfx = paste0(" [", blab, " = ",
                       if (isTRUE(ge$cmc)) lev[j] else cons[j], "]"),
      sfx1 = s1, sfx2 = sfx2_of(s1),
      by = list(type = "factor", expr = ge$by, label = blab, levels = lev,
                contr = unname(C), j = j))
  }
  out
}

#' The by-factor's design over its levels, one row per level: brms's
#' `model.matrix(~ 0 + byval)` under `cmc = TRUE` and `~ 1 + byval`
#' otherwise, with the factor's own contrasts, as `as.factor()` keeps
#' them in brms.
#'
#' @noRd
gp_by_contrasts <- function(fac, cmc, ctr = NULL) {
  lev <- levels(fac)
  u <- factor(lev, levels = lev, ordered = is.ordered(fac))
  # droplevels() drops the attribute, so the caller passes it
  if (is.matrix(ctr) && nrow(ctr) == length(lev)) stats::contrasts(u) <- ctr
  form <- if (cmc) ~ 0 + byval else ~ 1 + byval
  stats::model.matrix(form, data.frame(byval = u))
}

#' The multiplier one sub-GP applies to the rows of `newdata`: 1 when
#' the term has no `by`, the by value when it is numeric, and the
#' by-factor's design column otherwise. A by-level the fit never saw is
#' refused with brms's own message: brms's `validate_newdata()` stops on
#' it before any prediction is made, `allow_new_levels = TRUE` included
#' (measured on brms 2.23.0).
#'
#' @noRd
gp_by_mult <- function(by, newdata, env, n) {
  if (is.null(by)) return(rep(1, n))
  v <- tryCatch(eval(by$expr, newdata, env), error = function(e) NULL)
  if (is.null(v) || length(v) != n) {
    frm_stop("newdata must hold the by variable '", by$label, "' of a ",
             "gp(by = ) term, as in brms, whose prediction reads it to ",
             "choose the GP each row adds", call. = FALSE)
  }
  if (anyNA(v)) {
    frm_stop("gp(by = ", by$label, "): the by variable has missing ",
             "values in newdata", call. = FALSE)
  }
  if (identical(by$type, "numeric")) {
    if (!is.numeric(v)) {
      frm_stop("gp(by = ", by$label, "): the fit read a numeric by ",
               "variable, and newdata gives ", class(v)[1L], call. = FALSE)
    }
    return(as.numeric(v))
  }
  k <- match(as.character(v), by$levels)
  if (anyNA(k)) {
    found <- levels(as.factor(v))
    frm_stop("New factor levels are not allowed.\nLevels allowed: ",
             paste0("'", by$levels, "'", collapse = ", "),
             "\nLevels found: ", paste0("'", found, "'", collapse = ", "),
             call. = FALSE)
  }
  by$contr[k, by$j]
}

#' The `gp()` terms of a fit as brms names them: one entry per written
#' term, in block order, holding its sub-GP blocks in level order, the
#' brms prefix of its linear predictor, and brms's `sdgp_` and `lscale_`
#' names. `lscale` is a `levels x dimensions` matrix whose column-major
#' order is brms's draw order (`as.vector(sfx2)` in `rename_gp()`).
#'
#' @noRd
gp_brms_terms <- function(fit) {
  blocks <- fit$frame[["re_blocks"]] %||% list()
  out <- list()
  for (bi in seq_along(blocks)) {
    bk <- blocks[[bi]]
    if (!bk[["covstruct"]] %in% c("gp", "hsgp")) next
    meta <- bk[["gp_brms"]]
    if (is.null(meta)) next
    key <- meta$term
    if (is.null(out[[key]])) {
      cp <- bk[["components"]][[1L]]
      lp <- fit$frame[["linpreds"]][[cp[["lp_key"]]]]
      pre <- if (is.null(lp)) "" else brms_lp_prefix(fit, lp)
      out[[key]] <- list(blocks = integer(0), pre = pre,
                         sdgp = character(0), lscale = list())
    }
    e <- out[[key]]
    e$blocks <- c(e$blocks, bi)
    e$sdgp <- c(e$sdgp, paste0("sdgp_", brms_usc(e$pre, meta$sfx1)))
    e$lscale[[length(e$lscale) + 1L]] <-
      paste0("lscale_", brms_usc(e$pre, meta$sfx2))
    out[[key]] <- e
  }
  out <- lapply(unname(out), function(e) {
    e$lscale <- do.call(rbind, e$lscale)
    e
  })
  # two terms on the same covariates share brms's label, and brms 2.23.0
  # repairs the names it gets with make.unique(sep = "__")
  # (repair_stanfit()): gp(x1, k = 10) + gp(x1, k = 5) has sdgp_gpx1 and
  # sdgp_gpx1__1. `dup` is the suffix a block
  # took, which a z name puts after its index, as brms's does
  sd_all <- unlist(lapply(out, `[[`, "sdgp"))
  ls_all <- unlist(lapply(out, function(e) as.vector(e$lscale)))
  if (anyDuplicated(sd_all) || anyDuplicated(ls_all)) {
    sd_u <- make.unique(sd_all, sep = "__")
    ls_u <- make.unique(ls_all, sep = "__")
    at_sd <- 0L
    at_ls <- 0L
    for (i in seq_along(out)) {
      ns <- length(out[[i]]$sdgp)
      nl <- length(out[[i]]$lscale)
      out[[i]]$dup <- substring(sd_u[at_sd + seq_len(ns)],
                                nchar(out[[i]]$sdgp) + 1L)
      out[[i]]$sdgp <- sd_u[at_sd + seq_len(ns)]
      out[[i]]$lscale[] <- ls_u[at_ls + seq_len(nl)]
      at_sd <- at_sd + ns
      at_ls <- at_ls + nl
    }
  }
  out
}

#' brms's `sdgp_` and `lscale_` values of every `gp()` term at one
#' `theta`, in brms's order: a term's standard deviations, level by
#' level, then its length scales, levels innermost. The length scale is
#' on brms's scaled inputs, `gp(scale = TRUE)`: the exact form holds it
#' in data units and divides by the largest distance between two
#' positions of its own rows.
#'
#' @noRd
gp_brms_values <- function(fit, th) {
  blocks <- fit$frame[["re_blocks"]]
  out <- numeric(0)
  for (e in gp_brms_terms(fit)) {
    sd <- numeric(0)
    ls <- matrix(NA_real_, length(e$blocks), ncol(e$lscale))
    for (k in seq_along(e$blocks)) {
      bk <- blocks[[e$blocks[k]]]
      t0 <- th[bk[["theta_idx"]]]
      sd <- c(sd, exp(t0[1L]))
      ls[k, ] <- exp(t0[-1L]) / (bk[["gp_lscale_div"]] %||% 1)
    }
    out <- c(out, stats::setNames(sd, e$sdgp),
             stats::setNames(as.vector(ls), as.vector(e$lscale)))
  }
  out
}

#' The `theta` segment's labels with every `gp()` hyperparameter under
#' brms's name, `sdgp_<term>` and `lscale_<term>`, the rest unchanged.
#'
#' @noRd
gp_theta_labels <- function(fit, v) {
  blocks <- fit$frame[["re_blocks"]]
  for (e in gp_brms_terms(fit)) {
    for (k in seq_along(e$blocks)) {
      ti <- blocks[[e$blocks[k]]][["theta_idx"]]
      v[ti[1L]] <- e$sdgp[k]
      v[ti[-1L]] <- e$lscale[k, ]
    }
  }
  v
}

#' The map between a `gp()` block's internal `theta` and brms's
#' `sdgp_` and `lscale_` draws, for a sampler that stores draws under
#' brms's names and on brms's scales: `theta_pos` is the position in
#' `theta`, `linkinv` takes the internal value to brms's and `linkfun`
#' takes it back. The sd is `exp(theta)`; the length scale is
#' `exp(theta) / div`, with `div` the distance the block's inputs are
#' divided by on brms's side and not on this one.
#'
#' @noRd
gp_brms_natural <- function(fit) {
  blocks <- fit$frame[["re_blocks"]]
  acc <- new.env(parent = emptyenv())
  acc$out <- list(names = character(0), theta_pos = integer(0),
                  linkinv = list(), linkfun = list())
  add <- function(nm, pos, div) {
    acc$out$names <- c(acc$out$names, nm)
    acc$out$theta_pos <- c(acc$out$theta_pos, pos)
    acc$out$linkinv[[length(acc$out$linkinv) + 1L]] <- local({
      d <- div
      function(x) exp(x) / d
    })
    acc$out$linkfun[[length(acc$out$linkfun) + 1L]] <- local({
      d <- div
      function(x) log(x * d)
    })
  }
  for (e in gp_brms_terms(fit)) {
    for (k in seq_along(e$blocks)) {
      bk <- blocks[[e$blocks[k]]]
      ti <- bk[["theta_idx"]]
      add(e$sdgp[k], ti[1L], 1)
      for (d in seq_along(ti[-1L])) {
        add(e$lscale[k, d], ti[1L + d], bk[["gp_lscale_div"]] %||% 1)
      }
    }
  }
  acc$out
}
