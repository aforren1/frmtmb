# Method surface for frm_sample() output: every draw is a complete
# parameter vector (tmbstan samples the random effects too), so the
# fitted-model machinery runs per draw exactly.

#' Column positions of each template component inside the draws matrix
#' (which is in template order, mapped betad entries absent, `lp__` last).
#'
#' `laplace = TRUE` is the layout of draws from `frm_sample(laplace =
#' TRUE)`, which has no `b` and no `miss` columns: every later
#' component starts earlier. Reading those draws with the full layout
#' put `sigma` and `theta` into the random effects and `NA` past the
#' last column, which is how `posterior_epred()` returned 4500 NaN of
#' 4500 and, at `newdata`, finite values that were silently wrong.
#'
#' @noRd
draws_par_index <- function(fit, laplace = FALSE) {
  tpl <- fit$frame[["par_template"]]
  skip <- if (laplace) c("b", "miss") else character(0)
  idx <- list()
  pos <- 0L
  for (cp in names(tpl)) {
    if (cp %in% skip) next
    len <- length(tpl[[cp]])
    if (cp == "betad" && length(fx <- fit$frame[["betad_fixed_idx"]])) {
      len <- len - length(fx)
    }
    idx[[cp]] <- pos + seq_len(len)
    pos <- pos + len
  }
  idx
}

#' `draws_par_index()` in the layout these draws actually have.
#'
#' @noRd
draws_index <- function(x) {
  draws_par_index(x$fit, laplace = draws_is_laplace(x))
}

#' The function the user called, while a draws method runs on behalf of
#' another: `fitted()` computes through `posterior_epred()` and `loo()`
#' through `log_lik()`, and a refusal that named the inner function
#' named one the user never called. The outermost caller wins, unless a
#' step states `override = TRUE` because its refusal is about the inner
#' function by design (`pp_check()`'s weights quote `log_lik()`).
#' `re_formula` says whether the caller takes that argument, so that a
#' refusal suggests it only where it can be passed.
#'
#' @noRd
draws_call_state <- new.env(parent = emptyenv())

#' @noRd
draws_as_caller <- function(what, expr, re_formula = TRUE,
                            override = FALSE) {
  if (!override && !is.null(draws_call_state$what)) return(expr)
  old_what <- draws_call_state$what
  old_re <- draws_call_state$re_formula
  draws_call_state$what <- what
  draws_call_state$re_formula <- re_formula
  on.exit({
    draws_call_state$what <- old_what
    draws_call_state$re_formula <- old_re
  })
  expr
}

#' The name a refusal gives: the outermost caller, or `what`.
#'
#' @noRd
draws_caller <- function(what) draws_call_state$what %||% what

#' Whether the function the user called takes `re_formula`; a method
#' called directly answers for itself through `own`.
#'
#' @noRd
draws_caller_takes_re <- function(own) {
  if (is.null(draws_call_state$what)) own else
    isTRUE(draws_call_state$re_formula)
}

#' Whether `at(fill)` reads what `frm_sample(laplace = TRUE)`
#' integrated out.
#'
#' Such draws have no random effects, no smooth coefficients and no
#' `mi()` values, and `draws_fit_at()` fills those with `NA`. Whether a
#' quantity reads them depends on the model and on the call
#' (`re_formula = NA` drops the group-level effects and keeps a
#' smooth), so it is measured rather than predicted from the layout:
#' `at(fill)` evaluates the quantity at one draw with the integrated
#' components set to `fill`, and a result that changes between `NA` and
#' `0` read them, unless `draws_fill_cells()` finds that every cell that
#' changes is one the design says reads nothing (`skip`). `NA` if both
#' fills fail, which is an error about something else; the error rides
#' along as the `error` attribute.
#'
#' @noRd
draws_probe_reads <- function(at, skip = NULL) {
  # both evaluations see the same random numbers (a new group level is
  # drawn per draw), and the caller's stream is left where it was
  seed <- draws_seed_now()
  on.exit(assign(".Random.seed", seed, envir = globalenv()), add = TRUE)
  # a warning here belongs to the probe's fill, and the computation
  # that follows raises any warning of its own again
  a <- tryCatch(suppressWarnings(at(NA_real_)), error = function(e) e)
  assign(".Random.seed", seed, envir = globalenv())
  b <- tryCatch(suppressWarnings(at(0)), error = function(e) e)
  if (inherits(a, "error") && inherits(b, "error")) {
    return(structure(NA, error = a))
  }
  if (inherits(a, "error") || inherits(b, "error")) return(TRUE)
  if (identical(a, b)) return(FALSE)
  !draws_fill_cells(a, b, skip)
}

#' The random-number state, created if the session has none yet, for the
#' fills to share.
#'
#' @noRd
draws_seed_now <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    stats::runif(1L)
  }
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

#' Whether the values `a` and `b` of one quantity at the fills `NA` and
#' `0` show that it reads nothing the fill stands for. A cell finite at
#' `NA` must be the same at `0`. A cell `NA` at `NA` reads nothing when
#' it is `NA` at `0` too (`NA` for its own reason, a missing covariate),
#' or when `skip`, from `integrated_design_zero()`, says that every
#' design entry multiplying an integrated value at its row is exactly 0:
#' `(0 + x | g)` at `x = 0`, where `NA * 0` is `NA` (backlog 1530).
#' Nothing else is taken from the values. A second scalar fill passed
#' cells whose effects cancel, `(1 + x | g)` at `x = -1`, or that a
#' `step()` hides, and returned their value with every effect 0
#' (review 2026-11-11 of lane sampfront, finding 1). Two missing values
#' count as the same, whether `NA` or `NaN`.
#'
#' `skip` is per row of the call's data, or `NULL` for none; a cell takes
#' its row's value (`draws_cell_skip()`).
#'
#' @noRd
draws_fill_cells <- function(a, b, skip = NULL) {
  va <- unlist(a, use.names = FALSE)
  vb <- unlist(b, use.names = FALSE)
  if (length(va) != length(vb)) return(FALSE)
  eqv <- function(p, q) {
    (is.na(p) & is.na(q)) | (!is.na(p) & !is.na(q) & p == q)
  }
  na <- is.na(va)
  sk <- draws_cell_skip(a, skip)
  all(eqv(va, vb)[!na]) && all((is.na(vb) | sk)[na])
}

#' `skip`, one element per row, carried to the cells of `v`: an element
#' of `v` whose length is a multiple of the row count holds its rows
#' first (a vector, a rows x categories matrix, a distributional
#' parameter), and any other element takes no skip.
#'
#' @noRd
draws_cell_skip <- function(v, skip) {
  n <- length(skip)
  leaf <- function(x) {
    if (is.list(x)) return(unlist(lapply(x, leaf), use.names = FALSE))
    len <- length(x)
    if (n && len %% n == 0L) rep(skip, len %/% n) else rep(FALSE, len)
  }
  leaf(v)
}

#' Refuse a quantity that reads what `frm_sample(laplace = TRUE)`
#' integrated out, when `draws_probe_reads(at, skip)` says it does.
#'
#' `at_na` is the same quantity at `re_formula = NA`, or `NULL` where the
#' call has no such form. The refusal suggests `re_formula = NA` only
#' when the function the user called takes it and `at_na` would compute
#' on this model; a smooth or `mi()` values are read at `re_formula = NA`
#' too.
#'
#' brms has no counterpart: its sampler always visits the group-level
#' coefficients. laplace = TRUE samples an approximate posterior whose
#' use is checking the approximation, so the refusal points at sampling
#' without it rather than filling the values in (the user's decision,
#' 2026-09-29; dev/sampfix-findings.md).
#'
#' @noRd
draws_laplace_probe <- function(x, what, at, at_na = NULL, skip = NULL) {
  if (!draws_is_laplace(x)) return(invisible(NULL))
  r <- draws_probe_reads(at, skip)
  # an error at both fills is the call's own, and the first draw of the
  # computation would raise it anyway; raising it here keeps a probe that
  # fails on its own account from waving the call through
  if (is.na(r)) frm_stop(attr(r, "error"))
  if (!r) return(invisible(NULL))
  draws_laplace_refuse(x, what, at_na)
}

#' The rows of `newdata` at which the design of response `resp` reads no
#' integrated value (core's `integrated_design_zero()`), for laplace
#' draws; `NULL` otherwise. The design is the same at every draw, so it
#' is read at the first, with the integrated values at 0.
#'
#' @noRd
draws_design_skip <- function(x, newdata, resp = NULL) {
  if (!draws_is_laplace(x) || !is.data.frame(newdata)) return(NULL)
  integrated_design_zero(draws_fit_at(x, 1L, fill = 0), newdata, resp)
}

#' The refusal itself, for `draws_laplace_probe()` and
#' `draws_laplace_watch()`.
#'
#' @noRd
draws_laplace_refuse <- function(x, what, at_na = NULL) {
  caller <- draws_caller(what)
  hint <- !is.null(at_na) && draws_caller_takes_re(TRUE) &&
    length(x$fit$frame[["re_blocks"]]) > 0L &&
    isFALSE(draws_probe_reads(at_na))
  # a display that lends an observed level to a new one reads that
  # level's effects; the gaussian rule reads only the draw's covariance
  lend <- isTRUE(draws_call_state$snl_lends)
  frm_stop(caller, " needs the random effects, and these draws come from ",
           "frm_sample(laplace = TRUE), which integrates them out instead ",
           "of sampling them: a draw holds no group-level coefficients, ",
           "smooth coefficients or mi() values to evaluate the model at. ",
           if (lend) {
             paste0("A new level under sample_new_levels = \"uncertainty\" ",
                    "or \"old_levels\" lends an observed level's effects; ",
                    "sample_new_levels = \"gaussian\" draws it from each ",
                    "draw's covariance and needs none. ")
           },
           if (hint) {
             paste0("re_formula = NA leaves the group-level effects out and ",
                    "computes the population-level quantity from these ",
                    "draws. Otherwise, sample")
           } else "Sample",
           " without laplace = TRUE", call. = FALSE)
}

#' Whether `re_formula` is the `NA` that drops every group-level term.
#'
#' @noRd
is_na_re_form <- function(re_form) {
  !is.null(re_form) && length(re_form) == 1L && !is.language(re_form) &&
    is.na(re_form)
}

#' Every draw's result, checked after `draws_laplace_probe()` let the
#' call through on the first draw: `watch(at_k, part, skip)` evaluates
#' the draw (`at_k(fill)`) and returns the value to use; `part(value)` is
#' what is checked, and `skip` (by default the one the watch was made
#' with) is `draws_fill_cells()`'s.
#'
#' The probe can pass where the integrated value vanishes at that one
#' draw only: in `c0 + exp(a)^k` with `k = 0` on draw 1, `NA^0` is 1 and
#' draws 2 to 6 were NaN. So on laplace draws a draw with `NA` cells is
#' evaluated again at fill 0 and compared with itself, and refused when
#' `draws_fill_cells()` says it read an integrated value. Until backlog
#' 1456 the reference was the first draw's pattern of `NA` cells, so a
#' first draw that is NaN for its own reason in every cell let every
#' later read through: 480 of 480 cells NaN where the full draws have
#' 80. A cell `NA` at both fills stays `NA`; a cell the design skips
#' takes its value at 0, which is its value at every fill. A draw with
#' no `NA` cell costs no second evaluation.
#'
#' `is.na()`, not `!is.finite()`: a read of the `NA` fill came out `NA`
#' or NaN on every watched path and never `Inf` (38 path and model
#' combinations, dev/sampfix-12-fillpaths.R), while a later draw that
#' overflows to `Inf` on its own was refused as a read. The names are
#' dropped because `unlist()` building one per cell was nearly all of
#' the watch's cost, about as much as the prediction itself.
#'
#' @noRd
draws_laplace_watch <- function(x, what, at_na = NULL, skip = NULL) {
  if (!draws_is_laplace(x)) {
    return(function(at_k, part = identity, skip = NULL) at_k(NA_real_))
  }
  skip0 <- skip
  function(at_k, part = identity, skip = skip0) {
    # both evaluations see the same random numbers, and the stream goes
    # on from the evaluation whose value is returned. Each one's warnings
    # are held back and only the returned one's are raised: a simulator
    # drawing at an NA fill warns "NAs produced" about the fill itself
    seed <- draws_seed_now()
    v <- draws_held_warnings(at_k(NA_real_))
    if (!anyNA(unlist(part(v$value), use.names = FALSE))) {
      return(draws_raise_held(v))
    }
    assign(".Random.seed", seed, envir = globalenv())
    v0 <- tryCatch(draws_held_warnings(at_k(0)), error = function(e) e)
    if (inherits(v0, "error") ||
          !draws_fill_cells(part(v$value), part(v0$value), skip)) {
      draws_laplace_refuse(x, what, at_na)
    }
    draws_raise_held(v0)
  }
}

#' The value of `expr` and the warnings it raised, held back
#' (`draws_raise_held()` raises them).
#'
#' @noRd
draws_held_warnings <- function(expr) {
  held <- new.env(parent = emptyenv())
  held$w <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    held$w[[length(held$w) + 1L]] <- w
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = held$w)
}

#' Raise the warnings `draws_held_warnings()` held, in order, and return
#' its value.
#'
#' @noRd
draws_raise_held <- function(h) {
  # the condition itself, its class kept; frm_warning() adds the package's
  for (w in h$warnings) frm_warning(w)
  h$value
}

#' The originating fit stripped of the "no maximum-likelihood estimate"
#' marker, for the draws methods that use it only as a structural
#' template (its frame, its spec, its block layout). Nothing here reads
#' its `estimates` as an estimate.
#'
#' @noRd
draws_base_fit <- function(x) {
  fit <- x$fit
  class(fit) <- setdiff(class(fit), "frmtmb_unfitted")
  fit
}

#' brms's `point_estimate`: the draws collapsed to their mean or median,
#' one parameter vector, repeated `ndraws_point_estimate` times.
#'
#' It is a PARAMETER-space operation, as in brms, not a summary of the
#' output: every predictive method then runs once at that one vector.
#' It was accepted and ignored before, so `posterior_epred(ds,
#' point_estimate = "median", ndraws_point_estimate = 2)` returned all
#' 25 draws where brms returns 2 (defect S1 of
#' dev/brmsport-findings.md).
#'
#' @noRd
draws_at_point_estimate <- function(x, point_estimate,
                                    ndraws_point_estimate = 1) {
  if (is.null(point_estimate)) return(x)
  pe <- frm_match_arg(point_estimate, c("mean", "median"))
  n <- ndraws_point_estimate
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 ||
      n != round(n)) {
    frm_stop("`ndraws_point_estimate` must be one whole number of at ",
             "least 1", call. = FALSE)
  }
  f <- if (identical(pe, "mean")) mean else stats::median
  v <- apply(x$draws, 2L, f)
  x$draws <- matrix(rep(v, each = as.integer(n)), as.integer(n),
                    ncol(x$draws),
                    dimnames = list(NULL, colnames(x$draws)))
  x
}

#' The originating fit with its estimates replaced by one draw. The draw
#' IS a parameter vector, so the object is a legitimate fit from here on
#' even when the draws came from a formula with no ML mode behind it.
#'
#' A component the draws do not hold (the random effects of
#' `frm_sample(laplace = TRUE)` draws) is set to `fill`. `NA` makes any
#' read of it visible, and `draws_laplace_probe()` compares it with `0`
#' to find out whether a quantity reads it at all.
#'
#' @noRd
draws_fit_at <- function(x, i, idx = draws_index(x), fill = NA_real_) {
  fit <- draws_base_fit(x)
  est <- fit$frame[["par_template"]]   # mapped betad entries keep link(const)
  row <- draws_internal_matrix(x, i)[1L, ]
  for (cp in setdiff(names(est), names(idx))) est[[cp]][] <- fill
  for (cp in names(idx)) {
    if (cp == "betad" && length(fx <- fit$frame[["betad_fixed_idx"]])) {
      pos <- setdiff(seq_along(est[[cp]]), fx)
      est[[cp]][pos] <- row[idx[[cp]]]
    } else {
      est[[cp]][] <- row[idx[[cp]]]
    }
  }
  for (cp in names(fit$estimates)) {
    names(est[[cp]]) <- names(fit$estimates[[cp]])
  }
  fit$estimates <- est
  fit$cache <- new.env(parent = emptyenv())   # no stale sdreport
  # one draw of an exact gp() at a position the fit did not see is a
  # draw from its conditional given the draw's own field, as brms makes
  # it, and not that conditional's mean
  fit[["krige_draw"]] <- TRUE
  # and of a me() value at a row the fit did not see: a new latent value
  # from normal(x, sdx) per draw, as brms draws it. One value per draw of the
  # call, across the responses, which draws_me_stores() lets a call share
  st <- x[["me_stores"]]
  if (is.null(st)) {
    fit[["me_draw"]] <- new.env(parent = emptyenv())
  } else {
    key <- as.character(i)
    if (is.null(st[[key]])) st[[key]] <- new.env(parent = emptyenv())
    fit[["me_draw"]] <- st[[key]]
  }
  fit
}

#' One store of latent values per posterior draw, for one call of a method, so
#' that the responses a call answers for read one latent of a `me()` term at a
#' new
#' row: each response has its own loop over the draws, and its own
#' `draws_fit_at()`. A call that already holds the stores is the same call, one
#' response further on.
#'
#' @noRd
draws_me_stores <- function(x) {
  if (is.null(x[["me_stores"]])) {
    x[["me_stores"]] <- new.env(parent = emptyenv())
  }
  x
}

#' Row indices of an evenly spaced subsample of the draws, or of the
#' draws named by `draw_ids`. Predictive methods run the whole model per
#' draw, so a thinned set keeps them affordable without favoring one
#' part of the chain.
#'
#' @noRd
draws_subsample <- function(x, ndraws, draw_ids = NULL) {
  n <- nrow(x$draws)
  if (!is.null(draw_ids)) {
    if (!is.null(ndraws)) {
      frm_stop("`ndraws` and `draw_ids` both choose which draws to use, so ",
               "only one of them can be given: `ndraws` takes an evenly ",
               "spaced subsample of that size, `draw_ids` takes the rows ",
               "you name", call. = FALSE)
    }
    ok <- is.numeric(draw_ids) && length(draw_ids) &&
      !anyNA(draw_ids) && all(draw_ids == round(draw_ids)) &&
      all(draw_ids >= 1L) && all(draw_ids <= n)
    if (!ok) {
      frm_stop("`draw_ids` must be whole numbers between 1 and ", n,
               ", the number of draws", call. = FALSE)
    }
    return(as.integer(draw_ids))
  }
  if (is.null(ndraws) || ndraws >= n) return(seq_len(n))
  round(seq(1, n, length.out = ndraws))
}

#' @export
summary.frmtmb_draws <- function(object, priors = FALSE, prob = 0.95,
                                 robust = FALSE, mc_se = FALSE, ...,
                                 waic = FALSE) {
  frm_check_dots(...)
  # old brms printed WAIC here; brms 2.23.0 drops the argument in
  # silence, so a ported call asks for a number neither summary prints
  check_flag(waic, "waic")
  if (waic) {
    frm_stop("summary() cannot honor `waic`: this summary does not print ",
             "WAIC, and neither does brms 2.24.0's, which ignores the ",
             "argument. waic(x) computes it from these draws",
             call. = FALSE)
  }
  check_flag(priors, "priors")
  check_flag(robust, "robust")
  check_flag(mc_se, "mc_se")
  check_probability(prob, "prob")
  if (priors) {
    frm_stop("summary(priors = TRUE) has no table to add the priors to: ",
             "this summary is a matrix of the parameters, not brms's ",
             "summary object. prior_summary(object) reports the priors ",
             "the draws were taken under", call. = FALSE)
  }
  if (!requireNamespace("posterior", quietly = TRUE)) {
    frm_stop("summary() on draws needs the 'posterior' package: its ",
             "columns are brms's, which posterior computes", call. = FALSE)
  }
  # in brms's order, which variables() lists
  keep <- draws_outer_cols(object)
  keep <- keep[order(match(keep, variables(object)))]
  probs <- c((1 - prob) / 2, 1 - (1 - prob) / 2)
  # brms:::summary.brmsfit's own `.summary()`, measure for measure and
  # in its column order, so a column carries brms's definition under
  # brms's header: Estimate, MCSE, Est.Error, the two interval ends,
  # Rhat, Bulk_ESS, Tail_ESS
  qfun <- function(x, ...) {
    qs <- posterior::quantile2(x, probs = probs, ...)
    names(qs) <- paste0(c("l-", "u-"), (probs[2] - probs[1]) * 100,
                        "% CI")
    qs
  }
  measures <- list()
  if (robust) {
    measures$Estimate <- stats::median
    if (mc_se) measures$MCSE <- posterior::mcse_median
    measures$Est.Error <- stats::mad
  } else {
    measures$Estimate <- mean
    if (mc_se) measures$MCSE <- posterior::mcse_mean
    measures$Est.Error <- stats::sd
  }
  measures$quantiles <- qfun
  # brms drops the three for a brm_multiple() fit: chains of different
  # imputations sample different posteriors, so an R-hat across them
  # reads as a failed sampler when the imputations merely differ
  if (!draws_multiple(object)) {
    measures$Rhat <- posterior::rhat
    measures$Bulk_ESS <- posterior::ess_bulk
    measures$Tail_ESS <- posterior::ess_tail
  }
  a <- posterior::subset_draws(draws_as_array(object), variable = keep)
  out <- do.call(posterior::summarize_draws, c(list(a), measures))
  out <- as.data.frame(out)
  tab <- as.matrix(out[, -1L, drop = FALSE])
  rownames(tab) <- out$variable
  tab
}

#' @rdname draws-structure
#' @exportS3Method nlme::fixef
#' @export
fixef.frmtmb_draws <- function(object, summary = TRUE, robust = FALSE,
                               probs = c(0.025, 0.975), pars = NULL, ...) {
  # brms:::fixef.brmsfit, on this package's brms-named draws
  frm_check_dots(...)
  check_flag(summary, "summary")
  all_pars <- variables(object)
  fpars <- all_pars[grepl(draws_fixef_regex, all_pars)]
  if (!is.null(pars)) {
    pars <- as.character(pars)
    fpars <- fpars[sub("^[^_]+_", "", fpars) %in% pars]
  }
  thr <- draws_fixef_ordinal(object, all_pars)
  if (!is.null(thr)) {
    out <- thr
    if (!is.null(pars)) out <- out[, colnames(out) %in% pars, drop = FALSE]
    if (!ncol(out)) return(NULL)
  } else {
    if (!length(fpars)) return(NULL)
    out <- as.matrix(object, variable = fpars)
    colnames(out) <- gsub(draws_fixef_regex, "", fpars)
    # the draws keep the template order; the rows take brms's, which is
    # the fit's fixef() order: every centered intercept first
    ord <- order(match(colnames(out),
                       brms_fixef_rows(draws_base_fit(object))$names))
    if (!identical(ord, seq_along(ord))) {
      # the matrix keeps what as.matrix() put on it (nchains)
      at <- attributes(out)
      out <- out[, ord, drop = FALSE]
      for (a in setdiff(names(at), c("dim", "dimnames"))) {
        attr(out, a) <- at[[a]]
      }
    }
  }
  if (summary) out <- posterior_summary(out, probs, robust)
  out
}

#' An ordinal fit's population-level draws in brms's rows and order:
#' `Intercept[1]`, `Intercept[2]`, the coefficients, then `cs()` terms.
#'
#' The regex alone orders the rows by the draws columns, not by brms's
#' order, and it cannot read draws stored before the columns carried
#' brms's names, whose thresholds are on the internal scale (`tau_raw`,
#' the first threshold and log increments for cumulative). Those are
#' mapped through the map the family declares, the same map the fit's
#' rows use. `NULL` when the fit has nothing outside the coefficients,
#' or when a column the rows need is not in the draws.
#'
#' @noRd
draws_fixef_ordinal <- function(object, all_pars) {
  fit <- draws_base_fit(object)
  rows <- brms_fixef_rows(fit)
  if (!length(rows$extra)) return(NULL)
  tab <- brms_coef_table(fit)
  # a block is read under brms's name, where it is already on the
  # reported scale, or else under the internal name and mapped: draws
  # stored before the renaming, or a family that declares no inverse
  cols <- lapply(rows$extra, function(e) {
    brms <- paste0(e$cls, "_", e$names)
    if (all(brms %in% all_pars)) {
      list(names = brms, map = identity)
    } else {
      list(names = paste0(e$comp, "_", seq_along(e$raw),
                          recycle0 = TRUE), map = e$map)
    }
  })
  need <- unique(c(tab$brms[rows$idx[!is.na(rows$idx)]],
                   unlist(lapply(cols, `[[`, "names"))))
  if (!all(need %in% all_pars)) return(NULL)
  m <- as.matrix(object, variable = need)
  out <- matrix(NA_real_, nrow(m), length(rows$names),
                dimnames = list(NULL, rows$names))
  co <- !is.na(rows$idx)
  out[, co] <- m[, tab$brms[rows$idx[co]], drop = FALSE]
  for (b in seq_along(rows$extra)) {
    vals <- draws_rowmap(m[, cols[[b]]$names, drop = FALSE], cols[[b]]$map)
    at <- which(rows$blk == b)
    out[, at] <- vals[, rows$pos[at], drop = FALSE]
  }
  out
}

#' @rdname draws-structure
#' @exportS3Method nlme::VarCorr
#' @export
VarCorr.frmtmb_draws <- function(x, sigma = 1, summary = TRUE,
                                 robust = FALSE,
                                 probs = c(0.025, 0.975), ...) {
  # brms:::VarCorr.brmsfit's layout and summary path. brms reads sd_ and
  # cor_ draws the sampler stored; these draws store the covariance
  # parameters on their unconstrained scale, so the standard deviations
  # and correlations are computed per draw from them first
  frm_check_dots(...)
  check_flag(summary, "summary")
  fit <- draws_base_fit(x)
  lay <- varcorr_layout(fit)
  if (!length(lay$groups) && is.null(lay$residual)) {
    frm_stop("The model does not contain covariance matrices.", call. = FALSE)
  }
  if (length(lay$groups) && draws_is_laplace(x) &&
        is.null(draws_par_index(fit)$theta)) {
    frm_stop("VarCorr() found no covariance parameters in these draws",
             call. = FALSE)
  }
  per <- draws_varcorr_values(x, lay)
  keys <- names(per[[1L]])
  out <- list()
  for (key in keys) {
    rn <- if (identical(key, "residual__")) lay$residual$rnames else
      lay$groups[[key]]$rnames
    K <- length(rn)
    sdm <- draws_derived_matrix(x, matrix(vapply(per, function(v) {
      v[[key]]$sd
    }, numeric(K)), ncol = K, byrow = TRUE), rn)
    e <- list(sd = sdm)
    if (!is.null(per[[1L]][[key]]$cor)) {
      # brms's get_cor_matrix() and get_cov_matrix(), from the sd draws
      # and the lower-triangle correlation draws, so the arithmetic is
      # brms's and not a covariance matrix read back
      lt <- draws_cor_index(K)
      cor_draws <- matrix(vapply(per, function(v) v[[key]]$cor[lt],
                                 numeric(length(lt))),
                          ncol = length(lt), byrow = TRUE)
      e$cor <- draws_cor_array(cor_draws, K)
      e$cov <- draws_cov_array(unname(e$sd), cor_draws)
      dimnames(e$cor)[2:3] <- list(rn, rn)
      dimnames(e$cov)[2:3] <- list(rn, rn)
    }
    if (summary) {
      e$sd <- posterior_summary(e$sd, probs, robust)
      if (!is.null(e$cor)) {
        e$cor <- posterior_summary(e$cor, probs, robust)
        e$cov <- posterior_summary(e$cov, probs, robust)
      }
    }
    # brms's element order: sd, then cor and cov
    out[[key]] <- e[intersect(c("sd", "cor", "cov"), names(e))]
  }
  out
}

#' @exportS3Method rstantools::prior_summary
#' @export
prior_summary.frmtmb_draws <- function(object, ...) {
  frm_check_dots(...)
  pl <- object$fit$prior
  if (is.null(pl) || !length(unclass(pl))) {
    cat("No priors were used (flat improper priors on the outer ",
        "parameters).\n", sep = "")
    return(invisible(NULL))
  }
  prior_rows_as_written(pl)
}

#' @rdname draws-structure
#' @exportS3Method nlme::ranef
#' @export
ranef.frmtmb_draws <- function(object, summary = TRUE, robust = FALSE,
                               probs = c(0.025, 0.975), pars = NULL,
                               groups = NULL, ...) {
  # brms:::ranef.brmsfit's shape: per grouping factor, draws x levels x
  # coefficients, summarized to levels x statistics x coefficients
  frm_check_dots(...)
  check_flag(summary, "summary")
  fit <- draws_base_fit(object)
  lay <- draws_ranef_layout(object)
  if (!length(lay)) {
    frm_stop("The model does not contain group-level effects.", call. = FALSE)
  }
  if (!is.null(pars)) pars <- as.character(pars)
  keep <- names(lay)
  if (!is.null(groups)) keep <- intersect(keep, as.character(groups))
  m <- object$draws
  out <- list()
  for (g in keep) {
    L <- lay[[g]]
    sel <- seq_along(L$coefs)
    if (!is.null(pars)) sel <- sel[L$coef[sel] %in% pars]
    if (!length(sel)) next
    A <- array(NA_real_, c(nrow(m), length(L$levels), length(sel)))
    for (j in seq_along(sel)) {
      cols <- L$cols[, sel[j]]
      ok <- !is.na(cols)
      if (any(ok)) A[, ok, j] <- m[, cols[ok], drop = FALSE]
    }
    A <- draws_ranef_fill(object, L, sel, A, g)
    dimnames(A) <- list(NULL, L$levels, L$coefs[sel])
    # brms's draws array keeps the chain count its as.matrix() carried
    attr(A, "nchains") <- nchains(object)
    if (summary) A <- posterior_summary(A, probs, robust)
    out[[g]] <- A
  }
  out
}

#' @exportS3Method brms::hypothesis
#' @export
hypothesis.frmtmb_draws <- function(x, hypothesis, class = "b", group = "",
                                    scope = c("standard", "ranef", "coef"),
                                    alpha = 0.05, robust = FALSE,
                                    seed = NULL, ...) {
  frm_check_dots(...)
  scope <- frm_match_arg(scope)
  check_flag(robust, "robust")
  check_probability(alpha, "alpha")
  if (!is.null(seed)) set.seed(seed)
  if (!is.character(hypothesis) || !length(hypothesis)) {
    frm_stop("Argument 'hypothesis' must be a character vector.", call. = FALSE)
  }
  if (scope != "standard") {
    return(draws_as_caller("hypothesis()", re_formula = FALSE,
                           draws_hypothesis_coef(x, hypothesis, group, scope,
                                                 alpha, robust)))
  }
  fit <- x$fit
  vo <- hyp_vals_only(fit)
  prefix <- hyp_class_prefix(class, group)
  env_names <- names(hyp_env_vals(fit, vo$vals, vo$comp))
  # brms evaluates over variables(x), which on draws includes the stored
  # columns (r_g[1,Intercept], lp__) as well as the derived sd_ and cor_
  hp <- hyp_parse_all(hypothesis, union(env_names, colnames(x$draws)),
                      class, group)
  exs <- hp$exprs
  labels <- hyp_labels(hypothesis)
  used <- unique(unlist(lapply(exs, hyp_expr_vars)))
  from_cols <- setdiff(used, env_names)
  # `x$draws[i, name]` reads the FIRST column of a name given twice, so
  # a name that matches two columns is refused rather than half-read.
  # frm_sample() suffixes repeats as brms does, so this guards draws
  # built any other way
  cn <- colnames(x$draws)
  twice <- intersect(from_cols, cn[duplicated(cn)])
  if (length(twice)) {
    frm_stop("hypothesis() cannot read ", paste0("'", twice, "'",
                                                 collapse = ", "),
             ": the draws carry that name on more than one column",
             call. = FALSE)
  }
  need_env <- length(intersect(used, env_names)) > 0L
  idx <- draws_index(x)
  n <- nrow(x$draws)
  draws <- matrix(NA_real_, n, length(exs),
                  dimnames = list(NULL, labels))
  at <- function(i, fill = NA_real_) {
    vals <- as.list(x$draws[i, from_cols])
    names(vals) <- from_cols
    if (need_env) {
      sh <- draws_fit_at(x, i, idx, fill)
      w <- hyp_vals_only(sh)
      vals <- c(hyp_env_vals(sh, w$vals, w$comp), vals)
    }
    vapply(exs, function(ex) hyp_eval_in(ex, vals), numeric(1))
  }
  watch <- function(at_k) at_k(NA_real_)
  if (need_env) {
    draws_laplace_probe(x, "hypothesis()", function(fill) at(1L, fill))
    watch <- draws_laplace_watch(x, "hypothesis()")
  }
  for (i in seq_len(n)) {
    draws[i, ] <- watch(function(fill) at(i, fill))
  }
  # A POINT null is the spelling that carries "=". The bare-quantity
  # spelling this package also accepts parses `two.sided` as well, and
  # it is a summary request rather than a test, so it is not weighed.
  is_point <- hp$dir == "two.sided" &
    grepl("=", hypothesis, fixed = TRUE)
  ev <- er_evidence(x, exs, hp$dir, draws, hypothesis, is_point)
  k_n <- length(exs)
  ctr <- if (robust) stats::median else mean
  spr <- if (robust) stats::mad else stats::sd
  lo_p <- ifelse(hp$dir == "two.sided", alpha / 2, alpha)
  est <- apply(draws, 2L, ctr)
  err <- apply(draws, 2L, spr)
  lwr <- vapply(seq_len(k_n), function(k) {
    unname(stats::quantile(draws[, k], lo_p[k]))
  }, 1)
  upr <- vapply(seq_len(k_n), function(k) {
    unname(stats::quantile(draws[, k], 1 - lo_p[k]))
  }, 1)
  er <- ev$evid_ratio
  pp <- ifelse(is.infinite(er), 1, er / (1 + er))
  hyp_brms_result(
    labels, est, err, lwr, upr, er, pp, hp$dir, pp > 1 - alpha,
    hyp_samples_frame(draws, k_n),
    hyp_samples_frame(ev$prior, k_n), prefix, alpha,
    list(method = "posterior", evid_ratio_mcse = ev$mcse))
}

#' Expected-value and predictive draws from sampled parameters
#'
#' `posterior_epred()` evaluates the response-scale expectation per
#' draw; `posterior_predict()` additionally simulates responses from
#' the family, giving the posterior predictive distribution. Both
#' condition on each draw's own random effects (`re_formula = NA` drops
#' them; `re.form` is an accepted alias here, see *Argument
#' spellings*).
#'
#' @section Categorical outcomes:
#' An ordinal family predicts a DISTRIBUTION per observation, not one
#' number: each draw's `frm_linpred(type = "response")` is an `n x K`
#' matrix of category probabilities. Those stack into a 3-D
#' `draws x observations x categories` array. `dimnames` are
#' `list(NULL, NULL, <category levels>)`, as in brms, so
#' `ep[, , "high"]` is the draws-by-observations matrix for one
#' category and `ep[k, , ]` is draw `k`'s own `n x K` prediction, the
#' matrix `frm_linpred(type = "response")` returns. Every `ep[k, i, ]`
#' sums to 1 for an ordinal family.
#'
#' This is brms's convention: `?brms::posterior_epred.brmsfit`
#' documents "an S x N x C array" for categorical and ordinal models
#' and an S x N matrix otherwise, and frmtmb follows brms spelling for
#' brms-origin functions. Any family whose per-draw response-scale
#' prediction is a matrix takes the array shape; every family that
#' predicts one number per observation keeps the plain
#' `draws x observations` matrix.
#'
#' `posterior_predict()` is unaffected for an ordinal or categorical
#' family: it draws one category per observation. `posterior_linpred()`
#' with no `dpar` gives every location predictor of a family whose
#' parameters run over categories (categorical, multinomial and the
#' simplex families) or of a mixture, as brms does: a `draws x
#' observations x predictors` array with no dimnames, `K - 1` layers
#' with a reference category and `K` without one. `dpar = "mub"` gives
#' one predictor's `draws x observations` matrix. On these families
#' `transform = TRUE` needs a `dpar`, as in brms. What does take the
#' array shape in `posterior_predict()` is a
#' matrix-valued RESPONSE: [frmtmb::multinomial()] counts, [frmtmb.latent::mixture_mvn()]
#' draws and `frmtmb.latent::lca()` item codes give one row per observation, so the
#' draws stack into `draws x observations x columns`.
#'
#' @section Structured draws:
#' `posterior_predict()` uses the same simulator [simulate()] does,
#' including the structured families (`frmtmb.latent::hmm()`, `mixture(groups = )`,
#' [frmtmb.latent::mixture_mvn()]) and residual correlation terms; see the Structured
#' draws section of [frmtmb::simulate.frmtmb_fit()]. A structured family indexes
#' the rows the model was fitted on, so `newdata` is refused for it. A residual
#' correlation term is drawn on the groups and times of `newdata`.
#'
#' @section Outputs other than random draws:
#' `posterior_predict(output = )` returns, per draw and row, a quantity
#' of the row's predictive distribution at that draw's parameters, as
#' brms 2.24.0 does. A family that is one of R's distributions
#' (`gaussian()`, `poisson()`, `Gamma()` and the like) takes its CDF,
#' quantile and count mass from R's own `p`, `q` and `d` functions.
#' `zero_one_inflated_beta()` and `xbeta()` take the closed forms brms
#' takes. Any other family takes the CDF that `cens()` and `trunc()`
#' read, with its log tails, and a quantile inverts it by bisection.
#' The density is the family's own. An ordinal or categorical response
#' sums its category probabilities, as brms's `pordinal()` and
#' `pcategorical()` do. On a count or a category, a quantile compares in
#' the tail `p` names, and a `p` within 64 ulps of an attained CDF value
#' is that value, as in R's `qpois()`, so the quantile at
#' `probability(k)` is `k`.
#'
#' * `"pit"` is the CDF on a continuous response. On a count or a
#'   category it is brms's randomized PIT, `F(q - 1) + v (F(q) - F(q -
#'   1))`, with one uniform `v` per row shared by the draws, drawn from
#'   the random number stream as brms draws it.
#' * Under `trunc()`, each output is that of the truncated
#'   distribution, the window `lb <= Y <= ub` the likelihood normalizes
#'   by, with the lower bound of a count inclusive. Below the window the
#'   CDF is 0 and above it 1, and the density is 0 outside it. brms
#'   2.24.0 returns values below 0 and above 1 there.
#' * `cens()` is not read: the quantity is of the response's
#'   distribution at `q`, as in brms.
#' * A vector `q` or `p` is one value per row. brms passes the whole
#'   vector to every row and recycles it over the draws, so its draw `s`
#'   reads element `s`; only a single value means the same thing in
#'   both.
#' * The upper tail and the log scale are computed from the family's log
#'   tails, so `lower.tail = FALSE, log.p = TRUE` keeps its digits far
#'   into the tail, where brms's `log(1 - F)` is `-Inf`.
#' * An output is refused where the family has no way to give it: a
#'   family with no CDF (`tweedie()` and `huber()`) gives only
#'   `"density"` and `"random"`;
#'   an extension's family, a family whose draws are structured, a
#'   response that is a row of values and a residual correlation term
#'   give only `"random"`, as brms refuses its wiener, cox,
#'   multivariate, compositional and autocorrelated families. So does
#'   the joint draw of a `set_rescor(TRUE)` model; name one response
#'   with `resp`. A `mixture()` whose components have CDFs is answered,
#'   where brms refuses every mixture.
#' * An argument the chosen output does not read is refused rather than
#'   ignored, so `q` without an `output` does not return random draws.
#'
#' @section Argument spellings:
#' One rule decides every name in this package: where lme4 or glmmTMB
#' and brms disagree, brms wins. The random-effect switch is therefore
#' `re_formula` everywhere, on the draws methods here and on
#' [frmtmb::predict.frmtmb_fit()] and
#' [frmtmb::simulate.frmtmb_fit()] alike; lme4's `re.form` was dropped
#' from the fit surface and is refused there by name.
#'
#' Five methods take BOTH spellings, and they are exactly the five
#' where brms ITSELF accepts both. Four declare them:
#' `posterior_epred()`, `posterior_linpred()`, `posterior_predict()`
#' and `predictive_error()` carry `re_formula` and `re.form` side by
#' side on `brmsfit`. The fifth does not declare them and accepts them
#' anyway: `predictive_interval.brmsfit()`'s whole body is
#' `posterior_predict(object, ...)`, so the alias reaches a formal one
#' frame down. What brms ACCEPTS is the test, not what it declares.
#'
#' `pp_check()` is the one method that lost the alias, and the same
#' test is why it stays lost. brms DOES honor `re.form` there, through
#' the same dots forwarding, but it warns "unrecognized and ignored"
#' while doing it. Matching brms means matching what brms decided, and
#' a warn-then-honor path is a leak rather than a decision: the
#' argument changes the answer and the message says it did not.
#' `predictive_interval()` is the contrast, where brms honors the alias
#' silently and this package follows.
#'
#' Giving both at once is refused rather than resolved. Two names for
#' one setting supplied together is a question about what was meant, and
#' guessing at it would silently ignore one of them.
#'
#' The argument ORDER is brms's too, so a positional brms call means
#' the same thing here: `newdata` then `re_formula` then `re.form` then
#' `resp`, after `transform` in `posterior_linpred()` and before it in
#' `posterior_predict()`.
#'
#' The literal default of both formals is an internal "not supplied"
#' marker rather than a value, because `NULL` (keep the random effects)
#' and `NA` (drop them) are both real settings here and neither can
#' double as "unset". The behavior when neither is given is unchanged:
#' `NULL` on every draws method, `NA` on `pp_check()` for a fit.
#'
#' @param object A `frmtmb_draws` from [frm_sample()].
#' @param newdata,resp As in [frmtmb::predict.frmtmb_fit()]. A model with one
#'   response does not read `resp`, as in brms. An empty `resp` is every
#'   response.
#' @param re_formula The random-effect switch, in brms's spelling:
#'   `NULL` (the default) conditions on each draw's own random effects,
#'   `NA` or `~0` gives the population-level quantity. Its meaning is
#'   [frmtmb::predict.frmtmb_fit()]'s `re_formula`; see *Argument
#'   spellings*.
#' @param re.form lme4's spelling of `re_formula`, accepted on the four
#'   methods where brms accepts it too. Pass one or the other, not
#'   both.
#' @param ndraws Number of draws to use (default: all).
#' @param draw_ids The draws to use, by row index, instead of the
#'   evenly spaced subsample `ndraws` takes. Give one or the other.
#' @param sort brms's argument. Rows come back in the order of the data
#'   here, always, so `sort = TRUE` is refused by name.
#' @param ntrys,cores brms's arguments, carried so that a positional
#'   brms call lands where brms lands it. Both are refused by name: the
#'   rejection limit of a `trunc()`ed draw is the family simulator's
#'   own, and the draws are replayed in one process.
#' @param point_estimate,ndraws_point_estimate brms's arguments, which
#'   collapse the draws to their `"mean"` or `"median"` FIRST and run
#'   the method once at that one parameter vector, repeated
#'   `ndraws_point_estimate` times. It is a parameter-space operation
#'   and not a summary of the output, as in brms.
#' @param nlpar The parameter an `nlf()` body names. brms keeps it
#'   apart from `dpar`; frmtmb asks for either by the `dpar` name, so
#'   this is the same setting and the slot is here for brms's position.
#' @param incl_thres For `posterior_linpred()` on an ordinal family:
#'   `TRUE` includes the thresholds, as in brms. The result is then a
#'   draws by observations by thresholds array whose layer `k` is
#'   `disc * (thres_k - mu)` for `cumulative()` and `sratio()` and
#'   `disc * (mu - thres_k)` for `cratio()` and `acat()`, with a `cs()`
#'   term's part added to `mu` at each threshold. Under `thres(gr = )` a
#'   row reads its level's thresholds and is `NA` past them. As in brms
#'   it is ignored when `dpar` or `nlpar` is given, under
#'   `transform = TRUE`, and on a family that is not ordinal.
#'   `hurdle_cumulative()` is refused, a divergence the user decided on
#'   2026-10-06: brms returns the hurdle probability beside the
#'   threshold predictors times `1 - hu` there, which is the linear
#'   predictor of nothing. An ordinal mixture is refused, in brms's
#'   words: "'incl_thres' is not supported for mixture models."
#' @param output For `posterior_predict()`: what to return for each draw
#'   and row, as brms 2.24.0 takes it. `"random"` (the default) is a
#'   predicted response; `"probability"` is the CDF at `q`, `"pit"` the
#'   probability integral transform at `q`, `"density"` the density or
#'   probability mass at `q`, and `"quantile"` the quantile at `p`. See
#'   *Outputs other than random draws*.
#' @param q For `posterior_predict()` with `output` `"probability"`,
#'   `"pit"` or `"density"`: the value at which to evaluate, one for
#'   every row or one per row. The default is the observed response.
#' @param p For `posterior_predict()` with `output = "quantile"`, which
#'   needs it: the probability of the quantile, one for every row or one
#'   per row.
#' @param lower.tail,log.p For `posterior_predict()` with `output`
#'   `"probability"`, `"pit"` or `"quantile"`: `lower.tail = FALSE`
#'   reads the upper tail, `P(Y > q)`, and `log.p = TRUE` gives (or, for
#'   a quantile, takes) the probability on the log scale.
#' @param log For `posterior_predict()` with `output = "density"`: the
#'   log density.
#' @param negative_rt For `posterior_predict()`: refused. It is brms's
#'   sign convention for its own wiener family.
#' @param transform For `posterior_predict()`: a function applied to
#'   the finished draws, in brms's own fifth position, with brms's warning
#'   that the argument is deprecated.
#' @param ... Refused: an argument the method does not have is an error
#'   naming it, rather than a silently ignored name. The exceptions are
#'   brms's `allow_new_levels` (and `allow.new.levels`) and
#'   `sample_new_levels`. `allow_new_levels = FALSE`, and `TRUE` with
#'   levels the fit saw, answer as the call without it does. A level
#'   the fit did not see, in a term `re_formula` keeps, is refused with
#'   or without the flag, and so is a `newdata` that leaves the grouping
#'   column out under `TRUE`: brms draws that level's effect from each
#'   posterior draw, which is not built here, and predicting it at the
#'   population level would drop the group variance from every draw.
#'   [frmtmb::predict.frmtmb_fit()] predicts unseen levels from the
#'   maximum-likelihood fit, and `re_formula = NA` predicts here at the
#'   population level.
#' @return A draws-by-observations matrix; for a categorical outcome
#'   `posterior_epred()` returns a draws-by-observations-by-categories
#'   array (see the section below). On a multivariate model asked for
#'   every response (`resp = NULL`) or for several, a
#'   draws-by-observations-by-responses array; see *Multivariate
#'   models*.
#' @section New rows of a model with me():
#' A new row has no latent value, so each posterior draw draws one from
#' `normal(x, sdx)`, per row, or per level under `me(gr = )`, as brms does.
#' `newdata` must hold `sdx`, and `corme` is not read. Two responses or two
#' dpars
#' that read one term read one latent value per draw, a stated divergence: brms
#' draws one per predictor, against its own Stan program, which has one
#' `Xme_1`, and
#' at the training rows of a two-response fit the residuals correlate at 0.734,
#' one
#' latent predicts 0.739 and brms's replicates give -0.001. Without new data,
#' the
#' latent values are the draws' own.
#' @section Multivariate models:
#' Without `resp`, the three methods answer for every response of a
#' multivariate model, as brms does: a draws x observations x responses
#' array whose third margin carries brms's response names (`ya` for a
#' column `y_a`). `resp` takes one response, which gives its matrix, or
#' several, which give their layers in the order named. Either spelling
#' of a name is accepted; a name given twice is refused, as brms refuses
#' it, and an empty `resp` is every response, as in brms. Under
#' `set_rescor(TRUE)` a `resp` out of the model's order is answered with
#' the correlations in the order named, where brms 2.24.0 stops. A
#' response that predicts several values per row (the category
#' probabilities of an ordinal response in `posterior_epred()`) has no
#' layer in this layout: name it with `resp`.
#'
#' With `set_rescor(TRUE)`, `posterior_predict()` draws the responses
#' of a row JOINTLY, as brms's `posterior_predict()` does: per draw, a
#' multivariate normal with covariance
#' \eqn{\mathrm{diag}(\sigma) R \, \mathrm{diag}(\sigma)}{diag(sigma) R
#' diag(sigma)}, where
#' \eqn{R} is the draw's residual correlation matrix and \eqn{\sigma}
#' the row's residual standard deviations (which a formula for `sigma`
#' makes vary by row), or for `student()` the multivariate t with the
#' one shared `nu`. So a sum or a contrast of the responses, or a joint
#' interval, carries the residual correlation. With several responses
#' named, the draw is joint over those, with the correlations among
#' them. With one response named, the draw is that response's margin:
#' normal, or t with the shared `nu`. brms 2.24.0 draws that margin of a
#' `student()` model with `nu = 1`, which is not the margin of its own
#' model; this package uses the shared `nu`. Without `rescor`, the
#' responses are independent given a draw's parameters, and each layer
#' is drawn on its own.
#' @section Laplace draws:
#'   Draws from `frm_sample(laplace = TRUE)` hold no group-level
#'   coefficients, smooth coefficients or
#'   `mi()` values. A call that reads them is refused by name, and a
#'   call that does not, such as `re_formula = NA` on a model whose only
#'   integrated values are group-level coefficients, is computed from
#'   the draws exactly. See the Laplace draws section of [frm_sample()].
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#' set.seed(9)
#' dd <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
#' dd$y <- rpois(80, exp(0.3 + 0.4 * dd$x + rnorm(8, 0, 0.5)[dd$g]))
#' fit <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dd)
#' ds <- frm_sample(fit, chains = 1, iter = 500, refresh = 0)
#'
#' nd <- data.frame(x = c(-1, 0, 1),
#'                  g = factor(1, levels = levels(dd$g)))
#'
#' # the expected response per draw: uncertainty in the mean
#' ep <- posterior_epred(ds, newdata = nd)
#' apply(ep, 2, quantile, c(0.025, 0.5, 0.975))
#'
#' # the predictive distribution adds the family's own noise, so its
#' # intervals are wider
#' pp <- posterior_predict(ds, newdata = nd)
#' apply(pp, 2, quantile, c(0.025, 0.5, 0.975))
#'
#' # the linear predictor itself, on the link scale by default
#' head(posterior_linpred(ds, newdata = nd, ndraws = 5))
#' }
#' }
#' @export
posterior_epred <- function(object, ...) UseMethod("posterior_epred")

#' @rdname posterior_epred
#' @exportS3Method rstantools::posterior_epred
#' @export
posterior_epred.frmtmb_draws <- function(object, newdata = NULL,
                                         re_formula = arg_unset(),
                                         re.form = arg_unset(),
                                         resp = NULL, dpar = NULL,
                                         nlpar = NULL, ndraws = NULL,
                                         draw_ids = NULL, sort = FALSE,
                                         point_estimate = NULL,
                                         ndraws_point_estimate = 1, ...) {
  object <- draws_me_stores(object)
  resp <- draws_resp_read(object, resp)
  # unknown names are refused rather than swallowed (item 2.5e); the
  # new-level spellings pass to draws_refuse_new_levels(), which answers
  # them. Forwarding allow_new_levels to the per-draw predictor, as this
  # method did briefly, put an unseen level at a group effect of exactly
  # 0: bit-identical to re_formula = NA, the group sd (1.02 there)
  # missing from every draw. See dev/shapes-findings.md.
  frm_check_dots(..., .allow = draws_new_level_args)
  re_form <- re_form_arg(re_formula, re.form, "posterior_epred()")
  object <- draws_refuse_new_levels(object, newdata, list(...),
                                    "posterior_epred()", re_form)
  draws_refuse_sort(sort, "posterior_epred()")
  if (draws_resp_stacks(object$fit, resp)) {
    # brms's multivariate layout: every response, one layer each
    want <- draws_resp_set(object$fit, resp)
    subset_resp_check(object$fit, want, "posterior_epred()")
    return(draws_resp_stack(object$fit, want, lapply(want, function(r) {
      posterior_epred(object, newdata = newdata, re_formula = re_form,
                      resp = r, dpar = dpar, nlpar = nlpar, ndraws = ndraws,
                      draw_ids = draw_ids, point_estimate = point_estimate,
                      ndraws_point_estimate = ndraws_point_estimate, ...)
    }), "posterior_epred()"))
  }
  # brms's spelling of the name too, as posterior_predict() takes it
  if (!is.null(resp) && length(object$fit$spec$responses) > 1L) {
    resp <- draws_resp_set(object$fit, resp)
  }
  object <- draws_at_point_estimate(object, point_estimate,
                                    ndraws_point_estimate)
  dpar <- draws_dpar_arg(dpar, nlpar, "posterior_epred()")
  # subset(): one response at a time, as brms asks
  subset_resp_check(object$fit, resp %||% names(object$fit$spec$responses),
                    "posterior_epred()")
  idx <- draws_index(object)
  rows <- draws_subsample(object, ndraws, draw_ids)
  # frm_linpred(), not predict(): predict() is brms's predictive
  # summary in frmtmb's development version, and what one draw
  # contributes here is the expected response at its parameters
  rn <- resp %||% names(object$fit$spec$responses)[1L]
  # brms draws new latent residuals for new rows, once per posterior draw
  lat <- latres_new_spec(object$fit, object$fit$spec$responses[[rn]], newdata)
  at <- function(r, fill = NA_real_, rf = re_form) {
    sh <- latres_shifted(draws_fit_at(object, r, idx, fill), lat, rn)
    # brms fills a cov = FALSE response that newdata leaves NA with a
    # draw at this draw's parameters, so the epred draws carry that
    # spread; NULL when nothing needs filling
    filled <- arma_cond_fill_epred(sh, sh$spec$responses[[rn]], newdata,
                                   rf, dpar)
    if (!is.null(filled)) return(filled)
    frm_linpred(sh, newdata = newdata, resp = resp, dpar = dpar,
                re_formula = rf, type = "response")
  }
  at_na <- function(fill) at(rows[1L], fill, NA)
  # the rows whose design reads no group-level value, by the design alone
  skip <- draws_design_skip(object, newdata, rn)
  draws_laplace_probe(object, "posterior_epred()",
                      function(fill) at(rows[1L], fill), at_na, skip)
  watch <- draws_laplace_watch(object, "posterior_epred()", at_na, skip)
  out <- NULL
  cat_out <- FALSE
  for (k in seq_along(rows)) {
    p <- watch(function(fill) at(rows[k], fill))
    if (is.null(out)) {
      # A categorical outcome predicts a matrix per draw (an ordinal
      # family's n x K category probabilities), so the draws stack into
      # a draws x observations x categories array rather than
      # flattening the category margin into column names: that is
      # brms's posterior_epred() return for polytomous families, and it
      # keeps ep[, , "cat"] and ep[k, , ] addressable directly.
      cat_out <- is.matrix(p)
      # the observation margin unnamed, as brms leaves it (brms 2.23.0
      # on a categorical fit: list(NULL, NULL, c("a", "b", "c")))
      out <- if (cat_out) {
        array(NA_real_, c(length(rows), nrow(p), ncol(p)),
              dimnames = list(NULL, NULL, colnames(p)))
      } else {
        matrix(NA_real_, length(rows), length(p))
      }
    }
    if (cat_out) out[k, , ] <- p else out[k, ] <- p
  }
  # brms's ordinal epred names its draw margin "1".."S" (the rows of its
  # density matrices); its categorical one leaves it unnamed
  if (cat_out && identical(
    object$fit$spec$responses[[rn]]$family[["type"]], "ordinal")) {
    dimnames(out)[[1L]] <- as.character(seq_len(dim(out)[1L]))
  }
  out
}

#' @rdname posterior_epred
#' @export
posterior_linpred <- function(object, transform = FALSE, ...) {
  UseMethod("posterior_linpred")
}

#' @rdname posterior_epred
#' @param transform For `posterior_linpred()`: if `TRUE`, apply the
#'   inverse link (the value of the `mu` dpar on its natural scale,
#'   brms's convention; unlike `posterior_epred()` this is not the
#'   response mean for zero-inflated and similar families).
#' @param dpar Which distributional parameter to evaluate: its linear
#'   predictor for `posterior_linpred()`, its response-scale value for
#'   `posterior_epred()`. The default is the family's `mu`.
#' @exportS3Method rstantools::posterior_linpred
#' @export
posterior_linpred.frmtmb_draws <- function(object, transform = FALSE,
                                           newdata = NULL,
                                           re_formula = arg_unset(),
                                           re.form = arg_unset(),
                                           resp = NULL, dpar = NULL,
                                           nlpar = NULL,
                                           incl_thres = NULL,
                                           ndraws = NULL,
                                           draw_ids = NULL, sort = FALSE,
                                           point_estimate = NULL,
                                           ndraws_point_estimate = 1, ...) {
  object <- draws_me_stores(object)
  resp <- draws_resp_read(object, resp)
  # as posterior_epred() refuses them: `junk = 1` returned the matrix
  frm_check_dots(..., .allow = draws_new_level_args)
  re_form <- re_form_arg(re_formula, re.form, "posterior_linpred()")
  object <- draws_refuse_new_levels(object, newdata, list(...),
                                    "posterior_linpred()", re_form)
  draws_refuse_sort(sort, "posterior_linpred()")
  if (draws_resp_stacks(object$fit, resp)) {
    # brms's multivariate layout: every response, one layer each
    want <- draws_resp_set(object$fit, resp)
    subset_resp_check(object$fit, want, "posterior_linpred()")
    return(draws_resp_stack(object$fit, want, lapply(want, function(r) {
      posterior_linpred(object, transform = transform, newdata = newdata,
                        re_formula = re_form, resp = r, dpar = dpar,
                        nlpar = nlpar, incl_thres = incl_thres,
                        ndraws = ndraws, draw_ids = draw_ids,
                        point_estimate = point_estimate,
                        ndraws_point_estimate = ndraws_point_estimate, ...)
    }), "posterior_linpred()", thresholds = !isTRUE(transform) &&
      is.null(dpar) && is.null(nlpar)))
  }
  # brms's spelling of the name too, as posterior_predict() takes it
  if (!is.null(resp) && length(object$fit$spec$responses) > 1L) {
    resp <- draws_resp_set(object$fit, resp)
  }
  object <- draws_at_point_estimate(object, point_estimate,
                                    ndraws_point_estimate)
  # brms reads incl_thres only for an ordinal family's location on the
  # linear scale: with dpar or nlpar named, or under transform = TRUE,
  # it is ignored (posterior_epred.brmsprep())
  if (!is.null(incl_thres)) check_flag(incl_thres, "incl_thres")
  rs <- object$fit$spec$responses[[resp %||%
                                     names(object$fit$spec$responses)[1L]]]
  incl <- isTRUE(incl_thres) && !isTRUE(transform) && is.null(dpar) &&
    is.null(nlpar) && identical(rs$family[["type"]], "ordinal")
  dpar <- draws_dpar_arg(dpar, nlpar, "posterior_linpred()")
  # brms's linear scale with no dpar named: every location predictor of
  # a family over categories, or of a mixture, one layer each
  # (posterior_epred.brmsprep(), "multiple mu parameters")
  stack <- if (is.null(dpar) && !incl) draws_mu_stack(rs$family)
  # no dpar named on the linear scale also reads each threshold's own
  # predictor of a cs() term; core stacks both (dpar = "mu" is the shared
  # part, as in brms)
  layered <- is.null(dpar) && !incl && !isTRUE(transform)
  if (length(stack) && isTRUE(transform)) {
    # brms's transform = TRUE asks for dpar "mu", which these families
    # do not have, a two-category categorical() with its one mub too;
    # its words, then what to do here
    frm_stop("Invalid argument 'dpar'. Valid distributional parameters ",
             "are: ", paste0("'", rs$family[["dpars"]], "'",
                             collapse = ", "), ". transform = TRUE gives ",
             "the parameter mu on its natural scale, and this family has ",
             "no mu: name its parameter with dpar =, or use ",
             "posterior_epred() for the expected response", call. = FALSE)
  }
  # subset(): one response at a time, as brms asks
  subset_resp_check(object$fit, resp %||% names(object$fit$spec$responses),
                    "posterior_linpred()")
  idx <- draws_index(object)
  rows <- draws_subsample(object, ndraws, draw_ids)
  # This function is about ONE distributional parameter, so the dpar is
  # resolved here rather than left to predict()'s type dispatch: on an
  # ordinal fit `type = "response"` with no dpar is the whole category
  # distribution (posterior_epred()'s quantity), not the mu predictor
  # this promises.
  dpar <- dpar %||% draws_default_dpar(object$fit, resp)
  # brms draws new latent residuals for new rows, once per posterior draw
  rn_lat <- resp %||% names(object$fit$spec$responses)[1L]
  lat <- latres_new_spec(object$fit, object$fit$spec$responses[[rn_lat]],
                         newdata)
  at <- function(r, fill = NA_real_, rf = re_form) {
    f <- latres_shifted(draws_fit_at(object, r, idx, fill), lat, rn_lat)
    if (incl) {
      return(ord_thres_linpred(f, newdata = newdata, resp = resp,
                               re_formula = rf))
    }
    frm_linpred(f, newdata = newdata, resp = resp,
                dpar = if (!layered) dpar, re_formula = rf,
                type = if (transform) "response" else "link")
  }
  at_na <- function(fill) at(rows[1L], fill, NA)
  skip <- draws_design_skip(object, newdata, rn_lat)
  draws_laplace_probe(object, "posterior_linpred()",
                      function(fill) at(rows[1L], fill), at_na, skip)
  watch <- draws_laplace_watch(object, "posterior_linpred()", at_na, skip)
  out <- NULL
  for (k in seq_along(rows)) {
    p <- watch(function(fill) at(rows[k], fill))
    if (incl) {
      # brms's shape: draws x observations x thresholds, the draws and
      # the thresholds numbered, the observations not
      if (is.null(out)) {
        out <- array(NA_real_, c(length(rows), nrow(p), ncol(p)),
                     dimnames = list(as.character(seq_along(rows)), NULL,
                                     as.character(seq_len(ncol(p)))))
      }
      out[k, , ] <- p
      next
    }
    if (is.matrix(p)) {
      # draws x observations x layers, every margin unnamed, as brms 2.23.0
      # returns it (dev/catmulti-out/brms-fits.txt,
      # dev/predread-cs-layout-brms.R)
      if (is.null(out)) {
        out <- array(NA_real_, c(length(rows), nrow(p), ncol(p)))
      }
      out[k, , ] <- p
      next
    }
    if (is.null(out)) out <- matrix(NA_real_, length(rows), length(p))
    out[k, ] <- p
  }
  out
}

#' The families whose response is a row of counts over categories:
#' core's `multinomial_families`, which is internal there.
#'
#' @noRd
draws_count_cats <- c("multinomial", "dirichlet_multinomial")

#' The location dpars brms stacks when `posterior_linpred()` names no
#' `dpar`: the `mu<cat>` of a family whose dpars run over categories
#' (brms's `conv_cats_dpars()`), or each component's `mu<k>` of a
#' mixture. `NULL` for any other family. Core's `fitted(scale =
#' "linear")` reads the same set.
#'
#' @noRd
draws_mu_stack <- function(fam) {
  if (is.null(fam)) return(NULL)
  if (isTRUE(fam[["family"]] %in% c("categorical", draws_count_cats)) ||
        !is.null(fam[["simplex"]]) || !is.null(fam[["mix"]])) {
    return(fam[["primary_dpars"]])
  }
  NULL
}

#' brms's `dpar` and `nlpar` are ONE argument here.
#'
#' brms separates the distributional parameters of a family from the
#' parameters an `nlf()` body names; frmtmb asks for either through
#' `dpar`, because `predict.frmtmb_fit()` resolves a non-linear
#' parameter by that name too. The `nlpar` slot is carried so that a
#' positional brms call lands where brms puts it, and it feeds the same
#' setting.
#'
#' @noRd
draws_dpar_arg <- function(dpar, nlpar, what) {
  if (is.null(nlpar)) return(dpar)
  if (!is.null(dpar)) {
    frm_stop(what, " was given both `dpar` and `nlpar`. frmtmb asks for a ",
             "non-linear parameter by the same `dpar` name a family's own ",
             "parameters use, so the two are one setting here. Pass one of ",
             "them", call. = FALSE)
  }
  nlpar
}

#' The dpar `predict()` defaults to for one response: `mu` when the
#' family has it, the first primary dpar otherwise (the resolution in
#' `predict.frmtmb_fit()`, kept in one place).
#'
#' @noRd
draws_default_dpar <- function(fit, resp) {
  rs <- fit$spec$responses[[resp %||% names(fit$spec$responses)[1L]]]
  if (is.null(rs)) return(NULL)
  if ("mu" %in% names(rs$dpars)) "mu" else rs$primary_dpars[1L]
}

#' @rdname posterior_epred
#' @export
posterior_predict <- function(object, ...) UseMethod("posterior_predict")

#' @rdname posterior_epred
#' @exportS3Method rstantools::posterior_predict
#' @export
posterior_predict.frmtmb_draws <- function(object, newdata = NULL,
                                           re_formula = arg_unset(),
                                           re.form = arg_unset(),
                                           transform = NULL,
                                           resp = NULL,
                                           negative_rt = FALSE,
                                           ndraws = NULL,
                                           draw_ids = NULL, sort = FALSE,
                                           ntrys = NULL, output = "random",
                                           q = NULL, p = NULL, cores = NULL,
                                           lower.tail = TRUE, log.p = FALSE,
                                           log = FALSE,
                                           point_estimate = NULL,
                                           ndraws_point_estimate = 1, ...) {
  object <- draws_me_stores(object)
  resp <- draws_resp_read(object, resp)
  frm_check_dots(..., .allow = draws_new_level_args)
  spec <- pp_output_spec(output, q, p, lower.tail, log.p, log,
                         "posterior_predict()")
  re_form <- re_form_arg(re_formula, re.form, "posterior_predict()")
  object <- draws_refuse_new_levels(object, newdata, list(...),
                                    "posterior_predict()", re_form)
  draws_refuse_sort(sort, "posterior_predict()")
  draws_refuse_ntrys_cores(ntrys, cores, "posterior_predict()")
  object <- draws_at_point_estimate(object, point_estimate,
                                    ndraws_point_estimate)
  check_flag(negative_rt, "negative_rt")
  if (negative_rt) {
    frm_stop("posterior_predict(negative_rt = TRUE) is brms's sign ",
             "convention for its wiener family, which codes the lower ",
             "boundary as a negative reaction time. frmtmb's ",
             "evidence-accumulation families return the response and the ",
             "time as they declare them; see the family's own ",
             "documentation in frmtmb.eam", call. = FALSE)
  }
  fit <- object$fit
  want <- draws_resp_set(fit, resp)
  # subset(): one response at a time, on newdata's rows where its subset
  # is TRUE, as brms asks
  subset_resp_check(fit, want, "posterior_predict()")
  if (!identical(spec$output, "random")) {
    if (isTRUE(fit$spec$rescor) && length(want) > 1L) {
      # brms refuses its gaussian_mv and student_mv; the responses here
      # are one joint draw, so a row of one response has no law alone
      # unless it is asked for alone
      frm_stop("posterior_predict(): output \"", spec$output, "\" is not ",
               "available for the joint draw of a set_rescor(TRUE) model, ",
               "as in brms. Name one response with resp = for its own ",
               "distribution", call. = FALSE)
    }
    for (r in want) {
      pp_output_support(fit, fit$spec$responses[[r]], spec$output,
                        "posterior_predict()")
    }
  }
  idx <- draws_index(object)
  rows <- draws_subsample(object, ndraws, draw_ids)
  sets <- lapply(want, function(r) {
    draws_pp_setup(object, fit, r, newdata, re_form, rows, idx)
  })
  if (!identical(spec$output, "random")) {
    layers <- lapply(sets, function(s) {
      draws_pp_output(object, fit, s, rows, idx, newdata, spec)
    })
    out <- if (length(want) == 1L) {
      layers[[1L]]
    } else {
      draws_resp_stack(fit, want, layers, "posterior_predict()")
    }
    if (!is.null(transform)) {
      warn_transform_deprecated()
      out <- match.fun(transform)(out)
    }
    return(out)
  }
  out <- if (length(want) == 1L) {
    # brms's dimnames on one response's matrix: list(NULL, NULL), not
    # none, which identical() against brms's draws reads
    m <- draws_pp_one(object, sets[[1L]], rows, idx)
    if (is.matrix(m) && is.null(dimnames(m))) dimnames(m) <- list(NULL, NULL)
    m
  } else if (isTRUE(fit$spec$rescor)) {
    draws_pp_joint(object, sets, rows, idx)
  } else {
    # brms's multivariate layout, one layer per response; without rescor
    # the responses are independent given each draw's parameters
    draws_resp_stack(fit, want, lapply(sets, function(s) {
      draws_pp_one(object, s, rows, idx)
    }), "posterior_predict()")
  }
  # brms's fifth positional slot: a function applied to the finished
  # draws. It is carried so that a positional brms call means the same
  # thing here, and it does the same thing brms does with it
  if (!is.null(transform)) {
    warn_transform_deprecated()
    out <- match.fun(transform)(out)
  }
  out
}

#' `resp` as a method of a univariate model reads it: not at all. brms's
#' prepare_predictions() ignores it there, whatever it holds (run on brms
#' 2.23.0, dev/predread-resp-brms-probe.R: an empty vector, a name given
#' twice, an unknown name, `NA`, a number).
#'
#' @noRd
draws_resp_read <- function(x, resp) {
  fit <- if (inherits(x, "frmtmb_fit")) x else x$fit
  if (length(fit$spec$responses) == 1L) NULL else resp
}

#' The responses a call names, in frmtmb's spelling: every response
#' when `resp` is `NULL`, as brms's `validate_resp()` takes it, and
#' brms's own spelling of a name (`ya` for a column `y_a`) as well as
#' frmtmb's.
#'
#' @noRd
draws_resp_set <- function(fit, resp) {
  resps <- names(fit$spec$responses)
  # brms's validate_resp() reads an empty `resp` as every response
  if (!length(resp)) return(resps)
  stan <- brms_stan_name(resps)
  hit <- if (is.character(resp) && length(resp) && !anyNA(resp)) {
    ifelse(resp %in% resps, resp, resps[match(resp, stan)])
  } else NA_character_
  if (anyNA(hit)) {
    draws_refuse_resp(paste0("'", unique(c(resps, stan)), "'",
                             collapse = ", "))
  }
  if (anyDuplicated(hit)) {
    # brms stops here too, on a rescor model because it looks for a
    # correlation of a response with itself; a repeated layer, or a
    # density with a singular correlation, would be the alternative
    draws_refuse_resp_twice(hit[anyDuplicated(hit)])
  }
  hit
}

#' Whether a call answers with brms's multivariate layout: a model with
#' several responses, asked for all of them (`resp = NULL`) or for more
#' than one. Until this was read, `resp = NULL` gave the FIRST response
#' alone, and on a `set_rescor(TRUE)` model that hid the joint draw.
#'
#' @noRd
draws_resp_stacks <- function(fit, resp) {
  length(fit$spec$responses) > 1L && length(resp) != 1L
}

#' brms's multivariate layout: one `draws x observations` layer per
#' response, the third margin named by brms's response names.
#'
#' A response that predicts more than one value per row (a category
#' distribution, multinomial counts) has no place in that layout, so it
#' is refused rather than flattened.
#'
#' @noRd
draws_resp_stack <- function(fit, want, layers, what, thresholds = FALSE) {
  resps <- names(fit$spec$responses)
  nm <- brms_stan_name(resps)[match(want, resps)]
  if (thresholds) {
    # a cs() response on the linear scale: one layer per threshold, which
    # brms names <resp>1, <resp>2, ... (dev/predread-resp-brms-probe.R)
    k <- vapply(layers, function(l) {
      if (length(dim(l)) == 3L) dim(l)[3L] else 1L
    }, 1L)
    nm <- unlist(Map(function(n, m) {
      if (m > 1L) paste0(n, seq_len(m)) else n
    }, nm, k), use.names = FALSE)
    layers <- unlist(lapply(layers, function(l) {
      if (length(dim(l)) != 3L) return(list(l))
      lapply(seq_len(dim(l)[3L]), function(j) l[, , j])
    }), recursive = FALSE)
  }
  d1 <- dim(layers[[1L]])
  flat <- vapply(layers, function(l) {
    length(dim(l)) == 2L && identical(dim(l), d1)
  }, NA)
  if (!all(flat)) {
    frm_stop(what, " on a multivariate model without `resp` stacks one ",
             "matrix per response, and a response here predicts more than ",
             "one value per row. Name the response with resp =",
             call. = FALSE)
  }
  array(unlist(layers, use.names = FALSE), c(d1, length(nm)),
        dimnames = list(NULL, NULL, nm))
}

#' What `posterior_predict()` needs for ONE response before it draws:
#' the response's terms, its checks, and the function giving one draw's
#' distributional parameters.
#'
#' @noRd
draws_pp_setup <- function(object, fit, resp, newdata, re_form, rows, idx) {
  newdata <- subset_newdata(fit, resp, newdata)
  rspec <- fit$spec$responses[[resp]]
  if (!sim_can(rspec$family)) {
    frm_stop("posterior_predict(): family '", rspec$family[["family"]],
             "' has no simulator yet", sim_note(rspec$family), call. = FALSE)
  }
  # every term, as posterior_epred() reads them through frmtmb: a
  # subset here (trunc(), rate() and thres(gr = ) were the only ones)
  # left the simulator without trials(), se() or dec(), and binomial
  # drew one trial per row where newdata had 1000
  av <- if (is.null(newdata)) {
    fit$frame[["aterm_values"]][[resp]]
  } else {
    aterms_for_newdata(rspec, newdata)
  }
  # brms's cov = FALSE ARMA: brms's posterior_predict() draws each row
  # around its one-step mean, which reads the OBSERVED earlier residuals
  # and which frm_linpred() gives; the rows are then drawn one by one,
  # not by the recursion simulate() runs over its own draws.
  # Core's own predicate, not a read of frame$autocor$cov: two files
  # asking "is this brms's cov = FALSE form" must not answer it twice
  arma_cond <- resp %in% arma_cond_resp(fit)
  # so a cov = FALSE term is not a structured draw, on newdata or under
  # re_formula, as core's predict() treats it
  structured <- draws_pp_structured(fit, resp, av)
  # a cov = TRUE term on newdata's own groups and times, as core's predict()
  # and simulate(newdata = ) draw it, and as brms does
  ac_nd <- NULL
  ac0 <- fit$frame[["autocor"]][[resp]]
  if (!is.null(newdata) && structured && !is.null(ac0) && !arma_cond &&
        !draws_pp_refuses_newdata(fit, resp, av)) {
    ac_nd <- autocor_for_newdata(fit, ac0, rspec, newdata)
    structured <- FALSE
  }
  if (!is.null(newdata) && structured) {
    # the sequence, group and residual-correlation structures a
    # structured draw walks were built from the TRAINING rows and index
    # them; newdata rows appear in none of them
    frm_stop("posterior_predict(newdata =) is not supported for this ",
             "model: its draws are structured (a hidden state sequence or a ",
             "group-level latent class) and that ",
             "structure indexes the rows the model was fitted on. Drop ",
             "newdata to predict those rows", call. = FALSE)
  }
  if (!is.null(re_form) && structured) {
    # same reason from the other side: the structured draw IS a walk
    # over the fitted structure, so there is no "with the group effects
    # removed" version of it to hand back
    frm_stop("posterior_predict(re_formula =) is not supported for this ",
             "model: its draws are structured, and the structure IS the ",
             "group-level content a re_formula would remove. Drop the ",
             "argument to draw from the fitted structure", call. = FALSE)
  }
  # one draw's distributional parameters; the refusal of laplace draws
  # probes these rather than the simulated response, which would turn
  # a read of the missing random effects into rnorm()'s own NaN warning
  # `ev`: the draw's eval_dpars(), when a joint draw has computed it
  # for every response already
  dpars_at <- function(sh, rf = re_form, ev = NULL) {
    if (is.null(newdata) && is.null(rf)) {
      # the fast path IS the default: NULL keeps every random effect,
      # which is what a per-draw eval of the full model gives. A set
      # re_formula routes through predict() on the training rows, the
      # same as the newdata branch, so NA and one-sided formulas mean
      # here exactly what they mean there
      dpk <- (ev %||% eval_dpars(sh))[[resp]]
      if (arma_cond) {
        # frm_linpred() pads the rows na.exclude dropped; the draw is on
        # the fitted rows, as eval_dpars() is
        m1 <- as.vector(frm_linpred(sh, dpar = "mu", resp = resp,
                                    type = "response"))
        na <- fit$frame[["na_action"]]
        if (inherits(na, "exclude")) m1 <- m1[-as.integer(na)]
        dpk[["mu"]] <- m1
      }
      dpk
    } else {
      dpars_fn <- function(f) {
        dpv <- list()
        for (dnm in names(rspec$dpars)) {
          # the link inverse of the predictor, the scale the simulator
          # reads. type = "response" is the REPORTING scale, and for a
          # mixture's theta that is already the softmax probability,
          # which the simulator then took through the softmax again
          lp <- f$frame[["linpreds"]][[paste(resp, dnm, sep = ".")]]
          dpv[[dnm]] <- if (is.null(lp)) {
            as.vector(frm_linpred(f, newdata = newdata, dpar = dnm,
                                  resp = resp, re_formula = rf,
                                  type = "response"))
          } else {
            lp[["link"]]$linkinv(as.vector(frm_linpred(
              f, newdata = newdata, dpar = dnm, resp = resp,
              re_formula = rf, type = "link")))
          }
        }
        dpv
      }
      # brms fills a cov = FALSE row whose response newdata leaves NA
      # with a draw at this draw's parameters, and the rows after it
      # read that draw's residual
      arma_cond_fill_dpars(sh, rspec, newdata, dpars_fn)
    }
  }
  # the ordinal simulators read a cs() term's offsets from `.cs`, and
  # neither list above carries them: without this every cs() model was
  # drawn as if the term were absent
  dp_at <- function(sh, rf = re_form, ev = NULL) {
    cs_offsets_add(sh, resp, newdata, dpars_at(sh, rf, ev))
  }
  lat <- latres_new_spec(object$fit, rspec, newdata)
  idx_at <- function(r, fill, rf = re_form) {
    sh <- latres_shifted(draws_fit_at(object, r, idx, fill), lat, resp)
    if (!is.null(ac_nd)) sh$frame[["autocor"]][[resp]] <- ac_nd
    list(sh = sh, dp = dp_at(sh, rf))
  }
  at_na <- function(fill) idx_at(rows[1L], fill, NA)$dp
  skip <- draws_design_skip(object, newdata, resp)
  draws_laplace_probe(object, "posterior_predict()",
                      function(fill) idx_at(rows[1L], fill)$dp, at_na, skip)
  list(resp = resp, rspec = rspec, av = av, arma_cond = arma_cond,
       fast = is.null(newdata) && is.null(re_form),
       dp_at = dp_at, idx_at = idx_at, skip = skip,
       watch = draws_laplace_watch(object, "posterior_predict()", at_na,
                                   skip))
}

#' One response's predictive draws, through its family's simulator.
#'
#' @noRd
draws_pp_one <- function(object, s, rows, idx) {
  out <- NULL
  arr <- FALSE
  for (k in seq_along(rows)) {
    one <- s$watch(function(fill) s$idx_at(rows[k], fill),
                   function(o) o$dp)
    sh <- one$sh
    dp <- one$dp
    ctx <- sim_context(sh, s$rspec, dp, aterms = s$av, n = length(dp[[1L]]),
                       extra = fit_extras(sh))
    if (s$arma_cond) ctx[["autocor"]] <- NULL
    ys <- sim_draw(ctx)
    if (is.null(out)) {
      # a matrix-valued response (multinomial counts, mixture_mvn draws,
      # lca item codes) gives a ROW per observation, so the draws stack
      # into a draws x observations x columns array, the shape
      # posterior_epred() already uses for a category distribution
      arr <- is.matrix(ys)
      out <- if (arr) {
        array(NA_real_, c(length(rows), nrow(ys), ncol(ys)),
              dimnames = list(NULL, NULL, colnames(ys)))
      } else {
        matrix(NA_real_, length(rows), length(ys))
      }
    }
    if (arr) out[k, , ] <- ys else out[k, ] <- ys
  }
  out
}

#' One response's `posterior_predict(output = )` other than `"random"`:
#' at each draw's parameters, the quantity core's `pp_output_draw()`
#' computes, through the same per-draw parameters `draws_pp_one()`
#' simulates from.
#'
#' The PIT's uniforms are drawn once, one per row, before the first
#' draw, as brms draws one per row; a discrete PIT is the only output
#' that reads the random stream.
#'
#' @noRd
draws_pp_output <- function(object, fit, s, rows, idx, newdata, spec) {
  rspec <- s$rspec
  fam <- rspec$family
  what <- "posterior_predict()"
  out <- NULL
  q <- p <- v <- prep <- NULL
  for (k in seq_along(rows)) {
    one <- s$watch(function(fill) s$idx_at(rows[k], fill),
                   function(o) o$dp)
    dp <- one$dp
    n <- max(vapply(dp, NROW, 1L))
    if (is.null(out)) {
      if (spec$output %in% c("probability", "pit", "density")) {
        q <- pp_output_len(spec$q %||% pp_output_y(fit, rspec, newdata,
                                                    what), n, "q", what)
      }
      if (identical(spec$output, "quantile")) {
        p <- pp_output_len(spec$p, n, "p", what)
      }
      if (identical(spec$output, "pit") &&
            (identical(fam[["type"]], "discrete") ||
               pp_finite_support(fam))) {
        v <- stats::runif(n)
      }
      prep <- pp_output_prep(fit, rspec, s$av, q, n)
      out <- matrix(NA_real_, length(rows), n, dimnames = list(NULL, NULL))
    }
    ctx <- sim_context(one$sh, rspec, dp, aterms = s$av, n = n,
                       extra = fit_extras(one$sh))
    if (s$arma_cond) ctx[["autocor"]] <- NULL
    out[k, ] <- pp_output_draw(ctx, spec, q, p, v, prep)
  }
  out
}

#' The JOINT predictive draws of the responses of a `set_rescor(TRUE)`
#' model, as brms's `posterior_predict_gaussian_mv()` and
#' `posterior_predict_student_mv()` make them: per draw and row, a
#' multivariate normal with `Sigma = diag(sigma) R diag(sigma)`, or the
#' multivariate t with the one shared `nu`.
#'
#' Before, `posterior_predict()` without `resp` drew the first response
#' alone, so no call returned the responses' joint law: draws of two
#' responses taken one call each correlated at -0.05 to 0.08 on a fit
#' whose residual correlation was 0.82. Core's `predict_rescor_draw()`
#' makes the draw, so this and `predict()` on the fit cannot disagree.
#' It factors the correlation matrix once per draw and scales each
#' column by that row's `sigma`, which is `chol(Sigma)` for every row at
#' once: a `sigma` that varies by row costs no factorization per row.
#'
#' @noRd
draws_pp_joint <- function(object, sets, rows, idx) {
  fit <- object$fit
  want <- vapply(sets, `[[`, "", "resp")
  rspecs <- stats::setNames(lapply(sets, `[[`, "rspec"), want)
  out <- NULL
  ok <- NULL
  # a row the design of every response skips, as each response reads it
  skips <- lapply(sets, `[[`, "skip")
  skip <- if (all(!vapply(skips, is.null, NA))) Reduce(`&`, skips)
  for (k in seq_along(rows)) {
    # one parameter vector per draw for every response, so the means,
    # the scales and the correlation are those of the same draw; one
    # watch for the draw, whose refusal is the same for every response
    one <- sets[[1L]]$watch(function(fill) {
      sh <- draws_fit_at(object, rows[k], idx, fill)
      # eval_dpars() answers for every response at once, so it runs
      # once per draw rather than once per response
      ev <- if (sets[[1L]]$fast) eval_dpars(sh)
      list(sh = sh, dps = lapply(sets, function(s) s$dp_at(sh, ev = ev)))
    }, function(o) o$dps, skip)
    sh <- one$sh
    dps <- one$dps
    if (is.null(out)) {
      n <- max(vapply(dps, function(d) length(d[["mu"]]), 1L))
      ok <- rep(TRUE, n)
      out <- array(NA_real_, c(length(rows), n, length(want)))
    }
    ys <- predict_rescor_draw(sh, rspecs, dps, ok)
    for (j in seq_along(want)) out[k, , j] <- ys[[j]]
  }
  resps <- names(fit$spec$responses)
  dimnames(out) <- list(NULL, NULL,
                        brms_stan_name(resps)[match(want, resps)])
  out
}

#' The one retired spelling `pp_check()` has to refuse itself.
#'
#' Its dots go to bayesplot, which accepts any name, so without this the
#' spelling that used to select the population check would go on
#' selecting nothing.
#'
#' @noRd
pp_check_retired_draws <- c(
  re.form = paste("lme4's spelling, no longer accepted. brms LEAKS it:",
                  "pp_check.brmsfit() forwards its dots to",
                  "posterior_predict(), so brms honors `re.form` there",
                  "while WARNING that it ignored it. Warn-then-honor is",
                  "the failure this refusal exists to stop, so the",
                  "spelling is refused here rather than copied. Pass",
                  "re_formula =")
)

#' @exportS3Method bayesplot::pp_check
#' @export
pp_check.frmtmb_draws <- function(object, type, ndraws = NULL,
                                  prefix = c("ppc", "ppd"), group = NULL,
                                  x = NULL, newdata = NULL, resp = NULL,
                                  draw_ids = NULL, nsamples = NULL,
                                  subset = NULL, ..., re_formula = NULL) {
  # brms:::pp_check.brmsfit's slots in its order, so pp_check(ds,
  # "dens_overlay", 20, "ppd") asks for a predictive-distribution plot
  # as in brms; `re_formula` used to sit where brms has `prefix`.
  #
  # bayesplot's function takes dots of its own, so an unknown name there
  # is its business. The retired lme4 spelling is not: it named a real
  # setting until the rename, so it is refused here rather than passed on
  # to be ignored.
  frm_check_dots(..., .allow = TRUE, .unsupported = pp_check_retired_draws)
  if (missing(type)) type <- "dens_overlay"
  if (!is.character(type) || length(type) != 1L || is.na(type)) {
    frm_stop("pp_check(): `type` must be a single string", call. = FALSE)
  }
  prefix <- frm_match_arg(prefix)
  if (identical(prefix, "ppc") &&
        requireNamespace("bayesplot", quietly = TRUE)) {
    # brms's own check and message. bayesplot still exports functions
    # available_ppc() no longer lists, such as the deprecated
    # ppc_loo_pit(), and brms refuses those types, as the fit method does
    valid <- sub("^ppc_", "", as.character(bayesplot::available_ppc("")))
    if (!type %in% valid) {
      frm_stop("Type '", type, "' is not a valid ppc type. Valid types ",
               "are:\n", paste0("'", valid, "'", collapse = ", "),
               call. = FALSE)
    }
  }
  ndraws_given <- !missing(ndraws) || !missing(nsamples)
  if (!is.null(nsamples)) {
    frm_warning("Argument 'nsamples' is deprecated. Please use argument ",
                "'ndraws' instead.", call. = FALSE)
    ndraws <- nsamples
  }
  if (!is.null(subset)) {
    frm_warning("Argument 'subset' is deprecated. Please use argument ",
                "'draw_ids' instead.", call. = FALSE)
    draw_ids <- subset
  }
  fun <- draws_bayesplot_fun(paste0(prefix, "_", type), "pp_check(type =)")
  fit <- draws_base_fit(object)
  # `resp` is IGNORED on a model with one response, as brms ignores it
  # (validate_resp() returns NULL there) and as the fit method does
  # since punch round 1; on several responses it selects one, and the
  # refusals are brms 2.23.0's words, core's pp_check_resp() for both
  rspec <- pp_check_resp(fit, resp)
  resp <- rspec$resp_name
  if (!is.null(rspec$family[["simplex"]])) {
    # brms 2.23.0's sentence for its simplex families, whatever the type
    frm_stop("'pp_check' is not implemented for this family. The '",
             rspec$family[["family"]], "' response is a row of proportions, ",
             "and bayesplot's checks compare one number per observation, ",
             "as in brms", call. = FALSE)
  }
  data <- newdata %||% fit$frame[["data_frame"]]
  fargs <- names(formals(fun))
  if (any(c("lw", "psis_object") %in% fargs) &&
        length(fit$frame[["mi_map"]] %||% list())) {
    # a loo type weights the draws by PSIS on log_lik(), which this
    # package refuses for in-model imputation; said here in pp_check()'s
    # terms, before any prediction is drawn
    frm_stop("pp_check(type = \"", type, "\") weights the draws by ",
             "Pareto-smoothed importance sampling on log_lik(), and ",
             "log_lik() is not defined for a model with in-model ",
             "imputation (mi() / me()): a row whose value is latent ",
             "contributes the density of a parameter as well as of an ",
             "observation. Use a type without 'loo', such as ",
             "\"dens_overlay\"", call. = FALSE)
  }
  if ("group" %in% fargs) {
    if (is.null(group)) {
      frm_stop("Argument 'group' is required for ppc type '", type, "'.",
               call. = FALSE)
    }
  }
  for (v in c(group, x)) {
    if (!is.character(v) || length(v) != 1L || !v %in% names(data)) {
      frm_stop("Variable '", v, "' could not be found in the data.",
               call. = FALSE)
    }
  }
  if (!ndraws_given) {
    # brms's own defaults, with its own messages: every draw for the
    # types that average over draws, ten otherwise
    aps_types <- c("error_scatter_avg", "error_scatter_avg_vs_x",
                   "intervals", "intervals_grouped", "loo_intervals",
                   "loo_pit", "loo_pit_overlay", "loo_pit_qq",
                   "loo_ribbon", "loo_pit_ecdf", "pit_ecdf",
                   "pit_ecdf_grouped", "ribbon", "ribbon_grouped",
                   "rootogram", "scatter_avg", "scatter_avg_grouped",
                   "stat", "stat_2d", "stat_freqpoly_grouped",
                   "stat_grouped", "violin_grouped")
    if (!is.null(draw_ids)) {
      ndraws <- NULL
    } else if (type %in% aps_types) {
      ndraws <- NULL
      frm_message("Using all posterior draws for ppc type '", type,
                  "' by default.")
    } else {
      ndraws <- 10
      frm_message("Using 10 posterior draws for ppc type '", type,
                  "' by default.")
    }
  }
  if (identical(type, "error_binned")) {
    # the same refusal the fit method gives, in the same words: brms
    # refuses this type for every polytomous family, and two methods
    # should not describe one case two ways (punch round 1, minor 3)
    fam <- rspec$family
    if (isTRUE(fam[["type"]] %in% c("ordinal", "categorical")) ||
          isTRUE(fam[["family"]] %in% draws_count_cats)) {
      frm_stop("Type 'error_binned' is not available for polytomous ",
               "models: the '", fam[["family"]], "' response is ",
               if (isTRUE(fam[["family"]] %in% draws_count_cats)) {
                 "a set of counts over categories"
               } else "a category", ", and a binned error needs a ",
               "numeric one, as in brms", call. = FALSE)
    }
  }
  pred <- if (identical(type, "error_binned")) posterior_epred else
    posterior_predict
  # the draws are chosen once, because the loo_* types weight exactly
  # the draws the predictions came from, as brms's do
  rows <- draws_subsample(object, ndraws, draw_ids)
  dots <- list(...)
  loo_arg <- intersect(c("lw", "psis_object"),
                       setdiff(names(formals(fun)), names(dots)))[1L]
  psis_obj <- if (!is.na(loo_arg)) {
    draws_ppc_psis(object, type, resp, rows, newdata, re_formula)
  }
  yrep <- draws_as_caller("pp_check()", pred(
    object, newdata = newdata, resp = resp, draw_ids = rows,
    re_formula = re_formula))
  if (length(dim(yrep)) > 2L) {
    frm_stop("pp_check() on draws supports vector responses", call. = FALSE)
  }
  args <- list()
  take <- rep(TRUE, ncol(yrep))
  if (prefix == "ppc") {
    y <- as.numeric(draws_response_values(fit, resp, newdata,
                                          "pp_check()"))
    if (anyNA(y)) {
      frm_warning("NA responses are not shown in 'pp_check'.", call. = FALSE)
      take <- !is.na(y)
    }
    args$y <- y[take]
    args$yrep <- yrep[, take, drop = FALSE]
  } else {
    args$ypred <- yrep
  }
  if (!is.null(group)) args$group <- data[[group]][take]
  if (!is.null(x)) {
    xv <- data[[x]][take]
    args$x <- if (is.factor(xv) || is.character(xv) || is.logical(xv)) xv else
      as.numeric(xv)
  }
  if (!is.null(psis_obj)) {
    if (length(take) != ncol(psis_obj$ll)) {
      frm_stop("Internal error: pp_check(type = '", type, "') has ",
               ncol(psis_obj$ll), " log-likelihood columns for ",
               length(take), " responses. Please report it with the model ",
               "formula", call. = FALSE)
    }
    # each column is smoothed on its own, so leaving a column out before
    # the smoothing is the same as leaving it out after
    ps <- draws_ppc_psis_fit(psis_obj$ll[, take, drop = FALSE],
                             psis_obj$chain_id, draws_multiple(object))
    args[[loo_arg]] <- if (identical(loo_arg, "lw")) {
      stats::weights(ps, log = TRUE)
    } else ps
  }
  do.call(fun, c(args, dots))
}

#' The pointwise log-likelihood behind `pp_check()`'s `loo_*` types.
#'
#' brms's `pp_check.brmsfit()` hands bayesplot `lw` or a `psis_object`
#' from `loo(save_psis = TRUE)` on the same draws as the predictions;
#' without them every `loo_*` type failed inside bayesplot on every
#' model. Where `log_lik()` refuses (laplace draws, `newdata`, a
#' likelihood that does not factor by row) the refusal is raised here,
#' before any prediction runs, and names `pp_check()`.
#'
#' @noRd
draws_ppc_psis <- function(object, type, resp, rows, newdata, re_formula) {
  if (!requireNamespace("loo", quietly = TRUE)) {
    frm_stop("pp_check(type = '", type, "') needs the 'loo' package for ",
             "its leave-one-out weights", call. = FALSE)
  }
  lla <- list(object, resp = resp, draw_ids = rows)
  if (!is.null(newdata)) lla$newdata <- newdata
  if (!is.null(re_formula)) lla$re_formula <- re_formula
  ll <- tryCatch(draws_as_caller("log_lik()", do.call(log_lik, lla),
                                 re_formula = FALSE, override = TRUE),
                 error = function(e) {
    frm_stop("pp_check(type = '", type, "') weights the draws by ",
             "leave-one-out importance ratios, which come from log_lik(), ",
             "and log_lik() refused: ", conditionMessage(e), call. = FALSE)
  })
  # this matrix does not come from loo_matrix(), so it is checked here,
  # or a cell that is not finite would stop in the loo package unclassed
  loo_check_finite(ll, paste0("pp_check(type = '", type, "')"))
  list(ll = ll, chain_id = attr(ll, "chain_id"))
}

#' brms's `r_eff_log_lik()` and `loo(save_psis = TRUE)$psis_object`: the
#' relative efficiency on the chain structure when every draw is used
#' and on one chain otherwise, with an `NA` efficiency replaced by 1
#' under brms's own warning.
#'
#' @noRd
draws_ppc_psis_fit <- function(ll, chain_id, multiple = FALSE) {
  # loo()'s own relative efficiency, so pp_check() and the loo_*()
  # functions weight the same draws the same way
  loo::psis(-ll, r_eff = loo_r_eff(ll, chain_id = chain_id,
                                   multiple = multiple))
}

#' Convert draws to a posterior draws object
#'
#' brms's converters, with brms's arguments and brms's output. The
#' `as_draws_*()` family takes `variable` (exact names unless `regex`)
#' and returns a posterior draws object; `as_draws()` is brms's
#' `as_draws_list()`. `as.matrix()`, `as.array()` and `as.data.frame()`
#' return brms's unclassed objects, with brms's deprecated `pars` and
#' `subset` accepted under brms's own warning.
#'
#' @param x A `frmtmb_draws` object.
#' @param variable Variables to keep, by exact name unless `regex`.
#' @param regex If `TRUE`, `variable` is a regular expression.
#' @param inc_warmup If `TRUE`, each chain's warmup iterations come
#'   before its draws, as in brms. [frm_sample()] keeps the warmup that
#'   rstan saved (`save_warmup = TRUE`, the default of rstan and of
#'   brms); with `save_warmup = FALSE` there is none, and the result
#'   holds the draws alone, as brms's does. No other method reads the
#'   warmup unless it is asked to: `ndraws()`, `summary()`, the
#'   predictions and the diagnostics use the post-warmup draws.
#' @param pars brms's deprecated alias of `variable`, a regular
#'   expression; it warns, as brms's does.
#' @param draw Draws to keep, by index.
#' @param subset brms's deprecated alias of `draw`; it warns.
#' @param row.names,optional Accepted for the generic and unused, as in
#'   brms.
#' @param ... For `as.matrix()`, `as.array()` and `as.data.frame()`, the
#'   `regex`, `fixed` and `inc_warmup` brms passes on, and the
#'   `iteration` and `chain` it hands to [posterior::subset_draws()]
#'   (`as.array(x, chain = 1)` is the first chain); anything else is
#'   refused by name, rather than silently changing nothing.
#' @return A `posterior::draws_matrix`: one column per sampled variable
#'   and one row per draw.
#' @examples
#' \donttest{
#' if (requireNamespace("posterior", quietly = TRUE) &&
#'     requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
#'   dd$y <- rnorm(80, 1 + 0.5 * dd$x + rnorm(8, 0, 0.5)[dd$g], 1)
#'   fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'   ds <- frm_sample(fit, chains = 1, iter = 500, refresh = 0)
#'
#'   # hands the draws to the posterior package, keeping the frmtmb
#'   # parameter names
#'   dm <- as_draws(ds)
#'   posterior::summarise_draws(dm)
#'   # which is what variables() lists
#'   head(variables(ds))
#' }
#' }
#' @name sample-as_draws
NULL

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws
#' @export
as_draws.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                  inc_warmup = FALSE, ...) {
  # brms's as_draws() is its as_draws_list()
  frm_check_dots(...)
  posterior::as_draws_list(draws_as_array(x, variable, regex, inc_warmup,
                                          "as_draws()"))
}

#' @exportS3Method posterior::variables
#' @export
variables.frmtmb_draws <- function(x, ...) {
  frm_check_dots(...)
  colnames(x$draws)[draws_brms_order(x)]
}

#' The permutation of the draws' columns into brms's order
#' (`brms_variable_sort()` in core): what `variables()` lists and the
#' order the `as_draws_*()` objects, `as.matrix()` and `as.data.frame()`
#' hand out. `x$draws` itself keeps the template order every positional
#' reader in this package relies on.
#'
#' @noRd
draws_brms_order <- function(x) {
  cn <- colnames(x$draws)
  fit <- x$fit
  if (is.null(fit) || is.null(fit$frame)) return(seq_along(cn))
  brms_variable_sort(fit, cn)
}

#' @rdname sample-as_draws
#' @export
as.data.frame.frmtmb_draws <- function(x, row.names = NULL, optional = TRUE,
                                       pars = NA, variable = NULL,
                                       draw = NULL, subset = NULL, ...) {
  frm_check_dots(..., .allow = draws_accessor_dots)
  a <- draws_accessor_args(x, pars, variable, draw, subset,
                           "as.data.frame()",
                           format = posterior::as_draws_df, ...)
  out <- posterior::as_draws_df(a)
  out <- as.data.frame(out)
  out$.chain <- out$.iteration <- out$.draw <- NULL
  out
}

# ---- the draws matrix in other shapes --------------------------------

#' @rdname sample-as_draws
#' @export
as.array.frmtmb_draws <- function(x, pars = NA, variable = NULL,
                                  draw = NULL, subset = NULL, ...) {
  frm_check_dots(..., .allow = draws_accessor_dots)
  unclass(draws_accessor_args(x, pars, variable, draw, subset,
                              "as.array()", ...))
}

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws_matrix
#' @export
as_draws_matrix.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                         inc_warmup = FALSE, ...) {
  frm_check_dots(...)
  posterior::as_draws_matrix(draws_as_array(x, variable, regex, inc_warmup,
                                            "as_draws_matrix()"))
}

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws_array
#' @export
as_draws_array.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                        inc_warmup = FALSE, ...) {
  frm_check_dots(...)
  draws_as_array(x, variable, regex, inc_warmup, "as_draws_array()")
}

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws_df
#' @export
as_draws_df.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                     inc_warmup = FALSE, ...) {
  frm_check_dots(...)
  posterior::as_draws_df(draws_as_array(x, variable, regex, inc_warmup,
                                        "as_draws_df()"))
}

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws_list
#' @export
as_draws_list.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                       inc_warmup = FALSE, ...) {
  frm_check_dots(...)
  posterior::as_draws_list(draws_as_array(x, variable, regex, inc_warmup,
                                          "as_draws_list()"))
}

#' @rdname sample-as_draws
#' @exportS3Method posterior::as_draws_rvars
#' @export
as_draws_rvars.frmtmb_draws <- function(x, variable = NULL, regex = FALSE,
                                        inc_warmup = FALSE, ...) {
  frm_check_dots(...)
  posterior::as_draws_rvars(draws_as_array(x, variable, regex, inc_warmup,
                                           "as_draws_rvars()"))
}

#' @rdname sample-as_draws
#' @export
as.mcmc <- function(x, ...) UseMethod("as.mcmc")

#' @rdname sample-as_draws
#' @param pars Variables to keep, in brms's spelling: `NA` (the
#'   default) for all of them, otherwise a character vector matched as
#'   a regular expression unless `fixed = TRUE`. The argument sits in
#'   brms's own second position, so `as.mcmc(x, TRUE)` is refused here
#'   exactly as brms refuses it.
#' @param fixed If `TRUE`, `pars` is matched by exact name.
#' @param combine_chains If `TRUE`, one `mcmc` object over the pooled
#'   draws; otherwise an `mcmc.list` with one component per chain, which
#'   is what coda's diagnostics (`gelman.diag()`) need.
#' @param inc_warmup If `TRUE`, each chain starts with its warmup
#'   iterations, which [frm_sample()] keeps when rstan saved them
#'   (`save_warmup = TRUE`, rstan's default and brms's). Without saved
#'   warmup the draws come alone, as in brms. As in brms, it is refused
#'   with `combine_chains = TRUE` and on thinned draws.
#' @exportS3Method coda::as.mcmc
#' @export
as.mcmc.frmtmb_draws <- function(x, pars = NA, fixed = FALSE,
                                 combine_chains = FALSE,
                                 inc_warmup = FALSE, ...) {
  if (!requireNamespace("coda", quietly = TRUE)) {
    frm_stop("as.mcmc() needs the 'coda' package; as_draws() and ",
             "as.array() give the same draws without it", call. = FALSE)
  }
  check_flag(combine_chains, "combine_chains")
  check_flag(inc_warmup, "inc_warmup")
  # brms's two refusals, in its words
  if (inc_warmup && combine_chains) {
    frm_stop("Cannot include warmup samples when 'combine_chains' is TRUE.",
             call. = FALSE)
  }
  thin <- if (inherits(x$stanfit, "stanfit")) x$stanfit@sim[["thin"]]
  if (inc_warmup && isTRUE(thin >= 2)) {
    frm_stop("Cannot include warmup samples when 'thin' >= 2.",
             call. = FALSE)
  }
  sel <- draws_select_variables(x, pars, NULL, FALSE, fixed, "as.mcmc()")
  if (combine_chains) {
    m <- x$draws[, draws_brms_order(x), drop = FALSE]
    if (!is.null(sel)) m <- m[, sel, drop = FALSE]
    return(coda::as.mcmc(m))
  }
  a <- draws_raw_array(x, inc_warmup)
  if (!is.null(sel)) a <- a[, , sel, drop = FALSE]
  dn <- list(NULL, dimnames(a)[[3L]])
  coda::as.mcmc.list(lapply(seq_len(dim(a)[2L]), function(ch) {
    coda::as.mcmc(array(a[, ch, ], dim(a)[c(1L, 3L)], dimnames = dn))
  }))
}

# ---- draws-matrix dimensions -----------------------------------------

#' Size of a draws object
#'
#' `ndraws()` counts the post-warmup draws (all chains pooled),
#' `niterations()` the draws per chain, `nchains()` the chains and
#' `nvariables()` the sampled parameters. The names and meanings are
#' posterior's; frmtmb registers methods with posterior so that the
#' generics work whether or not that package is attached.
#'
#' @param x A `frmtmb_draws` from [frm_sample()].
#' @param ... Unused. `nvariables()` carries it because
#'   posterior's generic does.
#' @return A single integer.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   ds <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   c(ndraws(ds), niterations(ds), nchains(ds), nvariables(ds))
#' }
#' }
#' @name draws-dimensions
NULL

# posterior's nchains(), ndraws() and niterations() generics take x
# alone and nvariables() takes (x, ...); dev/generics-audit2.R in
# core measured it. The signatures have to agree, because core now
# hands these generics back to posterior.
#' @rdname draws-dimensions
#' @exportS3Method posterior::ndraws
#' @export
ndraws.frmtmb_draws <- function(x) nrow(x$draws)

#' @rdname draws-dimensions
#' @exportS3Method posterior::nchains
#' @export
nchains.frmtmb_draws <- function(x) {
  draws_nchains(x)
}

#' @rdname draws-dimensions
#' @exportS3Method posterior::niterations
#' @export
niterations.frmtmb_draws <- function(x) {
  as.integer(nrow(x$draws) %/% nchains(x))
}

#' @rdname draws-dimensions
#' @exportS3Method posterior::nvariables
#' @export
nvariables.frmtmb_draws <- function(x, ...) {
  frm_check_dots(...)
  ncol(x$draws)
}

# ---- posterior summaries ---------------------------------------------

#' Summaries and intervals of draws
#'
#' `posterior_summary()` reduces draws to estimate, error and quantiles
#' in brms's column layout (`Estimate`, `Est.Error`, `Q2.5`, `Q97.5`);
#' `posterior_interval()` gives the central interval alone, in
#' rstantools' layout. Both work on a `frmtmb_draws` object and on any
#' matrix of draws, which is what makes
#' `posterior_summary(bayes_R2(ds, summary = FALSE))` work.
#'
#' `predictive_interval()` is the same central interval of
#' [posterior_predict()] draws, and `predictive_error()` is the matrix
#' of predictive residuals `y - yrep`, one row per draw.
#'
#' @param object A `frmtmb_draws`, or a matrix of draws
#'   (variables in columns).
#' @param x The same, for `posterior_summary()`, whose generic
#'   is brms's and names its first argument `x`.
#' @param probs Quantiles for `posterior_summary()`.
#' @param prob Central interval width for `posterior_interval()` and
#'   `predictive_interval()`.
#' @param robust If `TRUE`, median and MAD instead of mean and SD.
#' @param variable Optional subset of variables, by name.
#' @param pars brms's alias of `variable`, in brms's own second
#'   position on `posterior_interval()`: `NA` (the default) for every
#'   variable, otherwise a character vector matched as a regular
#'   expression unless `fixed = TRUE`. brms refuses a `pars` that is
#'   neither `NA` nor character, and so does this, which is why
#'   `posterior_interval(x, 0.9)` is a refusal and not an interval.
#' @param regex If `TRUE`, `variable` is a regular expression.
#' @param fixed If `TRUE`, `pars` is matched by exact name.
#' @param method For `predictive_error()`, which predictive draws the
#'   error is taken against: `"posterior_predict"` (the default) or
#'   `"posterior_epred"`.
#' @param ndraws,draw_ids,newdata,resp Passed to
#'   [posterior_predict()]. `predictive_error(newdata =)` re-evaluates
#'   the response term on `newdata`, so `newdata` must carry the
#'   response.
#' @param re_formula,re.form Passed to [posterior_predict()], which
#'   takes brms's `re_formula` and accepts lme4's `re.form` as an alias
#'   of it. Pass one or the other; see the *Argument spellings* section
#'   of [posterior_epred()].
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A matrix with one row per variable (or per observation, for
#'   the predictive functions), except `predictive_error()`, which
#'   returns a draws-by-observations matrix.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   ds <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   posterior_summary(ds, variable = c("b_Intercept", "b_x"))
#'   posterior_interval(ds, prob = 0.9, variable = "b_x")
#'   head(predictive_interval(ds))
#' }
#' }
#' @name sample-posterior_summary
NULL


#' @rdname sample-posterior_summary
#' @exportS3Method brms::posterior_summary
#' @export
posterior_summary.frmtmb_draws <- function(x, pars = NA, variable = NULL,
                                           probs = c(0.025, 0.975),
                                           robust = FALSE, ...) {
  # brms:::posterior_summary.brmsfit: every variable unless told
  # otherwise, including the group-level coefficients and lp__
  out <- as.matrix(x, pars = pars, variable = variable, ...)
  posterior_summary(out, probs = probs, robust = robust)
}


#' brms's `pars` argument, resolved to variable names.
#'
#' brms's `extract_pars()` takes `NA` for "every variable" and
#' otherwise a character vector matched as a regular expression against
#' the variable names, or by exact name when `fixed = TRUE`. Anything
#' else brms refuses with the message repeated here, which is why
#' `posterior_interval(ds, 0.9)` and `as.mcmc(ds, TRUE)` are refusals
#' and not answers: in brms that second position is `pars`.
#'
#' @noRd
draws_extract_pars <- function(pars, all_pars, fixed = FALSE) {
  if (!(anyNA(pars) || is.character(pars))) {
    frm_stop("Argument 'pars' must be NA or a character vector.",
             call. = FALSE)
  }
  if (anyNA(pars)) return(all_pars)
  check_flag(fixed, "fixed")
  if (fixed) return(intersect(pars, all_pars))
  unique(unlist(lapply(pars, function(p) all_pars[grepl(p, all_pars)])))
}

#' The variables a brms-style `pars`/`variable` pair selects, or `NULL`
#' for "the calling method's own default".
#'
#' brms's rule, which this follows: `variable` is exact unless `regex`,
#' `pars` is a regular expression unless `fixed`, and `pars` wins when
#' both are given because it is the older spelling of the same thing.
#'
#' @noRd
draws_select_variables <- function(x, pars = NA, variable = NULL,
                                   regex = FALSE, fixed = FALSE,
                                   what = "this function") {
  # in variables() order, so a `pars =` regex selects in brms's order
  all_pars <- variables(x)
  if (!(is.logical(pars) && length(pars) == 1L && is.na(pars))) {
    return(draws_extract_pars(pars, all_pars, fixed = fixed))
  }
  if (is.null(variable)) return(NULL)
  if (!is.character(variable)) {
    frm_stop(what, ": `variable` names variables and must be a character ",
             "vector; variables(x) lists what is there", call. = FALSE)
  }
  check_flag(regex, "regex")
  if (regex) return(draws_extract_pars(variable, all_pars))
  miss <- setdiff(variable, all_pars)
  if (length(miss)) {
    frm_stop(what, ": variable = names ", paste(miss, collapse = ", "),
             ", which the draws do not contain. variables() lists what is ",
             "there; the draws use brms's names (b_Intercept, not ",
             "(Intercept))", call. = FALSE)
  }
  variable
}

#' @rdname sample-posterior_summary
#' @export
posterior_interval <- function(object, ...) UseMethod("posterior_interval")

#' @rdname sample-posterior_summary
#' @exportS3Method rstantools::posterior_interval
#' @export
posterior_interval.frmtmb_draws <- function(object, pars = NA,
                                            variable = NULL,
                                            prob = 0.95, regex = FALSE,
                                            fixed = FALSE, ...) {
  frm_check_dots(...)
  check_probability(prob, "prob")
  ps <- as.matrix(object, pars = pars, variable = variable, regex = regex,
                  fixed = fixed)
  # rstantools' .central_intervals(), which brms reaches: every
  # variable by default, and plain dimnames
  a <- (1 - prob) / 2
  probs <- c(a, 1 - a)
  out <- t(apply(ps, 2L, stats::quantile, probs = probs))
  structure(out, dimnames = list(colnames(ps), paste0(100 * probs, "%")))
}

#' @rdname sample-posterior_summary
#' @export
predictive_interval <- function(object, ...) UseMethod("predictive_interval")

#' @rdname sample-posterior_summary
#' @exportS3Method rstantools::predictive_interval
#' @export
predictive_interval.frmtmb_draws <- function(object, prob = 0.9,
                                             newdata = NULL, resp = NULL,
                                             re_formula = arg_unset(),
                                             re.form = arg_unset(),
                                             ndraws = NULL, ...) {
  # Both spellings, on the strength of what brms DOES rather than what
  # it declares. `predictive_interval.brmsfit` declares neither, but its
  # whole body is `posterior_predict(object, ...)` and
  # `posterior_predict.brmsfit` has a `re.form` formal, so brms accepts
  # and honors `predictive_interval(x, re.form = NA)` one frame down.
  frm_check_dots(...)
  re_form <- re_form_arg(re_formula, re.form, "predictive_interval()")
  if (draws_resp_stacks(draws_base_fit(object), resp)) {
    # brms stops here too ("For the default method 'object' should be a
    # matrix."), since its posterior_predict() returns one layer per
    # response
    frm_stop("predictive_interval() on a multivariate model needs one ",
             "response: posterior_predict() without `resp` returns one ",
             "draws x observations layer per response. Name the response ",
             "with resp =", call. = FALSE)
  }
  yrep <- draws_as_caller("predictive_interval()", posterior_predict(
    object, newdata = newdata, resp = resp, re_formula = re_form,
    ndraws = ndraws))
  if (length(dim(yrep)) > 2L) {
    frm_stop("predictive_interval() needs one predicted number per ",
             "observation, and this model's draws are a matrix per ",
             "observation (multinomial counts, mixture_mvn draws or lca ",
             "item codes). Take the interval of the column you want from ",
             "posterior_predict() yourself", call. = FALSE)
  }
  a <- (1 - prob) / 2
  t(apply(yrep, 2L, stats::quantile, probs = c(a, 1 - a)))
}

#' @rdname sample-posterior_summary
#' @export
predictive_error <- function(object, ...) UseMethod("predictive_error")

#' @rdname sample-posterior_summary
#' @exportS3Method rstantools::predictive_error
#' @export
predictive_error.frmtmb_draws <- function(object, newdata = NULL,
                                          re_formula = arg_unset(),
                                          re.form = arg_unset(),
                                          method = "posterior_predict",
                                          resp = NULL, ndraws = NULL,
                                          draw_ids = NULL, ...) {
  resp <- draws_resp_read(object, resp)
  re_form <- re_form_arg(re_formula, re.form, "predictive_error()")
  method <- frm_match_arg(method,
                          c("posterior_predict", "posterior_epred"))
  fit <- draws_base_fit(object)
  want <- if (length(fit$spec$responses) > 1L) {
    draws_resp_set(fit, resp)
  } else {
    resp %||% names(fit$spec$responses)
  }
  # subset(): one response at a time, on newdata's rows where its subset
  # is TRUE, as brms asks
  subset_resp_check(fit, want, "predictive_error()")
  if (length(want) == 1L) newdata <- subset_newdata(fit, want, newdata)
  ys <- lapply(want, draws_error_y, fit = fit, newdata = newdata)
  # brms's `method`: the predictive draws the error is taken against,
  # either the predictive distribution or the expectation. Several
  # responses are drawn in ONE call, so a set_rescor(TRUE) model's
  # errors carry the residual correlation its joint draw has
  yrep <- draws_as_caller("predictive_error()",
                          if (identical(method, "posterior_epred")) {
    posterior_epred(object, newdata = newdata, re_formula = re_form,
                    resp = want, ndraws = ndraws, draw_ids = draw_ids)
  } else {
    posterior_predict(object, newdata = newdata, re_formula = re_form,
                      resp = want, ndraws = ndraws,
                      draw_ids = draw_ids)
  })
  # brms's convention: the error is y - yrep, one row per draw
  if (length(want) == 1L) {
    return(sweep(-yrep, 2L, as.numeric(ys[[1L]]), "+"))
  }
  # a layer is draws-major, so the observed value repeats per draw; this
  # also holds where one draw or one row would drop the layer's dim
  for (j in seq_along(want)) {
    yrep[, , j] <- rep(as.numeric(ys[[j]]), each = dim(yrep)[1L]) -
      yrep[, , j]
  }
  yrep
}

#' The observed response one predictive error is taken against, after
#' the refusals that say why some responses have none.
#'
#' @noRd
draws_error_y <- function(fit, resp, newdata) {
  # brms refuses a predictive error, and so residuals(), for every
  # polytomous family whatever the method (its is_polytomous(); brms
  # 2.23.0, dev/correct-log/brms-resid.txt). The same families as
  # frmtmb's residuals() refuses: a category, or counts or proportions
  # over categories (brms's simplex families are polytomous too)
  fam <- fit$spec$responses[[resp]]$family
  if (isTRUE(fam[["type"]] %in% c("ordinal", "categorical")) ||
        isTRUE(fam[["family"]] %in% draws_count_cats) ||
        !is.null(fam[["simplex"]])) {
    frm_stop("predictive_error() and residuals() are not defined for the ",
             "'", fam[["family"]], "' family, as in brms: the response is ",
             "a category, or a set of counts or proportions over ",
             "categories, so y - yrep has no scale to be read on",
             call. = FALSE)
  }
  y <- draws_response_values(fit, resp, newdata, "predictive_error()")
  if (is.matrix(y)) {
    frm_stop("predictive_error() needs a vector response; this one is a ",
             "matrix (multinomial counts, mixture_mvn columns or lca ",
             "items), and 'the' error of a row of counts is not defined. ",
             "Subtract the column you want from posterior_predict() ",
             "yourself", call. = FALSE)
  }
  y
}

#' A fitted response as it was OBSERVED: `NA` where an `mi()` response
#' is missing.
#'
#' The frame keeps a placeholder at those rows, and the tape reads
#' the latent value there instead; read as an observation, the
#' placeholder made `predictive_error()` report a residual at a row
#' nobody observed. brms keeps its `Y` `NA` there (`get_y()` with
#' `internal = TRUE`), so its predictive error and `bayes_R2()` are `NA`,
#' and its `pp_check()` drops the row with a warning. Under `mi(sd = )`
#' only the rows with no measurement are missing. The frame is read
#' here rather than through core so this package needs no newer frmtmb.
#'
#' @noRd
draws_observed_y <- function(fit, resp) {
  y <- fit$frame[["y"]][[resp]]
  mm <- fit$frame[["mi_map"]][[resp]]
  if (is.null(mm) || is.matrix(y)) return(y)
  miss <- if (is.null(mm$obs)) mm$rows else setdiff(mm$rows, mm$obs)
  y[c(miss, mm$unread)] <- NA
  y
}

#' The observed response the predictive error is taken against: the
#' fitted rows, or `newdata`'s own column when one is given.
#'
#' The response TERM is re-evaluated on `newdata`, not looked up by
#' column name, so a transformed response (`log(y) ~ x`) is handled the
#' same way the model frame handled it.
#'
#' @noRd
draws_response_values <- function(fit, resp, newdata, what) {
  if (is.null(newdata)) return(draws_observed_y(fit, resp))
  rspec <- fit$spec$responses[[resp]]
  y <- tryCatch(eval(rspec$resp_expr, newdata, rspec$formula_env),
                error = function(e) NULL)
  if (is.null(y) || length(y) != nrow(newdata)) {
    frm_stop(what, " needs the observed response to subtract from, and ",
             "newdata does not supply '", deparse1(rspec$resp_expr),
             "' for its ", nrow(newdata), " rows. Add the response column ",
             "to newdata, or call posterior_predict(newdata =) and ",
             "subtract your own", call. = FALSE)
  }
  # a bernoulli response is compared with the draws on its 0/1 codes,
  # coded as the fit coded it
  response_codes_newdata(rspec, y, what)
}

# ---- structural delegations to the originating fit -------------------
#
# These read only the model's STRUCTURE, never its estimates, so they go
# straight to the fit even when it was assembled by the formula route
# and has no maximum-likelihood estimate behind it (draws_base_fit()).

#' Model structure behind a set of draws
#'
#' `nobs()`, `formula()`, `family()`, `getCall()` and `ngrps()` on a
#' `frmtmb_draws` report the model the sampler ran, by delegating to the
#' fit stored inside it. They read structure only, so they work on draws
#' from the formula route, which has no maximum-likelihood estimate.
#'
#' `coef()`, `fixef()`, `ranef()` and `VarCorr()` are posterior
#' quantities, not structural ones, and they are brms's methods on these
#' draws, compared `identical()` against brms's own installed methods in
#' `dev/brmsnames-findings.md`. `fixef()` is a coefficients x statistics
#' matrix; `ranef()` and `coef()` are a list keyed by grouping factor of
#' `levels x statistics x coefficients` arrays, and `coef()` broadcasts
#' every population-level coefficient over the levels, as brms's does;
#' `VarCorr()` is a list keyed by grouping factor with `sd`, and `cor` and
#' `cov` when the group has correlations, then `residual__`. With
#' `summary = FALSE` each returns brms's raw draws instead: a draws x
#' coefficients matrix, a `draws x levels x coefficients` array, or a
#' `draws x coefficients x coefficients` array.
#'
#' `VarCorr()`'s standard deviations and correlations are computed per
#' draw from the sampled covariance parameters, because the sampler
#' stores `theta` and not brms's `sd_` and `cor_` draws.
#'
#' @param object,x A `frmtmb_draws` from [frm_sample()].
#' @param summary If `TRUE` (brms's default), summaries; otherwise the
#'   draws, as above.
#' @param robust If `TRUE`, median and MAD instead of mean and SD.
#' @param probs The quantiles to report.
#' @param pars For `fixef()` and `ranef()`, the coefficients to keep, by
#'   name without the `b_` prefix, as in brms.
#' @param groups For `ranef()`, the grouping factors to keep.
#' @param sigma Ignored, as in brms.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return As for the corresponding `frmtmb_fit` method.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   ds <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   nobs(ds)
#'   ngrps(ds)
#'   coef(ds)$g[1:3, , "Intercept"]
#'   dim(ranef(ds, summary = FALSE)$g)
#'   VarCorr(ds)$g$sd
#' }
#' }
#' @name draws-structure
NULL

#' @rdname draws-structure
#' @export
nobs.frmtmb_draws <- function(object, ...) {
  # the fit's own method checks the arguments and reads brms's `resp`
  stats::nobs(draws_base_fit(object), ...)
}

#' @rdname draws-structure
#' @export
formula.frmtmb_draws <- function(x, ...) {
  frm_check_dots(...)
  stats::formula(draws_base_fit(x))
}

#' @rdname draws-structure
#' @export
family.frmtmb_draws <- function(object, ...) {
  frm_check_dots(...)
  stats::family(draws_base_fit(object))
}

#' @rdname draws-structure
#' @export
getCall.frmtmb_draws <- function(x, ...) {
  frm_check_dots(...)
  x$fit$call
}

#' @exportS3Method brms::ngrps
#' @rawNamespace S3method(lme4::ngrps,frmtmb_draws)
#' @export
ngrps.frmtmb_draws <- function(object, ...) {
  frm_check_dots(...)
  ngrps(draws_base_fit(object))
}

#' @rdname draws-structure
#' @export
coef.frmtmb_draws <- function(object, summary = TRUE, robust = FALSE,
                              probs = c(0.025, 0.975), ...) {
  # brms:::coef.brmsfit: fixef draws broadcast over each group's levels
  # with the group's own coefficient draws added, a coefficient the group
  # does not vary added as 0
  frm_check_dots(...)
  check_flag(summary, "summary")
  if (!length(draws_ranef_layout(object))) {
    frm_stop("No group-level effects detected. Call method 'fixef' to ",
             "access population-level effects.", call. = FALSE)
  }
  fe <- fixef(object, summary = FALSE)
  co <- draws_as_caller("coef()", re_formula = FALSE,
                        ranef(object, summary = FALSE))
  all_ranef_names <- unique(unlist(lapply(co, function(a) dimnames(a)[[3L]])))
  fixef_names <- colnames(fe)
  no_digits <- function(v) regmatches(v, regexpr("^[^\\[]+", v))
  fixef_no_digits <- no_digits(fixef_names)
  miss_fixef <- setdiff(all_ranef_names, fixef_names)
  miss_fixef_no_digits <- no_digits(miss_fixef)
  new_fixef <- stats::setNames(vector("list", length(miss_fixef)),
                               miss_fixef)
  for (k in seq_along(miss_fixef)) {
    mk <- match(miss_fixef_no_digits[k], fixef_names)
    if (!is.na(mk)) {
      new_fixef[[k]] <- fe[, mk]
    } else if (!miss_fixef[k] %in% fixef_no_digits) {
      new_fixef[[k]] <- 0
    }
  }
  rm_fixef <- fixef_names %in% miss_fixef_no_digits
  fe <- fe[, !rm_fixef, drop = FALSE]
  fe <- do.call(cbind, c(list(fe), Filter(Negate(is.null), new_fixef)))
  for (g in names(co)) {
    ranef_names <- dimnames(co[[g]])[[3L]]
    ranef_no_digits <- no_digits(ranef_names)
    miss_ranef <- setdiff(fixef_names, ranef_names)
    miss_ranef_no_digits <- no_digits(miss_ranef)
    new_ranef <- stats::setNames(vector("list", length(miss_ranef)),
                                 miss_ranef)
    for (k in seq_along(miss_ranef)) {
      mr <- match(miss_ranef_no_digits[k], ranef_names)
      if (!is.na(mr)) {
        new_ranef[[k]] <- co[[g]][, , mr]
      } else if (!miss_ranef[k] %in% ranef_no_digits) {
        new_ranef[[k]] <- array(0, dim = dim(co[[g]])[1:2])
      }
    }
    rm_ranef <- ranef_names %in% miss_ranef_no_digits
    A <- co[[g]][, , !rm_ranef, drop = FALSE]
    add <- Filter(Negate(is.null), new_ranef)
    if (length(add)) {
      dn <- dimnames(A)
      A <- array(c(A, unlist(add)),
                 dim = c(dim(A)[1:2], dim(A)[3L] + length(add)),
                 dimnames = list(dn[[1L]], dn[[2L]],
                                 c(dn[[3L]], names(add))))
    }
    for (nm in dimnames(A)[[3L]]) {
      A[, , nm] <- fe[, nm] + A[, , nm]
    }
    if (summary) A <- posterior_summary(A, probs, robust)
    co[[g]] <- A
  }
  co
}


# ---- sampler diagnostics and plots -----------------------------------

#' Sampler diagnostics and MCMC plots
#'
#' `rhat()` and `neff_ratio()` are the convergence diagnostics brms
#' reports, computed by the posterior package on these draws:
#' `rhat()` is the rank-normalized split-R-hat and `neff_ratio()` is
#' `min(ess_bulk, ess_tail) / ndraws`. `nuts_params()` and
#' `log_posterior()` delegate to bayesplot's `stanfit` methods on the
#' `stanfit` inside the draws object, which is what brms does too, so
#' every `bayesplot::mcmc_nuts_*()` display works. `mcmc_plot()` is
#' brms's spelling for "call a bayesplot `mcmc_*` function on these
#' draws"; `pairs()` is `bayesplot::mcmc_pairs()`.
#'
#' All of these report brms's parameter names (`b_x`,
#' `r_g[1,Intercept]`), not Stan's `par[1]`, except `nuts_params()`,
#' whose rows are the sampler's own quantities and not model
#' parameters.
#'
#' @section Which R-hat this is:
#' `rhat()` follows brms, whose `rhat.brmsfit()` is
#' `posterior::summarise_draws(rhat = posterior::rhat)`. That is the
#' rank-normalized split-R-hat of Vehtari et al. (2021), the maximum of
#' the bulk and tail quantities, and it is NOT the classic split-R-hat
#' that `rstan::summary()` reports. The two disagree by about the size
#' of the excess over 1 that either of them reports, so `rhat(ds)` and
#' `ds$stanfit` do not agree and are not meant to.
#'
#' `summary(ds)` agrees with `rhat(ds)`, because it reports the same
#' three posterior quantities `brms:::summary.brmsfit()` reports, under
#' the same column names: `Rhat`, `Bulk_ESS` and `Tail_ESS`. The
#' sampler's own classic split-R-hat and `n_eff` are in
#' `rstan::summary(ds$stanfit)$summary` for anyone who wants them.
#'
#' @section Two different `pars` rules, both brms's:
#' brms spells two different selectors `pars`, and this page carries
#' both because it documents methods on either side of the line.
#'
#' `mcmc_plot()` takes brms's deprecated alias of `variable`: `NA` is
#' every variable, a string is a regular expression unless
#' `fixed = TRUE`, and anything that is neither `NA` nor character is
#' refused. `as.mcmc()` and `posterior_interval()` take the same one.
#'
#' `rhat()` and `neff_ratio()` do not. brms's `rhat.brmsfit()` passes
#' `variable = pars` straight to `as_draws_array()`, so `NULL` is every
#' variable, a string is an EXACT variable name, `regex = TRUE` makes
#' it a regular expression, and a name that is not there is an error.
#' These two follow that rule, which is why their default is `NULL` and
#' not `NA`.
#'
#' @param object,x A `frmtmb_draws` from [frm_sample()].
#' @param type The bayesplot function to call, without the `mcmc_`
#'   prefix (default `"intervals"`).
#' @param variable For `mcmc_plot()` and `pairs()`, the variables to
#'   use, by name; it defaults to everything except the group-level
#'   coefficients and `lp__` (and to four of those for `pairs()`).
#'   `rhat()` and `neff_ratio()` do not take it,
#'   because brms's do not: their selector is `pars`. Naming it on
#'   either of those two is silently ignored today; see `...`.
#' @param pars Which variables to report, in brms's spelling. The rule
#'   differs by method; see *Two different `pars` rules, both brms's*.
#' @param regex For `rhat()` and `neff_ratio()`, `TRUE` makes `pars` a
#'   regular expression; for `mcmc_plot()` and `pairs()`, it makes
#'   `variable` one.
#' @param fixed For `mcmc_plot()` and `pairs()`, `TRUE` matches `pars` by
#'   exact name rather than as a regular expression.
#' @param ... For `mcmc_plot()` and `pairs()`, passed to the bayesplot
#'   function; for `nuts_params()` and `log_posterior()`, passed to
#'   bayesplot's own `stanfit` method, so `nuts_params(x, "stepsize__")`
#'   reaches its `pars`, and `inc_warmup = TRUE` reaches bayesplot's.
#'   **`rhat()` and `neff_ratio()` read `inc_warmup` from it and
#'   nothing else**: `inc_warmup = TRUE` computes the diagnostic over
#'   the saved warmup too, as brms's `...` to `as_draws_array()` does,
#'   and an argument they do not have, such as `variable = "x"`, is
#'   accepted and IGNORED rather than refused, and the whole set of
#'   variables comes back. brms errors on that call. A refusal is
#'   coming from `frm_check_dots()` (plan item 2.5e); until it lands,
#'   this is the accurate statement of what happens.
#' @return A ggplot object, or the diagnostic data frame / vector
#'   bayesplot returns.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     requireNamespace("bayesplot", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(9)
#'   dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#'   dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#'   ds <- frm_sample(bf(y ~ x + (1 | g)), family = gaussian(),
#'                    data = dd, chains = 1, iter = 500, refresh = 0)
#'   mcmc_plot(ds)
#'   mcmc_plot(ds, type = "trace", variable = "b_x")
#'   head(rhat(ds))
#' }
#' }
#' @name draws-diagnostics
NULL

#' @rdname draws-diagnostics
#' @export
mcmc_plot <- function(object, ...) UseMethod("mcmc_plot")

#' @rdname draws-diagnostics
#' @exportS3Method brms::mcmc_plot
#' @export
mcmc_plot.frmtmb_draws <- function(object, pars = NA,
                                   type = "intervals", variable = NULL,
                                   regex = FALSE, fixed = FALSE, ...) {
  sel <- draws_select_variables(object, pars, variable, regex, fixed,
                                "mcmc_plot()")
  fun <- draws_bayesplot_fun(paste0("mcmc_", type), "mcmc_plot(type =)")
  a <- draws_raw_array(object)
  keep <- sel %||% draws_outer_cols(object)
  if (!length(keep)) {
    frm_stop("mcmc_plot(): no variable was selected. variables(x) lists ",
             "what is there", call. = FALSE)
  }
  fun(a[, , keep, drop = FALSE], ...)
}

#' @rdname draws-diagnostics
#' @export
pairs.frmtmb_draws <- function(x, pars = NA, variable = NULL,
                               regex = FALSE, fixed = FALSE, ...) {
  # brms's slots: pars, variable, regex, fixed. With none given, brms
  # plots its default plot variables; here, the model's outer
  # parameters, at most four of them, because a pairs grid over every
  # parameter of a model is unreadable
  sel <- draws_select_variables(x, pars, variable, regex, fixed, "pairs()")
  a <- draws_raw_array(x)
  keep <- sel %||% utils::head(draws_outer_cols(x), 4L)
  if (!length(keep)) {
    frm_stop("pairs(): no variable was selected. variables(x) lists what ",
             "is there", call. = FALSE)
  }
  draws_bayesplot_fun("mcmc_pairs", "pairs()")(a[, , keep, drop = FALSE],
                                               ...)
}

#' One bayesplot function by name, or an error that names the argument
#' that produced the name (bayesplot's own "object not found" would name
#' neither the type nor the function that asked for it).
#'
#' @noRd
draws_bayesplot_fun <- function(nm, what) {
  if (!requireNamespace("bayesplot", quietly = TRUE)) {
    frm_stop(what, " needs the 'bayesplot' package; as.array() gives the ",
             "draws in the layout bayesplot expects if you would rather ",
             "call it yourself", call. = FALSE)
  }
  ns <- asNamespace("bayesplot")
  if (!exists(nm, envir = ns, inherits = FALSE)) {
    frm_stop(what, " asks for bayesplot::", nm, "(), which does not exist. ",
             "The argument is the function name without its 'mcmc_' ",
             "prefix, for example \"intervals\", \"trace\", \"areas\" or ",
             "\"hist\"", call. = FALSE)
  }
  get(nm, envir = ns)
}

#' @rdname draws-diagnostics
#' @export
nuts_params <- function(object, ...) UseMethod("nuts_params")

#' @rdname draws-diagnostics
#' @exportS3Method bayesplot::nuts_params
#' @export
nuts_params.frmtmb_draws <- function(object, ...) {
  draws_require_stanfit(object, "nuts_params()")
  draws_bayesplot_ns("nuts_params()")$nuts_params(object$stanfit, ...)
}

#' Refuse a sampler diagnostic on draws that carry no `stanfit`.
#'
#' bayesplot reads these off the sampler's own object, and on `NULL` it
#' answers "no applicable method", which names neither the draws nor
#' what is missing from them.
#'
#' @noRd
draws_require_stanfit <- function(x, what) {
  if (!is.null(x$stanfit)) return(invisible(NULL))
  frm_stop(what, " reads the sampler's own diagnostics off `x$stanfit`, and ",
           "these draws have none: the object was built from a draws matrix ",
           "without a sampler run. frm_sample() returns draws that carry it",
           call. = FALSE)
}

#' @rdname draws-diagnostics
#' @export
log_posterior <- function(object, ...) UseMethod("log_posterior")

#' @rdname draws-diagnostics
#' @exportS3Method bayesplot::log_posterior
#' @export
log_posterior.frmtmb_draws <- function(object, ...) {
  draws_require_stanfit(object, "log_posterior()")
  draws_bayesplot_ns("log_posterior()")$log_posterior(object$stanfit, ...)
}

#' @rdname draws-diagnostics
#' @export
rhat <- function(x, ...) UseMethod("rhat")

#' @rdname draws-diagnostics
#' @exportS3Method bayesplot::rhat
#' @rawNamespace S3method(posterior::rhat,frmtmb_draws)
#' @export
rhat.frmtmb_draws <- function(x, pars = NULL, regex = FALSE, ...) {
  a <- draws_diag_array(x, pars, regex, "rhat()", ...)
  tab <- posterior::summarise_draws(a, rhat = posterior::rhat)
  stats::setNames(tab$rhat, tab$variable)
}

#' @rdname draws-diagnostics
#' @export
neff_ratio <- function(object, ...) UseMethod("neff_ratio")

#' @rdname draws-diagnostics
#' @exportS3Method bayesplot::neff_ratio
#' @export
neff_ratio.frmtmb_draws <- function(object, pars = NULL, regex = FALSE,
                                    ...) {
  a <- draws_diag_array(object, pars, regex, "neff_ratio()", ...)
  tab <- posterior::summarise_draws(a, ess_bulk = posterior::ess_bulk,
                                    ess_tail = posterior::ess_tail)
  # brms's neff_ratio.brmsfit: the SMALLER of the bulk and tail
  # effective sizes over the draw count, not rstan's n_eff
  stats::setNames(pmin(tab$ess_bulk, tab$ess_tail) /
                    posterior::ndraws(a), tab$variable)
}

#' The chain-separated draws array the two convergence diagnostics are
#' computed on, restricted to the variables `pars` names.
#'
#' It goes through `as_draws_array()` rather than through the
#' `stanfit`, which is what puts frmtmb's own parameter names on the
#' result: the `stanfit` carries Stan's `beta[1]`, `betad` and `theta`,
#' which `variables(x)` does not list and `rhat(x)["x"]` cannot reach.
#'
#' `pars` is handled the way brms's `rhat.brmsfit()` handles it, which
#' is NOT the way brms's `as.mcmc()`, `mcmc_plot()` and
#' `posterior_interval()` handle an argument of the same name. Those
#' three go through brms's `extract_pars()`, where `NA` means "every
#' variable" and a string is a regular expression. These two instead
#' pass `variable = pars` to `as_draws_array()`, so `NULL` means every
#' variable and a string is an EXACT name unless `regex = TRUE`. The
#' difference is brms's, not this package's, and it is measured in
#' `dev/brmsmatch-findings.md`.
#'
#' brms passes `...` on to `as_draws_array()`, so `inc_warmup = TRUE`
#' computes the diagnostic over the warmup too, as it does there.
#'
#' @noRd
draws_diag_array <- function(x, pars, regex, what, inc_warmup = FALSE,
                             ...) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    frm_stop(what, " needs the 'posterior' package: it computes the ",
             "diagnostic brms reports, which is posterior's. The sampler's ",
             "own classic split-R-hat and n_eff are in `x$stanfit` without ",
             "it", call. = FALSE)
  }
  a <- draws_as_array(x, inc_warmup = inc_warmup, what = what)
  if (is.null(pars)) return(a)
  check_flag(regex, "regex")
  draws_subset_variable(a, pars, regex, what)
}

#' bayesplot's namespace, or an error naming the accessor that wanted it.
#'
#' @noRd
draws_bayesplot_ns <- function(what) {
  if (!requireNamespace("bayesplot", quietly = TRUE)) {
    frm_stop(what, " needs the 'bayesplot' package: it reads the sampler ",
             "diagnostics off the stanfit, which is `ds$stanfit` if you ",
             "would rather use rstan directly", call. = FALSE)
  }
  asNamespace("bayesplot")
}

# ---- mixture membership ----------------------------------------------

#' Posterior mixture-component probabilities
#'
#' For a [frmtmb::mixture()], [frmtmb.latent::mixture_mvn()] or `frmtmb.latent::lca()` fit, the posterior
#' probability that each observation came from each component,
#' propagating the uncertainty in the parameters: the fit-side
#' [frmtmb::mixture_probs()] computation is run at every draw. brms calls this
#' `pp_mixture()`.
#'
#' The argument order is brms's, so `summary` sits in brms's own
#' eighth position and not in the second: the second is `newdata`.
#'
#' @param x A `frmtmb_draws` from [frm_sample()].
#' @param newdata,re_formula Accepted for brms's signature and refused:
#'   [frmtmb::mixture_probs()] is a statement about the rows the model
#'   was fitted on.
#' @param resp The response whose mixture to report, for a
#'   multivariate model.
#' @param log If `TRUE`, log probabilities.
#' @param summary If `TRUE` (the default, as in brms), an
#'   `observations x statistics x components` array of summaries;
#'   otherwise the raw `draws x observations x components` array.
#' @param robust If `TRUE`, median and MAD instead of mean and SD.
#' @param probs The two quantiles the summary reports.
#' @param ndraws Number of draws to use (default: all).
#' @param draw_ids The draws to use, by row index, instead of the
#'   evenly spaced subsample `ndraws` takes.
#' @param ... Unused.
#' @return An array; see `summary`. For a group-level mixture
#'   (`mixture(groups = )`, `frmtmb.latent::lca()`) the rows are groups, as in
#'   [frmtmb::mixture_probs()].
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(4)
#'   dd <- data.frame(y = c(rnorm(60, -2), rnorm(60, 3)))
#'   fit <- frm(bf(y ~ 1), family = frmtmb::mixture(gaussian(), gaussian()),
#'              data = dd)
#'   ds <- frm_sample(fit, chains = 1, iter = 400, refresh = 0)
#'   head(pp_mixture(ds)[, "Estimate", ])
#' }
#' }
#' @seealso [frmtmb::pp_mixture()], the same array on a fit, at the
#'   estimates.
#' @exportS3Method brms::pp_mixture
#' @export
pp_mixture.frmtmb_draws <- function(x, newdata = NULL,
                                    re_formula = arg_unset(),
                                    resp = NULL, ndraws = NULL,
                                    draw_ids = NULL,
                                    log = FALSE, summary = TRUE,
                                    robust = FALSE,
                                    probs = c(0.025, 0.975), ...) {
  resp <- draws_resp_read(x, resp)
  draws_refuse_newdata(newdata, re_formula, arg_unset(), "pp_mixture()",
                       "mixture_probs() classifies the rows the model ",
                       "was fitted on: the component probability of a ",
                       "row is a statement about that row's own ",
                       "response, and newdata carries no response to ",
                       "classify")
  if (length(x$fit$spec$responses) > 1L) {
    # refuses an unknown name and one given twice; brms takes one response
    # and no fewer here, unlike its other methods
    resp <- draws_resp_set(x$fit, resp)
    if (length(resp) != 1L) resp_refuse_single()
  }
  rsp <- x$fit$spec$responses[[resp %||% 1L]]
  if (is.null(rsp$family[["mix"]])) {
    # brms's words, as frmtmb::pp_mixture() gives them on a fit
    frm_stop("Method 'pp_mixture' can only be applied to mixture models.",
             call. = FALSE)
  }
  check_flag(log, "log")
  check_flag(summary, "summary")
  check_flag(robust, "robust")
  idx <- draws_index(x)
  rows <- draws_subsample(x, ndraws, draw_ids)
  pick <- function(f) {
    f[["resp_pick"]] <- resp
    f
  }
  draws_laplace_probe(x, "pp_mixture()", function(fill) {
    mixture_probs(pick(draws_fit_at(x, rows[1L], idx, fill)))
  })
  watch <- draws_laplace_watch(x, "pp_mixture()")
  out <- NULL
  for (k in seq_along(rows)) {
    P <- watch(function(fill) {
      mixture_probs(pick(draws_fit_at(x, rows[k], idx, fill)))
    })
    if (is.null(out)) {
      out <- array(NA_real_, c(length(rows), nrow(P), ncol(P)),
                   dimnames = list(NULL, rownames(P), colnames(P)))
    }
    out[k, , ] <- P
  }
  if (log) out <- log(out)
  if (!summary) return(out)
  st <- draws_summarize_margin(out, probs, robust)
  # brms's names for the summary, which frmtmb::pp_mixture() on a fit
  # gives too: the rows numbered and the components "P(K = k | Y)". A
  # group-level mixture keeps its group names on the rows
  dimnames(st)[[1L]] <- dimnames(st)[[1L]] %||% seq_len(dim(st)[1L])
  dimnames(st)[[3L]] <- paste0("P(K = ", seq_len(dim(st)[3L]), " | Y)")
  st
}

#' brms's `posterior_summary()` over the first margin of a
#' draws x rows x components array, with its statistic and quantile
#' switches.
#'
#' @noRd
draws_summarize_margin <- function(out, probs = c(0.025, 0.975),
                                   robust = FALSE) {
  if (!is.numeric(probs) || length(probs) != 2L || anyNA(probs) ||
        any(probs <= 0) || any(probs >= 1)) {
    frm_stop("probs must be two numbers strictly between 0 and 1",
             call. = FALSE)
  }
  qn <- paste0("Q", probs * 100)
  st <- array(NA_real_, c(dim(out)[2L], 4L, dim(out)[3L]),
              dimnames = list(dimnames(out)[[2L]],
                              c("Estimate", "Est.Error", qn),
                              dimnames(out)[[3L]]))
  st[, "Estimate", ] <- apply(out, c(2, 3),
                              if (robust) stats::median else mean)
  st[, "Est.Error", ] <- apply(out, c(2, 3),
                               if (robust) stats::mad else stats::sd)
  st[, qn[1L], ] <- apply(out, c(2, 3), stats::quantile, probs[1L])
  st[, qn[2L], ] <- apply(out, c(2, 3), stats::quantile, probs[2L])
  st
}

#' Whether `posterior_predict()` draws response `resp` as a walk over
#' the fitted rows (a hidden state sequence, a group-level latent
#' class, a correlated residual), and so refuses `re_formula` for it, and
#' `newdata` where `draws_pp_refuses_newdata()` says so. brms's `cov = FALSE`
#' ARMA is not one: its rows are drawn one by one around their one-step means.
#'
#' @noRd
draws_pp_structured <- function(fit, resp,
                                av = fit$frame[["aterm_values"]][[resp]]) {
  ctx0 <- sim_context(fit, fit$spec$responses[[resp]], list(),
                      aterms = av)
  if (resp %in% arma_cond_resp(fit)) ctx0[["autocor"]] <- NULL
  sim_is_structured(ctx0)
}

#' Whether `posterior_predict(newdata =)` refuses response `resp`. A residual
#' correlation of either form is drawn on newdata's own groups and times, so
#' only a family that draws through its own simulator is left: its walk indexes
#' the rows the model was fitted on. `log_lik()` names the alternatives by this
#' test, so its refusal cannot point at a route that answers, or the reverse.
#'
#' @noRd
draws_pp_refuses_newdata <- function(fit, resp,
                                     av = fit$frame[["aterm_values"]][[resp]]) {
  ctx0 <- sim_context(fit, fit$spec$responses[[resp]], list(),
                      aterms = av)
  ctx0[["autocor"]] <- NULL
  sim_is_structured(ctx0)
}

#' Whether `newdata` holds exactly the rows the model was fitted on:
#' the fit's own model frame object (`x$data`, `model.frame()`), or data
#' in which every variable the model reads is present and equals its
#' fitted value, row for row. The model frame is a function of those
#' variables, so such newdata asks the leave-one-out functions for the
#' rows they already answer, and brms's answer there is theirs.
#'
#' The variables are the frame's variables and those stored beside it
#' (`frame$raw_vars`: a transform's variable, `x` of `poly(x, 2)`, and
#' the upper bound `y2` of `cens(cc, y2)`), so a frame column alone does
#' not vouch for a variable the frame does not hold: in the first review
#' a moved `y2` was taken for the fitted rows, whose density it changes
#' (review 2026-11-10, item 1). Every frame column `newdata` holds is
#' compared as well. A variable with no stored value cannot be checked,
#' and refuses. A frame rebuilt from the variables is not compared:
#' `poly()` rebuilt from its stored coefficients differs from the fitted
#' basis by rounding (2.8e-16), which an exact test cannot tell from
#' other data.
#'
#' @noRd
draws_newdata_is_fitted <- function(x, newdata) {
  fit <- draws_base_fit(x)
  mf <- fit[["data"]]
  if (!is.data.frame(newdata) || !is.data.frame(mf) ||
        nrow(newdata) != nrow(mf)) {
    return(FALSE)
  }
  # the frame itself: it is the fitted rows by construction
  if (identical(newdata, mf)) return(TRUE)
  draws_newdata_matches(fit, newdata, NULL)
}

#' The pairs of columns the fitted-rows checks compare: every variable
#' the model reads (`draws_newdata_is_fitted()` says which), as `newdata`
#' holds it and as the fit stored it, and every frame column `newdata`
#' holds. The name of a variable `newdata` lacks rides along as the
#' `missing` attribute of an empty list.
#'
#' @noRd
draws_newdata_cols <- function(fit, newdata) {
  mf <- fit[["data"]]
  raw <- fit$frame[["raw_vars"]]
  if (!is.data.frame(raw)) raw <- NULL
  tt <- attr(mf, "terms")
  vars <- union(union(union(fit$frame[["data_vars"]], names(raw)),
                      if (!is.null(tt)) all.vars(attr(tt, "variables"))),
                names(mf)[make.names(names(mf)) == names(mf)])
  lack <- setdiff(vars, names(newdata))
  if (!length(vars) || length(lack)) {
    return(structure(list(), missing = lack[1L] %||% NA_character_))
  }
  out <- lapply(vars, function(v) {
    list(new = newdata[[v]], ref = if (v %in% names(mf)) mf[[v]] else
      raw[[v]])
  })
  held <- intersect(names(mf), names(newdata))
  c(stats::setNames(out, vars),
    stats::setNames(lapply(held, function(v) {
      list(new = newdata[[v]], ref = mf[[v]])
    }), held))
}

#' Whether two columns hold the same values: labels as text (a factor's
#' level set is the frame's business, not the rows'), a label against a
#' number never, and otherwise the same class and exactly the same
#' numbers.
#'
#' @noRd
draws_same_col <- function(a, b) {
  if (is.null(a) || is.null(b)) return(FALSE)
  lab_a <- is.factor(a) || is.character(a)
  lab_b <- is.factor(b) || is.character(b)
  if (lab_a || lab_b) {
    return(lab_a && lab_b && identical(as.character(a), as.character(b)))
  }
  if (is.logical(a) != is.logical(b) ||
        !identical(oldClass(a), oldClass(b))) {
    return(FALSE)
  }
  isTRUE(all.equal(unclass(a), unclass(b), tolerance = 0,
                   check.attributes = FALSE))
}

#' The fitted rows `rows` of a column, cut as `[.data.frame` cuts
#' newdata's, so a matrix column of a frame's subset (`poly(x, 2)`) keeps
#' the class it has there; `NULL` rows is every row, in order.
#'
#' @noRd
draws_cut_rows <- function(v, rows) {
  if (is.null(rows) || is.null(v)) return(v)
  if (length(dim(v)) == 2L) v[rows, , drop = FALSE] else v[rows]
}

#' Whether every variable the model reads is in `newdata` and equals its
#' value in the fitted rows `rows` (`NULL`: all of them, in order), row
#' for row. With `which = TRUE`, the name of the first column that does
#' not, `NA` when every one does.
#'
#' @noRd
draws_newdata_matches <- function(fit, newdata, rows, which = FALSE) {
  pairs <- draws_newdata_cols(fit, newdata)
  if (!length(pairs)) {
    return(if (which) attr(pairs, "missing") %||% NA_character_ else FALSE)
  }
  ok <- vapply(pairs, function(p) {
    draws_same_col(p$new, draws_cut_rows(p$ref, rows))
  }, NA)
  if (which) return(if (all(ok)) NA_character_ else names(pairs)[!ok][1L])
  all(ok)
}

#' A key per row of a column that two rows share exactly when they hold
#' the same value: labels as text, numbers in their exact hexadecimal
#' form, a matrix column by all its columns.
#'
#' @noRd
draws_row_key <- function(v) {
  if (length(dim(v)) == 2L) {
    return(do.call(paste, c(lapply(seq_len(ncol(v)), function(j) {
      draws_row_key(v[, j])
    }), sep = "\t")))
  }
  if (is.factor(v) || is.character(v)) return(paste0("L", as.character(v)))
  if (is.logical(v)) return(paste0("B", as.character(v)))
  sprintf("%a", as.numeric(unclass(v)))
}

#' The fitted rows a SUBSET of them given as `newdata` holds, for
#' `log_lik()` and the criteria on its matrix: brms answers such newdata
#' with those rows' pointwise values (brms 2.23.0: 0 difference from the
#' fitted columns on a model without autocorrelation,
#' dev/sampfront-brms-probe.R), and here they are those columns.
#'
#' The rows are placed by their row names, which `fit$data[1:10, ]` and
#' a subset of the data keep and which the model frame keeps from the
#' data, and every variable is compared with its fitted value
#' (`draws_newdata_matches()`). Where the names do not place them (a
#' tibble has none, and dplyr's verbs number the rows anew), each row is
#' placed on a fitted row that holds the same value of every variable
#' the model reads. On the models this serves, two such rows have the
#' same column: the refused ones are those where a column reads more than
#' its own row. A row that equals no fitted row is refused, by its
#' position. Refused, with the reason, where a column of the matrix is
#' not a function of its own row alone, so that brms's answer on the
#' subset is not the fitted column: an autocorrelation term, whose
#' density brms takes over newdata's own neighbors (0.46 from the fitted
#' columns on the rows with `t >= 3` of an `ar()` model, the same probe),
#' a `me()` or `mi()` term, whose latent value per row brms does not
#' have for newdata, a family whose column is a group, and responses
#' fitted on different rows under `subset()`.
#'
#' @return The row positions in the fitted frame, or one string: why
#'   they cannot be found.
#' @noRd
draws_newdata_rows <- function(x, newdata) {
  fit <- draws_base_fit(x)
  mf <- fit[["data"]]
  if (!is.data.frame(newdata) || !nrow(newdata) || !is.data.frame(mf)) {
    return("it is not a data frame of rows")
  }
  why <- draws_subset_blocker(fit)
  if (!is.null(why)) return(why)
  rn <- rownames(newdata)
  rows <- match(rn, rownames(mf))
  # a repeated row, x$data[c(3, 3), ], is named "3.1" by make.unique()
  miss <- is.na(rows)
  rows[miss] <- match(sub("[.][0-9]+$", "", rn[miss]), rownames(mf))
  if (!anyNA(rows) && draws_newdata_matches(fit, newdata, rows)) {
    return(rows)
  }
  pairs <- draws_newdata_cols(fit, newdata)
  if (!length(pairs)) {
    return(paste0("it does not hold the variable ",
                  attr(pairs, "missing"), ", which the model reads"))
  }
  key <- function(side) {
    do.call(paste, c(lapply(pairs, function(p) draws_row_key(p[[side]])),
                     sep = "\r"))
  }
  rows <- match(key("new"), key("ref"))
  if (anyNA(rows)) {
    bad <- which(is.na(rows))
    return(paste0(if (length(bad) > 1L) "its rows " else "its row ",
                  paste(utils::head(bad, 3L), collapse = ", "),
                  if (length(bad) > 3L) ", ...",
                  if (length(bad) > 1L) " equal" else " equals",
                  " no fitted row in every variable the model reads"))
  }
  v <- draws_newdata_matches(fit, newdata, rows, which = TRUE)
  if (!is.na(v)) {
    return(paste0("its column ", v, " is not of the type the model was ",
                  "fitted on"))
  }
  rows
}

#' Why a subset of the fitted rows cannot be read off the fitted
#' `log_lik()` columns of this model, naming the term; `NULL` when it
#' can. See `draws_newdata_rows()`.
#'
#' @noRd
draws_subset_blocker <- function(fit) {
  fr <- fit$frame
  ac <- unique(unlist(lapply(fr[["autocor"]] %||% list(), `[[`, "label")))
  if (length(ac)) {
    return(paste0("the model has the autocorrelation term ", ac[1L],
                  ", and brms then takes a row's density over the rows of ",
                  "newdata around it, which a subset changes"))
  }
  me <- unique(unlist(lapply(fr[["linpreds"]], function(lp) {
    # as written, me(x, sdx), and not the column label mexsdx
    vapply(lp[["me"]] %||% list(), function(mt) {
      mt[["written"]] %||% mt[["label"]] %||% ""
    }, "")
  })))
  if (length(me)) {
    return(paste0("the model has the term ", me[1L], ", whose latent value ",
                  "per row brms does not carry to newdata"))
  }
  mi <- names(fr[["mi_map"]] %||% list())
  if (length(mi)) {
    return(paste0("the model imputes ", mi[1L], " with mi(), a latent value ",
                  "per row that brms does not carry to newdata"))
  }
  if (length(fr[["subset_rows"]])) {
    return("its responses are fitted on different rows under subset()")
  }
  for (r in fit$spec$responses) {
    st <- r$family[["structure"]]
    # draws_row_loglik() takes a declared group over a declared row
    if (is.null(st[["loglik"]]) || (!is.null(st[["loglik_row"]]) &&
                                      is.null(st[["loglik_group"]]))) {
      next
    }
    return(paste0("the '", r$family[["family"]], "' family's likelihood ",
                  "has no column per row: its unit is ",
                  st[["unit"]] %||% "a group"))
  }
  NULL
}

#' The sentence a leave-one-out refusal of `newdata` ends with.
#'
#' @noRd
draws_fitted_rows_note <- paste0(
  " Newdata that holds exactly the rows the model was fitted on (x$data) ",
  "is accepted, and gives the answer without newdata. log_lik(), loo(), ",
  "waic(), psis(), loo_model_weights(), the loo_*() functions and the ",
  "loo_* types of pp_check() also take rows that are fitted rows with ",
  "their fitted values, such as x$data[1:10, ] or a tibble of them, and ",
  "give those rows' answers.")

#' The sentence that says why `newdata` is not a subset of the fitted
#' rows, from `draws_newdata_rows()`; `NULL` without a reason.
#'
#' @noRd
draws_subset_note <- function(why) {
  if (!is.character(why)) return(NULL)
  paste0(" This newdata is not taken as a subset of the fitted rows: ", why,
         ".")
}

#' The refusal the methods that carry brms's `newdata` and
#' `re_formula` slots without supporting them share.
#'
#' They carry the slots so that a positional brms call asks the same
#' question it asks in brms; they refuse the values so that it does not
#' get a different question's answer instead.
#'
#' @noRd
draws_refuse_newdata <- function(newdata, re_formula, re.form, what,
                                 ...) {
  if (!is.null(newdata)) {
    frm_stop(what, " does not take newdata. ", ..., call. = FALSE)
  }
  # core's marker class, read directly: `is_arg_unset()` is internal to
  # frmtmb while `arg_unset()` is the exported half of the pair.
  #
  # `re_formula = NULL` is NOT refused. It is brms's own default and it
  # means "condition on the group-level values", which is what these
  # methods already do, so refusing it would refuse the no-op a
  # positional brms call spells out. Only a value that asks for
  # something else is refused.
  asks <- function(v) {
    !inherits(v, "frmtmb_arg_unset") && !is.null(v)
  }
  if (asks(re_formula) || asks(re.form)) {
    frm_stop(what, " does not take re_formula. ", ..., call. = FALSE)
  }
  invisible(NULL)
}

# ---- refusals and renamed spellings ----------------------------------

#' Methods a ported brms script may call that frmtmb does not have
#'
#' These `brmsfit` methods either describe machinery frmtmb does not use
#' (Stan code and Stan data) or are brms spellings that have been
#' renamed. They are defined so that a ported script gets the reason and
#' the replacement rather than "could not find function", which is what
#' the vignette-port audit measured most of its post-processing failures
#' as.
#'
#' @param object,x,... Ignored; these functions always stop.
#' @return These functions never return; they signal an error.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(40))
#'   dd$y <- rnorm(40, 1 + 0.5 * dd$x, 1)
#'   fit <- frm(bf(y ~ x), family = gaussian(), data = dd)
#'   ds <- frm_sample(fit, chains = 1, iter = 400, refresh = 0)
#'   # each refusal names its reason and the replacement
#'   try(stancode(ds))
#'   try(standata(ds))
#' }
#' }
#' @name frmtmb-draws-refusals
NULL

#' @rdname frmtmb-draws-refusals
#' @exportS3Method brms::stancode
#' @export
stancode.frmtmb_draws <- function(object, ...) {
  frm_stop("stancode() has no meaning for frmtmb: there is no Stan ",
           "program. The model is an R closure built by build_objective() ",
           "from the assembled frame and differentiated by RTMB, and the ",
           "closure IS the source: print `ds$fit$obj$fn` for the ",
           "evaluator and `ds$fit$frame` for everything baked into it",
           call. = FALSE)
}

#' @rdname frmtmb-draws-refusals
#' @exportS3Method brms::standata
#' @export
standata.frmtmb_draws <- function(object, ...) {
  frm_stop("standata() has no meaning for frmtmb: nothing is exported to a ",
           "Stan data list. The assembled frame `ds$fit$frame` holds the ",
           "same content (the response, the design matrices, the sparse Z, ",
           "the addition terms), and model.matrix(), getME() and ",
           "model.frame() read the pieces of it individually",
           call. = FALSE)
}

#' @rdname frmtmb-draws-refusals
#' @exportS3Method brms::expose_functions
#' @export
expose_functions.frmtmb_draws <- function(x, ...) {
  frm_stop("expose_functions() has nothing to expose: brms compiles Stan ",
           "functions and this makes them callable from R, while a frmtmb ",
           "custom family is already plain R: the lpdf you passed to ",
           "custom_family() is an R function you can call directly",
           call. = FALSE)
}


#' Trace and histogram plots of draws
#'
#' brms's `plot()` of a fit: for each selected parameter a histogram and
#' a trace of its draws, `nvariables` parameters to a page, drawn with
#' `bayesplot::mcmc_combo()`. The arguments are brms's, in brms's order
#' and with brms's defaults. Without `pars` or `variable` the parameters
#' are the model's outer parameters (no group-level coefficients), as
#' brms leaves out its `r_` draws.
#'
#' @param x A `frmtmb_draws` from [frm_sample()].
#' @param pars,variable,regex,fixed Which parameters, by brms's rule:
#'   `variable` is exact names unless `regex = TRUE`; `pars` is a
#'   regular expression unless `fixed = TRUE`, and wins when both are
#'   given.
#' @param combo The two bayesplot panel types, as in brms.
#' @param nvariables Parameters per page.
#' @param N brms's deprecated alias of `nvariables`, with brms's warning.
#' @param bins Histogram bins.
#' @param theme A ggplot2 theme for the panels.
#' @param plot If `FALSE`, return the pages without drawing them.
#' @param ask Whether to ask before each page after the first.
#' @param newpage Whether the first page starts a new page.
#' @param ... Passed to `bayesplot::mcmc_combo()`.
#' @return The pages, a list of bayesplot grids, invisibly.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     requireNamespace("bayesplot", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(40))
#'   dd$y <- rnorm(40, 1 + 0.5 * dd$x, 1)
#'   ds <- frm_sample(bf(y ~ x), family = gaussian(), data = dd,
#'                    chains = 1, iter = 400, refresh = 0)
#'   plot(ds, variable = "^b_", regex = TRUE, ask = FALSE)
#' }
#' }
#' @export
plot.frmtmb_draws <- function(x, pars = NA, combo = c("hist", "trace"),
                              nvariables = 5, N = NULL, variable = NULL,
                              regex = FALSE, fixed = FALSE, bins = 30,
                              theme = NULL, plot = TRUE, ask = TRUE,
                              newpage = TRUE, ...) {
  if (!is.null(N)) {
    # brms's use_alias(): the alias is honored, with this warning
    frm_warning("Argument 'N' is deprecated. Please use argument ",
                "'nvariables' instead.", call. = FALSE)
    nvariables <- N
  }
  if (!is.numeric(nvariables) || length(nvariables) != 1L ||
        !is.finite(nvariables) || nvariables < 1 ||
        nvariables != round(nvariables)) {
    # brms's words
    frm_stop("Argument 'nvariables' must be a positive integer.",
             call. = FALSE)
  }
  check_flag(plot, "plot")
  check_flag(ask, "ask")
  check_flag(newpage, "newpage")
  sel <- draws_select_variables(x, pars, variable, regex, fixed, "plot()")
  keep <- sel %||% draws_outer_cols(x)
  if (!length(keep)) {
    # brms's words
    frm_stop("No valid variables selected.", call. = FALSE)
  }
  bp <- draws_bayesplot_ns("plot()")
  a <- draws_raw_array(x)[, , keep, drop = FALSE]
  if (plot) {
    default_ask <- grDevices::devAskNewPage()
    on.exit(grDevices::devAskNewPage(default_ask), add = TRUE)
    grDevices::devAskNewPage(ask = FALSE)
  }
  n_pages <- ceiling(length(keep) / nvariables)
  pages <- vector("list", n_pages)
  for (i in seq_len(n_pages)) {
    sub <- ((i - 1) * nvariables + 1):min(i * nvariables, length(keep))
    pages[[i]] <- bp$mcmc_combo(a[, , sub, drop = FALSE], combo = combo,
                                bins = bins, gg_theme = theme, ...)
    if (plot) {
      plot(pages[[i]], newpage = newpage || i > 1)
      if (i == 1) grDevices::devAskNewPage(ask = ask)
    }
  }
  invisible(pages)
}

#' Sample a model again with changed sampling arguments
#'
#' brms's `update()` of a fitted model, for the arguments that change
#' how the model is sampled and not the model itself: `sample_prior`,
#' `prior`, and the sampler's options (`chains`, `iter`, `seed`,
#' `control`, ...). It calls [frm_sample()] again on the same model with
#' the arguments of the first call, the ones given here replacing them. A
#' new `prior` merges as in brms: it takes the slots it names, and the first
#' call's other specifications stay.
#' brms's `update(fit, sample_prior = "yes")` is the common use: it adds
#' prior draws to a model sampled without them, for
#' [prior_draws()] and the evidence ratios of [frmtmb::hypothesis()].
#'
#' A new formula or new data changes the model, which the draws do not
#' carry in a form that can be revised: `update()` the fit with them and
#' call [frm_sample()] on the result.
#'
#' @param object A `frmtmb_draws` from [frm_sample()].
#' @param formula.,newdata brms's arguments for a new model; refused.
#' @param recompile brms's argument for a new Stan program; frmtmb
#'   compiles none, and anything but `NULL` is refused.
#' @param ... Arguments of [frm_sample()] to change.
#' @return A new `frmtmb_draws`.
#' @examples
#' \donttest{
#' if (requireNamespace("tmbstan", quietly = TRUE) &&
#'     requireNamespace("rstan", quietly = TRUE) &&
#'     !frmtmb.sample:::tmbstan_build_broken()) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(40))
#'   dd$y <- rnorm(40, 1 + 0.5 * dd$x, 1)
#'   ds <- frm_sample(bf(y ~ x), family = gaussian(), data = dd,
#'                    prior = set_prior("normal(0, 1)", class = "b"),
#'                    chains = 1, iter = 400, seed = 1, refresh = 0)
#'   ds2 <- update(ds, sample_prior = "yes")
#'   names(prior_draws(ds2))
#' }
#' }
#' @export
update.frmtmb_draws <- function(object, formula., newdata = NULL,
                                recompile = NULL, ...) {
  # an unnamed argument binds to formula.; only a formula is one
  if (!missing(formula.) &&
        !inherits(formula., c("formula", "brmsformula", "bform"))) {
    frm_stop("update(): the first unnamed argument is the new formula, ",
             "and this one is of class ", class(formula.)[1L], ". Name the ",
             "arguments of frm_sample() to change, as in update(x, ",
             "sample_prior = \"yes\")", call. = FALSE)
  }
  if (!missing(formula.) || !is.null(newdata)) {
    frm_stop("update() of draws samples the same model again; a new ",
             "formula or new data is a new model. update() the frmtmb fit ",
             "(draws$fit) with it and frm_sample() the result",
             call. = FALSE)
  }
  if (!is.null(recompile)) {
    frm_stop("update(recompile = ) has no meaning here: frmtmb compiles no ",
             "Stan program", call. = FALSE)
  }
  sa <- object$sample_args
  if (is.null(sa) || is.null(object$fit)) {
    frm_stop("update() samples again with the arguments frm_sample() was ",
             "called with, and these draws carry no record of them: they ",
             "were not made by frm_sample(). Call frm_sample() on the fit",
             call. = FALSE)
  }
  if (!is.null(object$nimp)) {
    frm_stop("update() of the draws of a frm_multiple() result would ",
             "sample only the first imputation; call frm_sample() on the ",
             "frm_multiple() result again", call. = FALSE)
  }
  dots <- list(...)
  nm <- names(dots) %||% rep("", length(dots))
  if (any(!nzchar(nm))) {
    frm_stop("update() of draws takes named arguments of frm_sample()",
             call. = FALSE)
  }
  model <- intersect(nm, c("fit", "data", "family", "data2", "start",
                           "fit_control", "na.action", "REML",
                           "drop_unused_levels",
                           ".diagnostic"))
  if (length(model)) {
    frm_stop("update(", paste0(model, " =", collapse = ", "), ") changes ",
             "the model, not how it is sampled. update() the frmtmb fit ",
             "(draws$fit) and frm_sample() the result", call. = FALSE)
  }
  args <- sa[setdiff(names(sa), c("own", "from_formula"))]
  args[nm] <- dots
  # brms keeps the first call's user rows and a new row takes its slot
  # (update.brmsfit(), lines 150 to 155); a prior with no rows keeps them
  if ("prior" %in% nm) {
    args["prior"] <- list(update_merge_prior(sa[["prior"]], dots[["prior"]]))
  }
  fit <- object$fit
  # the fit's own prior, which frm_sample() stacks under `prior =`, and
  # not the effective prior the draws record
  fit["prior"] <- sa[["own"]]
  # the formula route's default start, which the assembled model does
  # not otherwise know it needs
  if (isTRUE(sa[["from_formula"]]) && is.null(args[["init"]])) {
    args$init <- "random"
  }
  do.call(frm_sample, c(list(fit), args))
}

#' @rdname frmtmb-draws-refusals
#' @export
restructure <- function(x, ...) UseMethod("restructure")

#' @rdname frmtmb-draws-refusals
#' @exportS3Method brms::restructure
#' @export
restructure.frmtmb_draws <- function(x, ...) {
  frm_stop("restructure() is brms's upgrade path for objects saved by an ",
           "older brms; frmtmb has no such conversion. A draws object from ",
           "an older frmtmb is re-created by re-running frm_sample()",
           call. = FALSE)
}

# brms's deprecated draws accessors (item 2.6f).
#
# These three were refused as "the deprecated brms spelling". brms keeps
# all three LIVE, with a deprecation warning, and the user's rule of
# 2026-09-15 is that frmtmb.sample matches brms. A refusal is not a
# deprecation warning: a ported script stops at it. So each one now
# does what brms's does and warns the way brms's warns.

#' Deprecated brms draws accessors
#'
#' @description
#' `posterior_samples()`, `nsamples()` and `parnames()` are brms
#' spellings that brms itself deprecated and still answers. Each warns
#' and then does what brms's does, so a ported script runs.
#'
#' * `posterior_samples(x)` is `as.data.frame(x)`; `pars` is a regular
#'   expression unless `fixed = TRUE`, as in brms. The columns `pars`
#'   selects come in brms's order, which lists every population-level
#'   intercept first (`b_Intercept`, `b_sigma_Intercept`, then `b_x`);
#'   with no `pars` the columns are those of [variables()], in its
#'   order. A `pars` that matches nothing returns `NULL`, as in brms.
#' * `nsamples(x)` is [ndraws()]. `nsamples(x, incl_warmup = TRUE)`
#'   counts the iterations the sampler saved, warmup included, from the
#'   stanfit that `frm_sample()` keeps, as brms counts them.
#' * `parnames(x)` is [variables()]; the generic is frmtmb's
#'   ([frmtmb::parnames()]), which answers it on a fit too.
#'
#' Use `as_draws(x)` for a posterior draws object, `as.data.frame(x)`,
#' [ndraws()] and [variables()] in new code.
#'
#' @param x,object A `frmtmb_draws`.
#' @param pars Variable names. A regular expression unless
#'   `fixed = TRUE`; `NA` (the default) takes all of them.
#' @param fixed If `TRUE`, `pars` names variables exactly.
#' @param add_chain If `TRUE`, add the `chain` and `iter` columns brms
#'   adds.
#' @param subset Draw indices to keep.
#' @param as.matrix,as.array Return a matrix or a
#'   draws-by-chains-by-variables array instead of a data frame.
#' @param incl_warmup If `TRUE`, count the iterations the sampler saved,
#'   warmup included, as brms does. The draws themselves hold the
#'   post-warmup iterations only; the count is read from the stanfit's
#'   record, and draws with no stanfit behind them refuse it.
#' @param ... Refused: an argument the method does not have is an error
#'   naming it.
#' @return A data frame (or matrix, or array) of draws for
#'   `posterior_samples()`, one integer for `nsamples()`, and a
#'   character vector for `parnames()`.
#' @name frmtmb-draws-deprecated
NULL

#' @rdname frmtmb-draws-deprecated
#' @export
posterior_samples <- function(x, pars = NA, ...) {
  UseMethod("posterior_samples")
}

#' @rdname frmtmb-draws-deprecated
#' @exportS3Method brms::posterior_samples
#' @rawNamespace S3method(gratia::posterior_samples,frmtmb_draws)
#' @export
posterior_samples.frmtmb_draws <- function(x, pars = NA, fixed = FALSE,
                                           add_chain = FALSE, subset = NULL,
                                           as.matrix = FALSE,
                                           as.array = FALSE, ...) {
  frm_check_dots(...)
  check_flag(fixed, "fixed")
  check_flag(add_chain, "add_chain")
  check_flag(as.matrix, "as.matrix")
  check_flag(as.array, "as.array")
  # brms's generic gives this warning itself before it dispatches here,
  # and it is the generic a call reaches whenever brms is loaded
  # (R/generic-owners.R); a second one from here said it twice, and the
  # Ubuntu check of frmtmb.sample let the second escape a test
  if (!via_brms_generic("posterior_samples")) {
    frm_warning("Method 'posterior_samples' is deprecated. Please see ",
                "?as_draws for recommended alternatives.", call. = FALSE)
  }
  if (as.matrix && as.array) {
    frm_stop("posterior_samples(): 'as.matrix' and 'as.array' cannot both ",
             "be TRUE", call. = FALSE)
  }
  # `pars` here is a regular expression by default, which is brms's rule
  # and NOT the `variable` argument's: as.data.frame(pars = ) would warn
  # about a deprecated alias of its own and match exactly
  variable <- if (anyNA(pars)) NULL else ps_select(x, pars, fixed)
  if (!is.null(variable) && !length(variable)) {
    # brms returns NULL when `pars` matches nothing
    return(NULL)
  }
  out <- if (as.matrix) {
    as.matrix(x, variable = variable, draw = subset)
  } else if (as.array) {
    as.array(x, variable = variable, draw = subset)
  } else {
    as.data.frame(x, variable = variable, draw = subset)
  }
  if (add_chain && !as.array) {
    nc <- nchains(x)
    ni <- nrow(as.matrix(out)) %/% max(nc, 1L)
    out <- as.data.frame(out)
    out$chain <- factor(rep(seq_len(nc), each = ni))
    out$iter <- rep(seq_len(ni), nc)
  }
  out
}

#' Was the calling method dispatched by brms's generic `name`?
#'
#' brms's `posterior_samples()` and `parnames()` warn that the method is
#' deprecated and then call `UseMethod()`; the generic's frame is the
#' one just above the method's. frmtmb's and frmtmb.sample's own
#' generics and gratia's are a bare `UseMethod()`, and a direct call of
#' the method has no generic above it, so those warn from the method.
#' brms is never loaded to find out: the dispatcher is recognized by the
#' namespace it was defined in, which a captured generic keeps after
#' brms is unloaded. core's `parnames.frmtmb_fit()` asks the same
#' question of its own frame.
#'
#' @noRd
via_brms_generic <- function(name) {
  # sys.function(-2L): -1 would be the method, the caller of this one
  f <- tryCatch(sys.function(-2L), error = function(e) NULL)
  if (!is.function(f)) return(FALSE)
  env <- environment(f)
  isNamespace(env) && identical(unname(getNamespaceName(env)), "brms") &&
    identical(f, get0(name, envir = env, inherits = FALSE))
}

#' The variables `posterior_samples(pars = )` selects, in brms's order.
#'
#' brms's `extract_pars()`: each pattern keeps the variables it matches
#' in `variables()` order, and `fixed = TRUE` keeps the named ones in
#' the order given. brms's `variables()` lists the intercept of every
#' distributional parameter first (`b_Intercept`, `b_sigma_Intercept`,
#' an ordinal fit's `b_Intercept[k]`), then every other population
#' coefficient in the order of its predictor, a nonlinear parameter's
#' intercept staying with its own coefficients (`b_a_Intercept`,
#' `b_a_z`, `b_b_Intercept`), as measured on brms 2.23.0
#' (`dev/ceplot-p1-psorder-brms.R`). frmtmb's `variables()` lists each
#' predictor's coefficients together, so the `b_` columns are put in
#' brms's order before the patterns are matched. `variables()` itself
#' keeps its own order, so that `posterior_samples(x)` with no `pars`
#' still has the columns of `variables(x)`, as brms's does.
#'
#' @noRd
ps_select <- function(x, pars, fixed) {
  v <- variables(x)
  bi <- grep("^b_", v)
  if (length(bi) > 1L) {
    fit <- draws_base_fit(x)
    nlp <- unique(unlist(lapply(fit$spec$responses, `[[`, "nlpars")))
    resp <- names(fit$spec$responses)
    is_nl <- if (length(nlp)) {
      grepl(paste0("^b_((", paste(resp, collapse = "|"), ")_)?(",
                   paste(nlp, collapse = "|"), ")_"), v[bi])
    } else {
      rep(FALSE, length(bi))
    }
    front <- grepl("Intercept([[][0-9]+[]])?$", v[bi]) & !is_nl
    v[bi] <- c(v[bi][front], v[bi][!front])
  }
  draws_extract_pars(pars, v, fixed)
}

#' @rdname frmtmb-draws-deprecated
#' @export
nsamples <- function(object, ...) UseMethod("nsamples")

#' @rdname frmtmb-draws-deprecated
#' @exportS3Method rstantools::nsamples
#' @export
nsamples.frmtmb_draws <- function(object, subset = NULL,
                                  incl_warmup = FALSE, ...) {
  frm_check_dots(...)
  check_flag(incl_warmup, "incl_warmup")
  frm_warning("'nsamples.frmtmb_draws' is deprecated. Please use 'ndraws' ",
              "instead.", call. = FALSE)
  nt <- if (incl_warmup) nsamples_saved(object) else ndraws(object)
  if (length(subset)) {
    # brms's check, which reads the count the call asked for
    out <- length(subset)
    if (out > nt || max(subset) > nt) {
      frm_stop("Argument 'subset' is invalid.", call. = FALSE)
    }
    return(out)
  }
  nt
}

#' The iterations the sampler saved, warmup included, as brms counts
#' them for `nsamples(incl_warmup = TRUE)`: `n_save` per chain times the
#' chains, from the stanfit's own record. The draws matrix holds the
#' post-warmup iterations only, but `frm_sample()` keeps the stanfit,
#' whose record says how many iterations it saved. rstan saves the
#' warmup unless `save_warmup = FALSE`, and then `n_save` is the
#' post-warmup count, as it is in brms. Draws with no stanfit behind
#' them have no such record, and the call is refused rather than
#' answered with the post-warmup count under the other name.
#'
#' @noRd
nsamples_saved <- function(object) {
  sf <- object$stanfit
  sim <- if (inherits(sf, "stanfit")) sf@sim
  if (!length(sim) || is.null(sim$n_save) || is.null(sim$chains)) {
    frm_stop("nsamples(incl_warmup = TRUE) needs the sampler's record of ",
             "the iterations it saved, and these draws carry no stanfit ",
             "(they were not made by frm_sample(), or the stanfit was ",
             "removed). ndraws(x) counts the post-warmup draws they hold",
             call. = FALSE)
  }
  as.integer(sim$n_save[1L] * sim$chains)
}

#' @rdname frmtmb-draws-deprecated
#' @exportS3Method brms::parnames
#' @export
parnames.frmtmb_draws <- function(x, ...) {
  frm_check_dots(...)
  # brms's generic warns before it dispatches; which generic dispatched
  # is asked of the frame, since the `parnames` binding can name brms's
  # while frmtmb's own generic made the call
  if (!via_brms_generic("parnames")) {
    frm_warning("'parnames' is deprecated. Please use 'variables' instead.",
                call. = FALSE)
  }
  variables(x)
}


# ---- brms's summarizing post-processing methods ----------------------
#
# brms's fitted(), predict() and residuals() on a fit are summaries of
# posterior_epred(), posterior_predict() and predictive_error(). Without
# them `fitted(ds)` reached stats::fitted.default(), which reads
# `object$fitted.values` and returns NULL: a wrong answer with nothing
# said (defect S4 of dev/brmsport-findings.md).

#' Summaries of the posterior predictive quantities
#'
#' @description
#' brms's three summarizing methods, each a summary of the draws method
#' beside it:
#'
#' * `fitted()` summarizes [posterior_epred()] (or
#'   [posterior_linpred()] under `scale = "linear"`);
#' * `predict()` summarizes [posterior_predict()];
#' * `residuals()` summarizes [predictive_error()].
#'
#' `summary = FALSE` returns the draws themselves, which is what the
#' method it wraps returns.
#'
#' @param object A `frmtmb_draws` from `frm_sample()`.
#' @param newdata,re_formula,resp,dpar,nlpar,ndraws,draw_ids Passed to
#'   the draws method, where they are documented.
#' @param scale `"response"` for the expected response, `"linear"` for
#'   the linear predictor.
#' @param transform Applied to the draws before they are summarized.
#' @param negative_rt,ntrys,cores,sort brms's remaining arguments,
#'   carried so that a positional brms call asks the same question; each
#'   is passed on or refused by the method it belongs to.
#' @param type For `residuals()`, `"ordinary"` (brms's name for the raw
#'   error) or `"pearson"`.
#' @param method For `residuals()`, which predictive distribution the
#'   error is taken against.
#' @param summary If `FALSE`, the draws instead of their summary.
#' @param robust If `TRUE`, the median and MAD instead of the mean and
#'   standard deviation.
#' @param probs Probabilities of the quantile columns.
#' @param output,q,p,lower.tail,log.p,log For `predict()`, the quantity
#'   to summarize, as [posterior_predict()] takes them: `output` in
#'   brms's position, and the rest by name only. brms's `predict()`
#'   cannot pass `p`, which its `probs` matches partially, so its
#'   `output = "quantile"` always stops; here `p` reaches it.
#'   A quantity other than `"random"` is summarized as numbers, also
#'   for a category response.
#' @param ... Passed to the draws method, which is where brms's
#'   `point_estimate` and `ndraws_point_estimate` are answered.
#' @return With `summary = TRUE` an observations-by-four matrix, or an
#'   observations-by-four-by-K array for a category distribution. With
#'   `summary = FALSE` the draws.
#' @name frmtmb-draws-summaries
NULL

#' @rdname frmtmb-draws-summaries
#' @export
fitted.frmtmb_draws <- function(object, newdata = NULL,
                                re_formula = arg_unset(),
                                scale = c("response", "linear"),
                                resp = NULL, dpar = NULL, nlpar = NULL,
                                ndraws = NULL, draw_ids = NULL,
                                sort = FALSE, summary = TRUE,
                                robust = FALSE, probs = c(0.025, 0.975),
                                ...) {
  resp <- draws_resp_read(object, resp)
  scale <- frm_match_arg(scale)
  draws_refuse_sort(sort, "fitted()")
  # checked here as well as in posterior_epred(), so a refusal names the
  # function the caller called
  draws_refuse_new_levels(object, newdata, list(...), "fitted()",
                          re_formula)
  out <- draws_as_caller("fitted()", if (identical(scale, "response")) {
    posterior_epred(object, newdata = newdata, re_formula = re_formula,
                    resp = resp, dpar = dpar, nlpar = nlpar,
                    ndraws = ndraws, draw_ids = draw_ids, ...)
  } else {
    posterior_linpred(object, newdata = newdata, re_formula = re_formula,
                      resp = resp, dpar = dpar, nlpar = nlpar,
                      ndraws = ndraws, draw_ids = draw_ids, ...)
  })
  s <- draws_summarize_or_not(out, summary, probs, robust)
  # brms names a linear-scale summary's layers over thresholds and categories
  # eta1, eta2, ..., and leaves its draws and a mixture's unnamed
  rs <- object$fit$spec$responses[[if (length(resp) == 1L) resp else 1L]]
  if (summary && identical(scale, "linear") && length(dim(s)) == 3L &&
      is.null(dimnames(s)[[3L]]) && !is.null(rs) &&
      isTRUE(rs$family[["type"]] %in% c("ordinal", "categorical"))) {
    dimnames(s)[[3L]] <- paste0("eta", seq_len(dim(s)[3L]))
  }
  if (summary && identical(scale, "linear") && length(dim(s)) == 3L &&
      length(object$fit$spec$responses) > 1L) {
    # and a multivariate summary's thresholds eta1, eta2, ..., where its
    # draws say <resp>1, <resp>2, ... (dev/predread-sample-cells.R)
    dn <- dimnames(s)[[3L]]
    lay <- !dn %in% brms_stan_name(names(object$fit$spec$responses))
    dn[lay] <- sub("^.*?([0-9]+)$", "eta\\1", dn[lay], perl = TRUE)
    dimnames(s)[[3L]] <- dn
  }
  s
}

#' @rdname frmtmb-draws-summaries
#' @export
predict.frmtmb_draws <- function(object, newdata = NULL,
                                 re_formula = arg_unset(),
                                 transform = NULL, resp = NULL,
                                 negative_rt = FALSE, ndraws = NULL,
                                 draw_ids = NULL, sort = FALSE,
                                 ntrys = NULL, cores = NULL,
                                 summary = TRUE, robust = FALSE,
                                 probs = c(0.025, 0.975), output = "random",
                                 ..., q = NULL, p = NULL, lower.tail = TRUE,
                                 log.p = FALSE, log = FALSE) {
  resp <- draws_resp_read(object, resp)
  draws_refuse_sort(sort, "predict()")
  draws_refuse_ntrys_cores(ntrys, cores, "predict()")
  draws_refuse_new_levels(object, newdata, list(...), "predict()",
                          re_formula)
  check_flag(summary, "summary")
  spec <- pp_output_spec(output, q, p, lower.tail, log.p, log, "predict()")
  fit <- draws_base_fit(object)
  if (!identical(spec$output, "random")) {
    # a quantity per draw rather than a predicted response: summarized as
    # numbers, where brms's posterior_table() of an ordinal response
    # would count how often each probability equals a category code
    out <- draws_as_caller("predict()", posterior_predict(
      object, newdata = newdata, re_formula = re_formula,
      transform = transform, resp = resp, negative_rt = negative_rt,
      ndraws = ndraws, draw_ids = draw_ids, output = spec$output,
      q = q, p = p, lower.tail = lower.tail, log.p = log.p, log = log,
      ...))
    return(draws_summarize_or_not(out, summary, probs, robust))
  }
  if (summary && draws_resp_stacks(fit, resp)) {
    # a category's summary is a table of category proportions (below),
    # which has no place beside another response's mean and quantiles.
    # Summarizing its codes as numbers instead made predict(ds)[, , "o"]
    # differ from predict(ds, resp = "o") with nothing said; brms stops
    # here too
    want <- draws_resp_set(fit, resp)
    cv <- vapply(want, function(r) {
      fam_is_category_valued(fit$spec$responses[[r]]$family)
    }, NA)
    if (any(cv)) {
      frm_stop("predict() summarizes a category response as the share of ",
               "each category, and on a multivariate model that table ",
               "cannot stand beside the other responses' summaries. ",
               "Response '", want[cv][1L], "' is a category: call ",
               "predict() with resp = for it alone, or use summary = ",
               "FALSE for the draws", call. = FALSE)
    }
  }
  out <- draws_as_caller("predict()", posterior_predict(
    object, newdata = newdata, re_formula = re_formula,
    transform = transform, resp = resp, negative_rt = negative_rt,
    ndraws = ndraws, draw_ids = draw_ids, ...))
  if (!summary) return(out)
  # brms's multivariate layout summarizes each response's layer, as
  # fitted() does
  if (draws_resp_stacks(fit, resp)) {
    return(draws_summarize_or_not(out, summary, probs, robust))
  }
  # a category-valued response has no mean to summarize, so brms reports
  # the simulated proportion of each category, the same shape the fit
  # method returns
  rspec <- fit$spec$responses[[draws_resp_set(fit, resp)]]
  if (fam_is_category_valued(rspec$family)) {
    return(predict_category_props(fit, rspec, out))
  }
  draws_summarize_or_not(out, summary, probs, robust)
}

#' @rdname frmtmb-draws-summaries
#' @export
residuals.frmtmb_draws <- function(object, newdata = NULL,
                                   re_formula = arg_unset(),
                                   method = "posterior_predict",
                                   type = c("ordinary", "pearson"),
                                   resp = NULL, ndraws = NULL,
                                   draw_ids = NULL, sort = FALSE,
                                   summary = TRUE, robust = FALSE,
                                   probs = c(0.025, 0.975), ...) {
  resp <- draws_resp_read(object, resp)
  type <- frm_match_arg(type)
  draws_refuse_sort(sort, "residuals()")
  draws_refuse_new_levels(object, newdata, list(...), "residuals()",
                          re_formula)
  out <- draws_as_caller("residuals()", predictive_error(
    object, newdata = newdata, re_formula = re_formula, method = method,
    resp = resp, ndraws = ndraws, draw_ids = draw_ids, ...))
  if (identical(type, "pearson")) {
    # brms divides the error draws by the predictive standard deviation
    # of the same draws, which is what makes it a Pearson residual
    pp <- draws_as_caller("residuals()", posterior_predict(
      object, newdata = newdata, re_formula = re_formula, resp = resp,
      ndraws = ndraws, draw_ids = draw_ids, ...))
    # per observation, and per response in brms's multivariate layout
    mar <- seq_along(dim(pp))[-1L]
    sdv <- apply(pp, mar, stats::sd)
    out <- sweep(out, mar, sdv, "/")
  }
  draws_summarize_or_not(out, summary, probs, robust)
}

#' brms's `ntrys` and `cores`, carried so that a positional brms call
#' lands where brms lands it and refused with the reason.
#'
#' @noRd
draws_refuse_ntrys_cores <- function(ntrys, cores, what) {
  if (!is.null(ntrys)) {
    frm_stop(what, " cannot honor `ntrys` yet: the rejection limit of a ",
             "trunc()ed draw is the family simulator's own", call. = FALSE)
  }
  if (!is.null(cores)) {
    frm_stop(what, " cannot honor `cores`: the draws are replayed in one ",
             "process. Lower `ndraws` if a call is too slow", call. = FALSE)
  }
  invisible(NULL)
}

#' @noRd
draws_refuse_sort <- function(sort, what) {
  check_flag(sort, "sort")
  if (sort) {
    frm_stop(what, " cannot honor sort = TRUE: rows come back in the order ",
             "of the data, always", call. = FALSE)
  }
  invisible(NULL)
}

#' @noRd
draws_summarize_or_not <- function(out, summary, probs, robust) {
  check_flag(summary, "summary")
  check_flag(robust, "robust")
  if (!summary) return(out)
  posterior_summary(out, probs = probs, robust = robust)
}

# The spellings draws_refuse_new_levels() reads from the dots, so a
# method that refuses unknown dots names lets these through to it.
draws_new_level_args <- c("allow_new_levels", "allow.new.levels",
                          "sample_new_levels")

#' Refuse an unseen grouping level on draws, with a message that is true,
#' and ONLY when the call asks for one.
#'
#' brms answers `allow_new_levels = TRUE` on draws by drawing a new
#' level's effect per posterior draw (`sample_new_levels = "gaussian"`)
#' or by resampling the draws of the levels it saw (the default,
#' `"uncertainty"`); neither is built for `frmtmb_draws`. Before this the
#' argument vanished into `...` and the design builder refused an unseen
#' level with "Use allow_new_levels = TRUE", which the caller had just
#' done.
#'
#' A refusal on the argument's mere PRESENCE is too wide:
#' `allow_new_levels = FALSE` is brms's default, and `TRUE` with no
#' `newdata`, or with only levels the fit saw, changes nothing in brms
#' either. Those answer, as they did before. What is refused is a
#' `newdata` that holds a level the fit did not see, among the terms
#' `re_formula` keeps, WITH OR WITHOUT the flag. Without it, core's own
#' refusal would reach the caller, and its remedy, "Use
#' allow_new_levels = TRUE", is the argument refused here: following it
#' led from one refusal to another. `sample_new_levels` alone is the
#' same call as no flag.
#'
#' Under the flag a `me(gr = )` level the fit did not see is not refused:
#' each draw takes its latent value from `normal(x, sdx)`, as a row of an
#' ungrouped `me()` term has it. The returned draws carry that mark, and
#' a method that predicts reads them. Through frmtmb.sample 0.26.0 this
#' was refused where `fitted()` and brms answered: 8.051 and 7.979 at one
#' row, seed 7511.
#'
#' @noRd
draws_refuse_new_levels <- function(object, newdata, dots, fn,
                                    re_formula = NULL) {
  if (is.null(newdata)) return(invisible(object))
  # a wrapper hands its argument on unresolved, and lme4's spelling on
  # in the dots
  re_formula <- re_form_arg(
    re_formula, if ("re.form" %in% names(dots)) dots[["re.form"]] else
      arg_unset(), fn)
  anl <- isTRUE(dots[["allow_new_levels"]] %||% dots[["allow.new.levels"]])
  # a me(gr = ) level the fit did not see is a latent value each draw takes
  # from normal(x, sdx), as brms does; a group-level effect's stays refused
  if (anl) object$fit[["me_new_levels"]] <- TRUE
  what <- draws_unseen_level(draws_base_fit(object), newdata, re_formula,
                             anl)
  if (is.null(what)) return(invisible(object))
  frm_stop(fn, " on draws cannot predict a grouping level the fit did not ",
           "see", if (nzchar(what)) paste0(" (", what, ")"), ". brms draws ",
           "that level's effect from each posterior draw or resamples the ",
           "levels it saw, and neither is implemented for frmtmb_draws ",
           "yet, so allow_new_levels = TRUE is refused here as well. ",
           "predict(fit, allow_new_levels = TRUE) on the maximum-likelihood ",
           "fit draws it, and re_formula = NA predicts at the population ",
           "level", call. = FALSE)
}

#' Whether `newdata` holds a grouping level the fit did not see among
#' the terms `re_formula` keeps: `NULL` when it does not, otherwise the
#' levels core named, or `""` when only the flagged build tells. A rows
#' failure for some other reason is left to the call itself to report.
#'
#' @noRd
draws_unseen_level <- function(fit, newdata, re_formula, anl) {
  known <- tryCatch({
    frm_linpred(fit, newdata = newdata, re_formula = re_formula)
    TRUE
  }, frmtmb_new_levels = function(e) {
    list(what = e[["what"]] %||% "")
  }, error = function(e) FALSE)
  if (isTRUE(known)) return(NULL)
  if (is.list(known)) return(known[["what"]])
  # core classes its every new-level refusal, including a newdata with
  # no grouping column; a term from elsewhere may refuse unclassed, and
  # under the flag the flagged build says whether that is what failed
  if (!anl) return(NULL)
  built <- tryCatch({
    frm_linpred(fit, newdata = newdata, re_formula = re_formula,
                allow_new_levels = TRUE)
    TRUE
  }, error = function(e) FALSE)
  if (built) "" else NULL
}

# The model frame the draws were taken on, the fit's. stats' default
# rebuilt one from formula() and its environment, which holds none of
# the data, and stopped at "object 'count' not found" on brms's ported
# row brmsfit-methods:120, bayes_R2(fit2, newdata = model.frame(fit2)).
#' @export
model.frame.frmtmb_draws <- function(formula, ...) {
  stats::model.frame(draws_base_fit(formula), ...)
}

#' Whether the draws combine the chains of several imputations
#' (`frm_sample()` of a `frm_multiple()` result), brms's
#' `is.brmsfit_multiple()`.
#'
#' @noRd
draws_multiple <- function(x) {
  n <- x[["nimp"]]
  is.numeric(n) && length(n) == 1L && n > 1
}

#' brms 2.23.0's warning on `transform =`, which its
#' `posterior_predict()` gives (deprecated as of brms 2.12.3), and
#' which `conditional_effects(method = "predict")` reaches through it.
#'
#' @noRd
warn_transform_deprecated <- function() {
  frm_warning("Argument 'transform' is deprecated and will be removed ",
              "in the future.", call. = FALSE)
}
