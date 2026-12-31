# Conditional-effects displays, diagnostic plot method, pp_check.

#' Addition-term values for the conditional-effects grid, evaluated on
#' the grid rows. A variable the caller does not pin in `conditions` is
#' held where the grid holds it, at its mean, as brms's
#' `prepare_conditions()` holds every variable of its `allvars`: a
#' `trunc(lb = lo)` bound at `mean(lo)`, an `se(s)` at `mean(s)`, and an
#' expression bound such as `min(y) - 1` at its value on the grid, where
#' `y` is the response's mean, so `mean(y) - 1`.
#' `trials()` variables are held at 1 before
#' this, as in brms. Literal bounds apply as written. A registered term
#' and `thres(gr = )` are coded as `aterms_for_newdata()` codes them
#' (`aterm_coerce()`). A term that cannot be evaluated on the grid is
#' refused, as `aterms_for_newdata()` refuses it, when a draw or a mean
#' reads it: every term but a `thres()` count, which lives on the family.
#'
#' @noRd
ce_aterms <- function(rspec, nd, n) {
  skip <- c("cens", "cens_y2", "se_sigma", "mi", "mi_sd", "weights",
            row_aterms)
  # thres(gr = ) picks the thresholds a row is drawn from, so a grid row
  # without its group has no draw. A vint()/vreal() payload or a
  # registered term is data a custom family reads; through 0.81.0 it
  # was dropped here without a word, and ce_sim_one(), the seam
  # frmtmb.sample's method = "predict" draws through, drew 100 NA
  # responses on a 100-row grid.
  # rate() scales the mean, as aterms_for_newdata() says.
  strict <- c("trials", "se", "trunc_lb", "trunc_ub", "thres_gr", "rate")
  av <- list()
  for (nm in setdiff(names(rspec$aterms), skip)) {
    ex <- rspec$aterms[[nm]]
    # coded as the frame coded it, so a dec() factor held at its first
    # level is the boundary the fit read that level as
    v <- tryCatch(aterm_coerce(nm, eval(ex, nd, rspec$formula_env), rspec),
                  error = function(e) NULL)
    v <- aterm_scalar(ex, v, nd)
    if (!is.null(v) && !length(v) %in% c(1L, n)) v <- NULL
    # the fitted rows' values, whose length matches the grid's only by
    # coincidence (resolution = 120 on a 120-row fit)
    rowless <- !is.null(v) && aterm_rowless(ex, v, nd)
    if (rowless) v <- NULL
    if (is.null(v) && (nm %in% strict || is_custom_data_aterm(nm))) {
      frm_stop("conditional_effects() could not evaluate ",
               aterm_label(nm, ex), " on the effect grid",
               if (rowless) {
                 paste0(": it reads no column of the data, so its values ",
                        "are not the grid's rows. Write it as a column of ",
                        "the data")
               },
               call. = FALSE)
    }
    if (!is.null(v)) av[[nm]] <- v
  }
  if (!is.null(rspec$aterms[["se_sigma"]]))
    av[["se_sigma"]] <- rspec$aterms[["se_sigma"]]
  av
}

#' The `trials()` variables a grid holds at 1 unless the user pins
#' them. A grid row is ONE artificial observation, so brms sets the
#' number of trials to 1 and says so; the mean number of trials is
#' rarely a whole number, and an expected count over 7.4 trials is not
#' a quantity anybody asked for.
#'
#' @noRd
ce_trial_vars <- function(rspec, base) {
  ex <- rspec$aterms[["trials"]]
  if (is.null(ex)) return(character(0))
  intersect(all.vars(ex), names(base))
}

#' The numeric variables of the addition terms that take whole values:
#' `thres()`, `vint()` and every registered term (frmtmb.eam's `dec()`
#' is a 0/1 boundary). brms's `get_int_vars()` names trials, thres and
#' vint; a registered term is here because frmtmb's families read it as
#' data, where brms's wiener does not read `dec` in a prediction at all.
#'
#' @noRd
ce_int_vars <- function(rspec, base) {
  nms <- names(rspec$aterms)
  int <- nms %in% c("thres", "thres_gr") | grepl("^vint[0-9]+$", nms) |
    vapply(nms, function(nm) !is.null(registered_aterm_of(nm)), NA)
  vars <- unique(unlist(lapply(rspec$aterms[int], all.vars)))
  vars <- intersect(vars, names(base))
  vars[vapply(base[vars], function(x) is.numeric(x) && !is.matrix(x), NA)]
}

#' Reference value a predictor is held at when it is not varied.
#'
#' Missing values are dropped rather than propagated: an `mi()` fit
#' models a predictor that HAS gaps, and a reference value of `NA` is a
#' grid of nothing. The complete cases are what it summarizes.
#'
#' `step` marks a numeric `mo()` variable, which the model defines at
#' whole values only: brms holds it at `round(median())` (its
#' prepare_conditions() with `int_vars`), where a mean is no category.
#'
#' @noRd
ce_ref_value <- function(col, step = FALSE) {
  if (!is.null(attr(col, "ce_codes"))) {
    # a mean, or a median between two values, is no level of factor(v)
    return(stats::quantile(as.numeric(col), 0.5, na.rm = TRUE, type = 1L,
                           names = FALSE))
  }
  if (step && is.numeric(col) && !is.matrix(col)) {
    return(round(stats::median(col, na.rm = TRUE)))
  }
  if (is.matrix(col)) {
    matrix(colMeans(col, na.rm = TRUE), 1, ncol(col))
  } else if (is.factor(col)) {
    factor(levels(col)[1L], levels = levels(col))
  } else if (is.numeric(col)) {
    mean(col, na.rm = TRUE)
  } else if (is.logical(col)) {
    FALSE
  } else {
    sort(unique(col))[1L]
  }
}

#' Grid of values for the varied (first) predictor.
#'
#' `int_cond` is the user's `int_conditions` entry for this variable and
#' replaces the grid outright. `stepwise` marks a variable the model
#' only defines at whole steps - a monotonic `mo()` predictor, whose
#' simplex assigns one increment per LEVEL and nothing in between - and
#' takes brms's rule for it, one grid point per step over the observed
#' range.
#'
#' @noRd
ce_grid_values <- function(col, resolution, nm = "the predictor",
                           int_cond = NULL, stepwise = FALSE,
                           step_range = NULL) {
  if (!is.null(int_cond)) return(ce_int_cond(int_cond, col))
  if (!is.null(attr(col, "ce_codes"))) return(attr(col, "ce_codes"))
  if (is.factor(col)) {
    factor(levels(col), levels = levels(col))
  } else if (is.numeric(col)) {
    if (!any(is.finite(col))) {
      frm_stop("Variable '", nm, "' has no finite values to build an effect ",
               "grid from", call. = FALSE)
    }
    lo <- min(col, na.rm = TRUE)
    hi <- max(col, na.rm = TRUE)
    if (stepwise && length(step_range) == 2L) {
      # the categories the fitted term codes, which in a subset()
      # response are not the range of every row of the data
      seq(step_range[1L], step_range[2L], by = 1)
    } else if (stepwise) {
      seq(lo, hi, by = 1)
    } else {
      seq(lo, hi, length.out = resolution)
    }
  } else if (is.logical(col)) {
    c(FALSE, TRUE)
  } else {
    sort(unique(col))
  }
}

#' Values for the second predictor of an `"x:z"` effect.
#'
#' The value is EXACT: `mean +/- sd` as it comes, not `signif(, 3)`.
#' Rounding belongs in the label `effect2__` carries, where brms puts
#' it; rounding the value itself evaluates the model at a covariate the
#' user did not ask for, and how wrong that is depends on the
#' coefficient rather than on anything visible in the display.
#'
#' @noRd
ce_second_values <- function(col, int_cond = NULL, step = FALSE) {
  if (!is.null(int_cond)) return(ce_int_cond(int_cond, col))
  if (step && is.numeric(col) && !is.matrix(col)) {
    # a numeric mo() moderator, at brms's round(median +/- mad): whole
    # values, which are the values the labels then name
    return(round(stats::median(col, na.rm = TRUE) +
                   c(-1, 0, 1) * stats::mad(col, na.rm = TRUE)))
  }
  if (is.numeric(col) && !is.matrix(col) && is.null(attr(col, "ce_codes"))) {
    mean(col, na.rm = TRUE) + c(-1, 0, 1) * stats::sd(col, na.rm = TRUE)
  } else {
    ce_grid_values(col, resolution = 0)
  }
}

#' One `int_conditions` entry, resolved against the column it replaces.
#'
#' brms takes either the values themselves or a function of the observed
#' column (`quantile`, say), and sorts numeric values so the grid is
#' ordered whatever the user passed. Names are kept: they become the
#' `effect2__` labels.
#'
#' @noRd
ce_int_cond <- function(int_cond, col) {
  v <- if (is.function(int_cond)) int_cond(col) else int_cond
  if (!length(v)) {
    frm_stop("int_conditions must give at least one value per variable",
             call. = FALSE)
  }
  if (is.numeric(v) && !is.matrix(v)) {
    v <- sort(v)
  } else if (is.character(v) && is.factor(col)) {
    v <- factor(v, levels = levels(col))
  }
  v
}

#' Plottable variables of ONE linear predictor: its fixed-effect terms,
#' its smooth terms, its monotonic terms and its `mi()` terms. An `mo()`
#' or `mi()` column is a placeholder in the design matrix and its
#' variable never reaches `terms`, so what is stored with the term is
#' the only place the name survives. `rsv = FALSE` leaves out what
#' brms's default displays leave out: a variable that only an `offset()`
#' term reads, and the column of ones of brms's deprecated
#' `0 + intercept` (`rsv_vars()` in brms).
#'
#' @noRd
ce_lp_vars <- function(lp, rsv = TRUE) {
  v <- if (is.null(lp[["terms"]])) {
    character(0)
  } else {
    tt <- stats::delete.response(lp[["terms"]])
    tv <- as.list(attr(tt, "variables"))[-1L]
    if (!rsv && length(attr(tt, "offset"))) tv <- tv[-attr(tt, "offset")]
    v <- unique(unlist(lapply(tv, all.vars)))
    if (!rsv && isTRUE(lp[["rsv_lower"]])) v <- setdiff(v, "intercept")
    v
  }
  # a factor-smooth's own grouping factor is a predictor to display, as
  # in brms: re_formula = NA keeps every smooth, so each level draws its
  # own curve
  for (si in lp[["smooths"]] %||% list()) {
    v <- c(v, si$sm$term)
  }
  for (m in lp[["mo"]] %||% list()) {
    v <- c(v, all.vars(m$expr), all.vars(m$mult_expr))
  }
  for (m in lp[["mi"]] %||% list()) {
    v <- c(v, m$var, all.vars(m$mult_expr))
  }
  for (m in lp[["me"]] %||% list()) {
    v <- c(v, m$xvars, all.vars(m$mult_expr))
  }
  # a gp() term's covariates and its by variable, which brms's
  # get_all_effects_type(x, "gp") reads off the term
  v <- c(v, ce_gp_vars(lp))
  unique(v)
}

#' The variables of each `gp()` term of one linear predictor, its
#' covariates and then its `by` variable, one entry per written term (a
#' factor `by` splits a term into several blocks, which share a label
#' stem).
#'
#' @noRd
ce_gp_terms <- function(lp) {
  out <- list()
  for (gi in lp[["gps"]] %||% list()) {
    vv <- unique(unlist(lapply(c(gi$exprs, gi[["by"]][["expr"]]),
                               all.vars)))
    key <- paste(vv, collapse = "\r")
    out[[key]] <- vv
  }
  unname(out)
}

#' Every variable `ce_gp_terms()` names.
#'
#' @noRd
ce_gp_vars <- function(lp) unique(unlist(ce_gp_terms(lp)))

#' Every variable `conditional_effects()` can vary for one display.
#'
#' A nonlinear predictor has no fixed-effect terms of its own: its
#' covariates are read straight out of the data by the nl body, and the
#' rest of the model lives in the nonlinear parameters' own predictors.
#' Enumerating the `mu` terms alone therefore found nothing to plot on
#' exactly the fits whose display is most wanted.
#'
#' The walk follows the parameters a body names rather than the whole
#' `nlpars` set, and recurses, so a chain of `nlf()` formulas reaches
#' the covariates at its far end and a nonlinear `sigma` does not pull
#' in the parameters of an unrelated nonlinear `mu`.
#'
#' @noRd
ce_plot_vars <- function(x, rspec, lp, resp, seen = character(0),
                         rsv = TRUE) {
  v <- ce_lp_vars(lp, rsv)
  if (!is.null(lp[["nl_body"]])) {
    v <- c(v, names(lp[["data_list"]]),
           setdiff(all.vars(lp[["nl_body"]]), rspec$nlpars))
    reach <- c(lp[["nl_pars"]] %||% rspec$nlpars, lp[["nl_dpar_refs"]])
    for (np in setdiff(reach, seen)) {
      lpn <- x$frame[["linpreds"]][[linpred_key(resp, np)]]
      if (!is.null(lpn)) {
        v <- c(v, ce_plot_vars(x, rspec, lpn, resp, c(seen, np),
                               rsv))
      }
    }
  }
  unique(v)
}

#' The variables a monotonic term reads, walked the way ce_plot_vars()
#' walks the plottable ones so a nonlinear chain reaches the `mo()`
#' terms at its far end. These are the variables whose grid is stepwise:
#' the model is defined at their levels and nowhere between.
#'
#' @noRd
ce_step_vars <- function(x, rspec, lp, resp, seen = character(0)) {
  v <- unlist(lapply(lp[["mo"]] %||% list(), function(m) all.vars(m$expr)))
  if (!is.null(lp[["nl_body"]])) {
    reach <- c(lp[["nl_pars"]] %||% rspec$nlpars, lp[["nl_dpar_refs"]])
    for (np in setdiff(reach, seen)) {
      lpn <- x$frame[["linpreds"]][[linpred_key(resp, np)]]
      if (!is.null(lpn)) {
        v <- c(v, ce_step_vars(x, rspec, lpn, resp, c(seen, np)))
      }
    }
  }
  unique(v)
}

#' Every variable a numeric `mo()` term of the model reads, over every
#' linear predictor of every response: brms's `get_int_vars()` lists the
#' `mo()` variables of the whole model, and holds and moderates each at
#' whole values.
#'
#' @noRd
ce_mo_vars <- function(x) {
  v <- character(0)
  for (lp in x$frame[["linpreds"]] %||% list()) {
    for (m in lp[["mo"]] %||% list()) {
      if (is.null(m[["levels"]])) v <- c(v, all.vars(m[["expr"]]))
    }
  }
  unique(v)
}

#' The categories, `c(lo, hi)`, of the numeric `mo(v)` terms of one
#' response, or `NULL` when none reads `v` alone. A `subset()` response
#' codes only its own rows, so its range can be narrower than the data's;
#' terms of one response that read `v` give the range all of them code.
#'
#' @noRd
ce_mo_range <- function(x, resp, v) {
  lo <- -Inf
  hi <- Inf
  hit <- FALSE
  for (lp in x$frame[["linpreds"]] %||% list()) {
    if (!identical(lp[["resp"]], resp)) next
    for (m in lp[["mo"]] %||% list()) {
      if (!is.null(m[["levels"]]) || !is.name(m[["expr"]]) ||
            !identical(as.character(m[["expr"]]), v) ||
            is.null(m[["min"]])) {
        next
      }
      hit <- TRUE
      lo <- max(lo, m[["min"]])
      hi <- min(hi, m[["min"]] + m[["D"]])
    }
  }
  if (!hit || lo > hi) NULL else c(lo, hi)
}

#' Every plottable variable of every linear predictor of one response.
#'
#' The fallback for a model whose SELECTED predictor has nothing to
#' plot: `bf(y ~ 1, theta1 ~ x) + mixture(...)` has a covariate, it is
#' just not on `mu1`, and refusing to draw it names the one predictor
#' the search looked at rather than the model the user fitted. Only
#' reached when the selected predictor is empty, so a model whose
#' `dpar` does have terms keeps enumerating that dpar's terms alone
#' (which is a deliberate difference from brms).
#'
#' @noRd
ce_plot_vars_any <- function(x, rspec, resp, rsv = TRUE) {
  v <- character(0)
  for (dp in names(rspec$dpars)) {
    lpn <- x$frame[["linpreds"]][[linpred_key(resp, dp)]]
    if (!is.null(lpn)) {
      v <- c(v, ce_plot_vars(x, rspec, lpn, resp, rsv = rsv))
    }
  }
  unique(v)
}

#' The terms of `~ a * b * ...` over the parts of one special term, as
#' variable sets: each part alone, then each pair. brms writes a special
#' term's variables that way (`str2formula(vars, collapse = "*")` in
#' `get_all_effects_type()`), and its default leaves out every set of
#' more than two variables, so the triples are not built. A part is an
#' expression (`exp(x)` of `s(exp(x))`) and stands for its variables.
#'
#' @noRd
ce_star <- function(parts) {
  parts <- unique(parts[nzchar(parts)])
  vs <- lapply(parts, function(p) all.vars(str2lang(p)))
  out <- vs
  if (length(vs) >= 2L) {
    cb <- utils::combn(length(vs), 2L)
    for (j in seq_len(ncol(cb))) {
      out[[length(out) + 1L]] <- unique(c(vs[[cb[1L, j]]], vs[[cb[2L, j]]]))
    }
  }
  out
}

#' The variable sets brms's `get_all_effects()` reads off ONE linear
#' predictor: each fixed-effect term label and each `cs()` term (its
#' `get_var_combs()`), then the `mo()`, `me()` and `mi()` terms, the
#' smooths and the `gp()` terms, each through `ce_star()`. A term
#' contributes the set of variables it reads, so `exp(x):z` is the one
#' display `x:z` and `poly(x, 2)` is `x`. A nonlinear predictor
#' contributes its covariates, alone and in pairs (brms's `btnl`
#' method); its parameters' own predictors are read by the caller.
#'
#' A factor-smooth's own grouping factor counts as any smooth variable
#' does, so `s(x, g, bs = "fs")` gives `x`, `g` and `x:g`, as in brms:
#' `re_formula = NA` keeps every smooth, so each level of `g` reads its
#' own curve.
#'
#' @noRd
ce_lp_effects <- function(lp, rspec) {
  if (!is.null(lp[["nl_body"]])) {
    cv <- setdiff(all.vars(lp[["nl_body"]]),
                  c(rspec$nlpars, names(rspec$dpars),
                    lp[["nl_dpar_refs"]]))
    out <- as.list(cv)
    if (length(cv) >= 2L) {
      out <- c(out, utils::combn(cv, 2L, simplify = FALSE))
    }
    return(out)
  }
  out <- list()
  tt <- lp[["terms"]]
  if (!is.null(tt)) {
    out <- lapply(attr(tt, "term.labels"), function(l) {
      unique(all.vars(str2lang(l)))
    })
  }
  for (ct in lp[["cs"]] %||% list()) {
    ex <- ct[["expr"]] %||% str2lang(sub("^cs", "", ct[["label"]]))
    lb <- attr(stats::terms(stats::as.formula(call("~", ex))),
               "term.labels")
    out <- c(out, lapply(lb, function(l) unique(all.vars(str2lang(l)))))
  }
  sp <- c(lapply(lp[["mo"]] %||% list(), function(m) {
    c(deparse1(m[["expr"]]), all.vars(m[["mult_expr"]]))
  }), lapply(lp[["me"]] %||% list(), function(m) {
    c(m[["xvars"]], all.vars(m[["mult_expr"]]))
  }), lapply(lp[["mi"]] %||% list(), function(m) {
    c(m[["var"]], all.vars(m[["mult_expr"]]))
  }))
  for (s in sp[ce_special_order(sp, lp, rspec)]) out <- c(out, ce_star(s))
  for (si in lp[["smooths"]] %||% list()) {
    by <- si$sm$by %||% "NA"
    parts <- c(si$sm$term, if (!identical(by, "NA")) by)
    out <- c(out, ce_star(parts))
  }
  for (vv in ce_gp_terms(lp)) out <- c(out, ce_star(vv))
  out
}

#' The order of the `mo()`, `me()` and `mi()` terms `sp` (each its
#' variables) in the formula of the predictor `lp`: brms lists them as
#' `terms()` does, whatever their kind. A term the formula does not show
#' as such goes last.
#'
#' @noRd
ce_special_order <- function(sp, lp, rspec) {
  rhs <- rspec[["dpars"]][[lp[["dpar"]]]][["rhs"]]
  if (length(sp) < 2L || is.null(rhs)) return(seq_along(sp))
  # me(x, sdx) and mi(x, idx = ) are terms in `x`
  vars <- function(e) {
    if (!is.call(e)) return(all.vars(e))
    args <- as.list(e)[-1L]
    if (as.character(e[[1L]])[1L] %in% c("me", "mi")) args <- args[1L]
    unlist(lapply(args, vars))
  }
  tt <- tryCatch(stats::terms(rhs), error = function(e) NULL)
  labs <- lapply(attr(tt, "term.labels"), str2lang)
  labs <- labs[vapply(labs, function(e) {
    any(c("mo", "me", "mi") %in% all.names(e)) &&
      !any(c("|", "||") %in% all.names(e))
  }, NA)]
  key <- function(v) paste(sort(unique(v)), collapse = "\r")
  at <- match(vapply(sp, function(s) {
    key(unlist(lapply(s, function(p) all.vars(str2lang(p)))))
  }, ""), vapply(labs, function(e) key(vars(e)), ""))
  order(at)
}

#' The grouping variables of the group-level terms `re_formula` keeps
#' (`ce_kept_blocks()`): none under `NA`, every one under `NULL`, the
#' named terms' under a formula. An `mm()` term's are its member columns.
#'
#' @noRd
ce_kept_group_vars <- function(x, re_formula) {
  bks <- (x$frame[["re_blocks"]] %||% list())[ce_kept_blocks(x, re_formula)]
  g <- unlist(lapply(bks, function(bk) {
    c(strsplit(bk[["group_name"]] %||% "", ":", fixed = TRUE)[[1L]],
      unlist(lapply(bk[["components"]], function(cp) cp[["mm"]][["gvars"]])))
  }))
  unique(g[nzchar(g)])
}

#' A default pair with its numeric variable first, as brms's
#' `prepare_cond_data(reorder = TRUE)` orders the default displays: the
#' numeric variable is the axis and the factor the color, so `f * x`
#' gives `x:f`. A factor, character or logical column counts as a
#' factor, and so does a grouping variable of a term that `re_formula`
#' keeps, whatever its type: brms reads its group variables off
#' `update_re_terms(formula, re_formula)`, so at the default
#' `re_formula = NA` there are none (`ce_kept_group_vars()`). Effects a
#' caller names keep their order, as brms keeps them.
#'
#' @noRd
ce_numeric_first <- function(effects, base, group_vars) {
  is_fac <- function(v) {
    col <- base[[v]]
    v %in% group_vars || is.factor(col) || is.character(col) ||
      is.logical(col)
  }
  out <- vapply(strsplit(effects, ":", fixed = TRUE), function(ev) {
    if (length(ev) == 2L && is_fac(ev[1L]) && !is_fac(ev[2L])) ev <- ev[2:1]
    paste(ev, collapse = ":")
  }, "")
  unique(out)
}

#' brms's default displays, `get_all_effects()`: per response, the
#' variable sets of every distributional parameter's predictor, then of
#' every nonlinear parameter's, without brms's reserved `intercept`,
#' each set of one or two variables, each once. They do not depend on
#' `dpar` or `resp`: brms reads the whole model whichever parameter and
#' response it draws. Returned as `"a"` and `"a:b"` effect names.
#'
#' @noRd
ce_default_effects <- function(x) {
  lps <- x$frame[["linpreds"]] %||% list()
  out <- list()
  rsv <- FALSE
  for (r in names(x$spec$responses)) {
    rspec <- x$spec$responses[[r]]
    pars <- c(setdiff(names(rspec$dpars), rspec$nlpars), rspec$nlpars)
    for (p in pars) {
      lp <- lps[[linpred_key(r, p)]]
      if (is.null(lp)) next
      rsv <- rsv || isTRUE(lp[["rsv_lower"]])
      out <- c(out, ce_lp_effects(lp, rspec))
    }
  }
  if (rsv) out <- lapply(out, setdiff, c("intercept", "Intercept"))
  out <- unique(out[lengths(out) >= 1L & lengths(out) <= 2L])
  vapply(out, paste, "", collapse = ":")
}

#' The columns brms's `conditional_effects()` frame carries, in brms's
#' order: the varied predictor(s) first, then every other model variable
#' at the value it is held at, then `cond__`, then the `effect1__` /
#' `effect2__` copies its `plot()` reads. The band columns are appended
#' by the caller.
#'
#' Carrying them is not decoration. brms's own `plot()` facets on
#' `cond__`, so a ported faceting call has nothing to facet on without
#' it, and the held values are the only record of WHERE the other
#' covariates sat while this one moved.
#'
#' @noRd
ce_frame <- function(nd, ev, v2 = NULL, cond = NULL, cats = NULL,
                     surface = FALSE) {
  d <- nd[c(ev, setdiff(names(nd), ev))]
  if (!is.null(cond)) d[["cond__"]] <- cond
  if (!is.null(cats)) d[["cats__"]] <- cats
  d[["effect1__"]] <- nd[[ev[1L]]]
  e2 <- if (!is.null(cats)) {
    cats
  } else if (length(ev) == 2L) {
    nd[[ev[2L]]]
  }
  # a surface's second axis is a coordinate, which brms leaves numeric
  if (!is.null(e2)) {
    d[["effect2__"]] <- if (surface) e2 else ce_effect2(e2, v2)
  }
  # read by ce_finalize(), which sets brms's "surface" attribute from it
  if (surface) attr(d, "surface_grid") <- TRUE
  d
}

#' The moderator's DISPLAY label. brms rounds a numeric moderator to two
#' decimals here and only here, and orders the levels descending so a
#' legend reads down the plot. Names on an `int_conditions` entry
#' replace the numbers outright, which is how a moderator gets labels
#' like "low"/"high".
#'
#' The factor's LEVELS come from the distinct values, not from the
#' rounded ones, and the rounding is only the label text. Building the
#' levels from `round(v, 2)` gave two curves one level whenever two
#' values rounded together. `plot()` groups on this column, so it drew
#' them as one series, and a user's own names were dropped because the
#' name-count guard no longer matched. `int_conditions` makes that
#' easy to reach (`c(lo = 0.001, hi = 0.002)`); the default
#' `mean +/- sd` rarely collides. Two decimals are kept unless they
#' would collide, because assigning a duplicated label to `levels<-`
#' MERGES the levels and would undo the fix.
#'
#' @noRd
ce_effect2 <- function(v, v2 = NULL) {
  if (!is.numeric(v) || is.matrix(v)) {
    return(if (is.factor(v)) v else factor(v))
  }
  uv <- sort(unique(v), decreasing = TRUE)
  out <- factor(match(v, uv), levels = seq_along(uv))
  nm <- names(v2)
  labs <- if (!is.null(nm) && length(nm) == length(uv) && all(nzchar(nm))) {
    nm[order(v2, decreasing = TRUE)]
  } else {
    d <- 2L
    while (d < 15L && anyDuplicated(round(uv, d))) d <- d + 1L
    as.character(round(uv, d))
  }
  if (anyDuplicated(labs)) labs <- make.unique(labs)
  levels(out) <- labs
  out
}

#' The scale a Wald band for the EXPECTED RESPONSE is symmetric on.
#'
#' It has to reduce exactly to the link-scale band the ordinary branch
#' draws, since that is what every family whose mean is the inverse link
#' of mu has always got: with `m = linkinv(eta)` and
#' `se_m = |mu_eta| se_eta`, `linkinv(link(m) +/- z se_m / |mu_eta|)` IS
#' `linkinv(eta +/- z se_eta)`. So the mu link is tried first and kept
#' only when it can hold the mean - a binomial mean is a COUNT under
#' `trials()`, which the logit link's domain does not contain. The
#' fallbacks are the log scale, which cannot cross zero, and the
#' response scale itself for a mean that can be negative (a truncated
#' gaussian).
#'
#' @noRd
ce_band_scale <- function(link, m) {
  fin <- is.finite(m)
  if (any(fin)) {
    t <- suppressWarnings(link$linkfun(m))
    back <- suppressWarnings(link$linkinv(t))
    d <- suppressWarnings(link$mu_eta(t))
    ok <- all(is.finite(t[fin])) && all(is.finite(d[fin])) &&
      all(abs(d[fin]) > 0) &&
      max(abs(back[fin] - m[fin])) <= 1e-8 * max(1, max(abs(m[fin])))
    if (isTRUE(ok)) return(list(t = t, inv = link$linkinv, dm = d))
    if (all(m[fin] > 0)) {
      return(list(t = log(m), inv = exp, dm = m))
    }
  }
  list(t = m, inv = identity, dm = rep(1, length(m)))
}

#' The two ends of a Wald band, moved off the scale it is symmetric on
#' and onto the response scale.
#'
#' An inverse link is monotone but not necessarily INCREASING: `inverse`
#' and `1/mu^2` both decrease, so the end built from the lower linear
#' predictor is the upper response bound. The ends are therefore SWAPPED
#' where the link decreases, rather than sorted, because a sort that
#' dropped NA would fill a missing bound from the other end and report a
#' band the data does not support.
#'
#' The swap is decided per row, off that row's own derivative, not once
#' for the whole vector. `sqrt`'s `mu_eta` is `2 * eta` and changes sign
#' at zero, so a single global decision would leave every row left of
#' zero inverted. No fitted model reaches that today - a `sqrt` fit's
#' likelihood sees only `eta^2` and settles on the positive branch - but
#' the helper should not hold a latent inversion for the next caller.
#'
#' Two things a link's domain can refuse, both of which give a bound of
#' NA rather than the NaN the transform hands back:
#'
#'   - an end the link cannot map at all. `1/mu^2` is `1 / sqrt(eta)`,
#'     which has no value at `eta <= 0`, so a band wide enough to reach
#'     zero has no upper bound.
#'   - an interval the link is not monotone ACROSS, which is `inverse`
#'     with a pole between the ends. Both ends are finite there and
#'     neither bounds the response, so both are refused. The midpoint
#'     detects it without naming any link: on a monotone stretch the
#'     middle value lies between the ends.
#'
#' @noRd
ce_band_ends <- function(inv, lo, hi, dm) {
  a <- suppressWarnings(as.numeric(inv(lo)))
  b <- suppressWarnings(as.numeric(inv(hi)))
  mid <- suppressWarnings(as.numeric(inv((lo + hi) / 2)))
  gone <- (is.finite(lo) & !is.finite(a)) | (is.finite(hi) & !is.finite(b))
  pole <- is.finite(a) & is.finite(b) &
    (!is.finite(mid) | mid < pmin(a, b) | mid > pmax(a, b))
  a[!is.finite(a) | pole] <- NA_real_
  b[!is.finite(b) | pole] <- NA_real_
  # rep_len: a length-1 derivative against a longer band would otherwise
  # index only the first row and leave the rest unswapped
  dec <- rep_len(is.finite(dm) & dm < 0, length(a))
  if (any(dec)) {
    ends <- a[dec]
    a[dec] <- b[dec]
    b[dec] <- ends
  }
  list(lower = a, upper = b, outside = sum(gone | pole))
}

#' brms's `method =` vocabulary, accepted alongside frmtmb's own.
#'
#' The values agree wherever both spellings resolve, so a ported call
#' failing at `match.arg()` was a stumble and nothing else.
#'
#' @noRd
ce_method <- function(method) {
  if (length(method) == 1L && is.character(method)) {
    method <- switch(method,
      posterior_epred = "epred",
      posterior_predict = "predict",
      posterior_linpred = frm_stop(
        "conditional_effects(method = \"posterior_linpred\") has no ",
        "frmtmb spelling: ask for the linear predictor's own display ",
        "with dpar = instead", call. = FALSE),
      method)
  }
  frm_match_arg(method, c("epred", "predict"))
}

#' The dots this function itself accepts, with the rest reported against
#' THIS function rather than against the `predict()` it used to forward
#' them to - a function the user did not call, and only on the branches
#' that forward, so an ordinal display swallowed them in silence.
#'
#' @noRd
ce_dots <- function(dots) {
  anl <- FALSE
  if ("allow_new_levels" %in% names(dots)) {
    anl <- isTRUE(dots[["allow_new_levels"]])
    dots[["allow_new_levels"]] <- NULL
  }
  if ("allow.new.levels" %in% names(dots)) {
    frm_stop("`allow.new.levels` is lme4's spelling and this package no ",
             "longer takes it: brms spells it `allow_new_levels`, and so ",
             "does this. Pass allow_new_levels =", call. = FALSE)
  }
  # read by ce_snl(); brms's own argument, passed on to its predictions
  dots[["sample_new_levels"]] <- NULL
  if (length(dots)) {
    # a warning let a misspelled argument change nothing and say so
    # only in passing; since 0.58.0 every such dot is an error
    frm_stop("conditional_effects() has no argument `",
             names(dots)[1L], "`",
             if (length(dots) > 1L) {
               paste0(" (and ", length(dots) - 1L, " more: ",
                      paste(names(dots)[-1L], collapse = ", "), ")")
             } else "",
             call. = FALSE)
  }
  anl
}

#' brms's `sample_new_levels` of one call, from its dots: how a grid row
#' at a new level is drawn on draws and in a bootstrap band. On draws
#' the default is brms's, `"uncertainty"`: each draw lends the effects
#' of a level the fit saw. `"gaussian"` draws from the estimated
#' covariance, and `"old_levels"` lends one level for the whole call.
#' `default` is the caller's: the fit method passes `"gaussian"`, as
#' `predict()` and `fitted()` have it.
#'
#' @noRd
ce_snl <- function(dots, default = "uncertainty") {
  snl <- dots[["sample_new_levels"]] %||% default
  ok <- c("uncertainty", "gaussian", "old_levels")
  if (!is.character(snl) || length(snl) != 1L || !snl %in% ok) {
    frm_stop("`sample_new_levels` must be one of ",
             paste0("\"", ok, "\"", collapse = ", "), ", not ",
             arg_desc(snl), call. = FALSE)
  }
  snl
}

#' The `sample_new_levels` a fit's display can honor. The default is
#' `"gaussian"`, as `predict()` and `fitted()` have it.
#'
#' `"uncertainty"` picks a level per draw, so it needs `band = "boot"`.
#' There a replicate lends the picked level's effects as it reads an
#' observed level's, with the replicate's prediction error in them. The
#' refit's mode alone has the group variance times the shrinkage for its
#' spread, and on 30 groups of 2 rows that band was 29 percent narrower
#' than brms's. `"old_levels"` reads one seen level throughout, which
#' the Wald band has too (`ce_old_picks()`). A rule that a band would
#' ignore is refused, rather than changing nothing in silence.
#'
#' @noRd
ce_snl_fit <- function(dots, band) {
  snl <- ce_snl(dots, default = "gaussian")
  if (identical(snl, "gaussian") || identical(band, "boot") ||
        (identical(snl, "old_levels") && identical(band, "wald"))) {
    return(snl)
  }
  frm_stop("conditional_effects(band = \"", band, "\") cannot honor ",
           "sample_new_levels = \"", snl, "\": this band draws no new ",
           "level; it adds the group-level term's variance for one, ",
           "which is the \"gaussian\" law. Leave sample_new_levels ",
           "unset, or use band = \"boot\", which draws one per refit",
           call. = FALSE)
}

#' The grouping variables a curve conditions on. Smooth, gp() and hsgp()
#' blocks are not groups: their "levels" are basis functions, and
#' blanking their variable would remove the curve rather than the group.
#'
#' @noRd
ce_me_grouped <- function(x) {
  length(unlist(lapply(x$frame[["me"]]$terms %||% list(), `[[`, "gr"))) > 0L
}

#' @noRd
ce_na_vars <- function(x, pop_level) {
  # a me(gr = ) group is held at NA as brms holds it, at every re_formula: the
  # grid moves the noisy variable, and each row is then a level of its own
  me <- unlist(lapply(x$frame[["me"]]$terms %||% list(), `[[`, "gr"))
  unique(c(if (!pop_level) ce_group_vars(x), me))
}

#' @noRd
ce_group_vars <- function(x) {
  bks <- Filter(function(bk) {
    !bk[["covstruct"]] %in% c("smooth", "gp", "hsgp", "latres")
  }, x$frame[["re_blocks"]] %||% list())
  g <- vapply(bks, function(bk) bk[["group_name"]] %||% "", "")
  g <- unique(unlist(strsplit(g, ":", fixed = TRUE)))
  # an mm() term's grouping is its MEMBER columns: left at their
  # reference level they read the first observed group silently
  mm <- unlist(lapply(bks, function(bk) {
    unlist(lapply(bk[["components"]], function(cp) cp[["mm"]][["gvars"]]))
  }))
  g <- unique(c(g, mm))
  g[nzchar(g)]
}

#' Which display one call asks for: `"cats"` the per-category
#' probabilities (brms's `categorical = TRUE`), `"cats_mean"` the
#' expected category number (brms's ordinal default), `"linpred"` one
#' linear predictor's own curve.
#'
#' frmtmb keeps the per-category display as its DEFAULT for a polytomous
#' family, which is the layout brms's own message asks the user to
#' switch to. What was a defect is that `categorical =` was accepted and
#' did nothing, so the other layout could not be asked for at all.
#'
#' `method = "predict"` is refused here, before brms's ordinal warning,
#' so that a call that stops does not warn first.
#'
#' @noRd
ce_display_kind <- function(rspec, dpar, categorical, method = "epred") {
  # a simplex family's response is a composition over categories, and a
  # multinomial one counts over them; brms draws both per category too
  # ("Please set 'categorical' to TRUE")
  poly <- isTRUE(rspec$family[["type"]] %in% c("ordinal", "categorical")) ||
    ce_matrix_mean(rspec$family)
  if (!is.null(categorical)) check_flag(categorical, "categorical")
  if (!is.null(dpar) || !poly) {
    if (isTRUE(categorical)) {
      frm_stop("conditional_effects(categorical = TRUE) needs an ordinal or ",
               "categorical family and no dpar = : it draws one curve per ",
               "response category, and ",
               if (!is.null(dpar)) {
                 paste0("dpar = \"", dpar, "\" asks for that linear ",
                        "predictor instead")
               } else {
                 paste0("family '", rspec$family[["family"]],
                        "' has no response categories")
               }, call. = FALSE)
    }
    return("linpred")
  }
  if (identical(method, "predict") && ce_matrix_mean(rspec$family)) {
    # a composition DOES scatter about its mean, so the reason is the
    # display's: brms refuses it too ("Can only use 'categorical' with
    # method = 'posterior_epred'.")
    sx <- rspec$family[["simplex"]] %||%
      list(kind = "multinomial", mu = rspec$family[["primary_dpars"]])
    frm_stop("method = \"predict\" is not available for family '",
             rspec$family[["family"]], "' in the per-category display, ",
             "as in brms. Each simulated response is one row over every ",
             "category, and the display draws one curve per category. ",
             if (identical(sx$kind, "logistic_normal")) {
               "This family's category means have no closed form, so "
             } else {
               paste0("Use method = \"epred\" (the default) for the ",
                      "category means, or ")
             },
             "ask for one category's predictor with dpar = \"", sx$mu[1L],
             "\". predict(fit, newdata = ) summarizes the simulated ",
             "responses", call. = FALSE)
  }
  if (identical(method, "predict")) {
    frm_stop("method = \"predict\" has no meaning on ",
             if (identical(rspec$family[["type"]], "ordinal")) {
               "an ordinal family"
             } else {
               paste0("family '", rspec$family[["family"]], "', whose ",
                      "response is a category")
             }, ": the ",
             "category probabilities conditional_effects() draws ARE the ",
             "predictive distribution, so there is no further observation ",
             "noise to add. Use method = \"epred\" (the default), or ask ",
             if (identical(rspec$family[["type"]], "ordinal")) {
               "for the latent predictor with dpar = \"mu\""
             } else {
               paste0("for one category's predictor with dpar = \"",
                      setdiff(names(rspec$dpars), "mu")[1L], "\"")
             }, call. = FALSE)
  }
  if (is.null(categorical) || isTRUE(categorical)) return("cats")
  if (!identical(rspec$family[["type"]], "ordinal")) {
    frm_stop("conditional_effects(categorical = FALSE) has nothing to draw ",
             "for family '", rspec$family[["family"]], "': the expected ",
             "category number needs ORDERED categories, and a nominal ",
             "family's are not ordered. Use categorical = TRUE (the ",
             "default here), or dpar = for one category's predictor",
             call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  # brms's warning, given where brms's display is the same: the expected
  # category number treats the ordered categories as equally spaced
  # numbers. brms gives it on its default call; the default here is the
  # per-category display, which treats nothing as continuous, so the
  # warning comes with the explicit categorical = FALSE
  frm_warning("Predictions are treated as continuous variables in ",
              "'conditional_effects' with categorical = FALSE, which is ",
              "likely invalid for ordinal families. Please set ",
              "'categorical' to TRUE.", call. = FALSE)
  "cats_mean"
}

#' Whether the display is per response CATEGORY rather than one curve.
#'
#' The contract, not the family name: a family whose `type` says the
#' modelled response is a set of categories predicts an `n x K`
#' probability matrix on the response scale, and that matrix is what the
#' display shows - one curve per column, brms's `categorical = TRUE`.
#' `"ordinal"` covers `cumulative()`, `sratio()`, `cratio()`, `acat()`;
#' `"categorical"` is the nominal family, which arrives at merge and
#' takes the same display through the same predict() call. Naming a
#' `dpar` opts back into the ordinary linear-predictor display.
#'
#' @noRd
ce_cats_display <- function(rspec, dpar) {
  is.null(dpar) &&
    (isTRUE(rspec$family[["type"]] %in% c("ordinal", "categorical")) ||
       ce_matrix_mean(rspec$family))
}

#' Whether a family's expected response is an `n x K` matrix over
#' categories that `fitted()` summarizes with its own standard errors:
#' the simplex families' category means, and `multinomial()`'s expected
#' counts (probabilities, at the one trial the display holds).
#'
#' @noRd
ce_matrix_mean <- function(fam) {
  fam_is_simplex(fam) || fam_is_multinomial(fam)
}

#' Whether the per-category display reads its estimates and standard
#' errors off `fitted()`: the families of `ce_matrix_mean()`, and
#' `categorical()`, whose `fitted()` has the same delta-method array.
#'
#' @noRd
ce_fitted_bands <- function(fam) {
  ce_matrix_mean(fam) || identical(fam[["type"]], "categorical")
}

#' The dpar `conditional_effects()` actually PREDICTS, which is not
#' always the dpar it labels the display with.
#'
#' `NULL` means the expected response, which is what
#' `frm_linpred(type = "response")` returns with no `dpar =` and what
#' `method = "epred"` has always been documented to draw. It is the
#' answer whenever no dpar was named and the family's mean is not the
#' inverse link of `mu` - a zero-inflated or hurdle family, a mixture -
#' or the response carries `trunc()` bounds, because in all of those the
#' mu predictor alone is a different quantity from the mean. Taking the
#' estimate from mu regardless plotted `(1 - zi)` times too little on a
#' zero-inflated fit, one component's mean on a mixture, and a NEGATIVE
#' mean on a response truncated below at zero.
#'
#' Exported rather than left to each caller to re-derive: `mean_is_mu()`
#' is a structural test of a family's `mean_fn` body and has no business
#' crossing a package boundary, but the DECISION it feeds does. A
#' sampling extension that draws the same curves per posterior draw has
#' to make the same choice, and there is exactly one right answer per
#' model.
#'
#' `dpar` is the resolved (defaulted) label, `dpar_given` whether the
#' user named one; the two category displays never take this path
#' because their quantity is a probability, not a dpar.
#'
#' @noRd
ce_pred_dpar <- function(rspec, dpar, dpar_given = FALSE,
                         categorical = FALSE, cats_mean = FALSE) {
  mean_display <- !categorical && !cats_mean && !dpar_given &&
    (!mean_is_mu(rspec$family) || has_trunc(rspec) || has_rate(rspec))
  if (mean_display) NULL else dpar
}

#' One conditional-effects grid: every predictor at its reference value
#' or at its `conditions` override, with the varied predictor(s) replaced
#' by their grid values. Split out because `band = "boot"` needs every
#' grid of the call BEFORE any refit happens, so that one bootstrap can
#' serve all of them.
#'
#' @noRd
ce_build_nd <- function(base, ev, v1, v2, cset, n, n2,
                        na_vars = character(0),
                        extend_vars = character(0),
                        step_vars = character(0)) {
  nd <- data.frame(.ce_row = seq_len(n))
  for (nm in names(base)) {
    val <- if (nm %in% names(cset)) {
      cnd <- cset[[nm]]
      if (is.factor(base[[nm]])) {
        lev <- levels(base[[nm]])
        # a grouping level the fit never saw is a NEW group, and the
        # frame keeps the name the caller gave it rather than NA
        if (nm %in% extend_vars) {
          lev <- union(lev, as.character(cnd[!is.na(cnd)]))
        }
        factor(cnd, levels = lev)
      } else {
        cnd
      }
    } else if (nm %in% na_vars) {
      # a NEW group: the level is unobserved, so the column says so
      # rather than naming an arbitrary observed one
      if (is.factor(base[[nm]])) {
        factor(NA, levels = levels(base[[nm]]))
      } else {
        base[[nm]][NA_integer_][1L]
      }
    } else {
      ce_ref_value(base[[nm]], step = nm %in% step_vars)
    }
    nd[[nm]] <- if (is.matrix(val)) {
      matrix(val, n, ncol(val), byrow = TRUE)
    } else {
      rep(val, length.out = n)
    }
  }
  # brms's row order: the FIRST effect varies slowest, so the moderator
  # moves within a block of one x value. Both orders hold the same
  # points; matching brms means a script that indexes rows positionally
  # ports, and it costs nothing.
  nd[[ev[1L]]] <- rep(v1, each = n2)
  if (length(ev) == 2L) nd[[ev[2L]]] <- rep(v2, times = length(v1))
  nd$.ce_row <- NULL
  nd
}

#' Population-level display values of one grid under one (re)fit: the
#' same numbers `estimate__` carries, flattened. The ordinal display is
#' per category, so the K-column probability matrix flattens
#' column-major, which is the category-major row order the ordinal data
#' frame is built in.
#'
#' @noRd
ce_boot_one <- function(fit, nd, categorical, resp, dpar,
                        re_form = NA, allow_new_levels = FALSE) {
  p <- if (categorical) {
    frm_linpred(fit, newdata = nd, type = "response", resp = resp,
                re_formula = re_form,
                allow_new_levels = allow_new_levels)
  } else {
    frm_linpred(fit, newdata = nd, type = "response", dpar = dpar,
                resp = resp, re_formula = re_form,
                allow_new_levels = allow_new_levels)
  }
  as.vector(p)
}

#' The families `conditional_effects(method = "predict")` can draw
#' from, on a fit and on draws alike.
#'
#' @noRd
ce_predict_family_check <- function(rspec) {
  if (!sim_can(rspec$family)) {
    frm_stop("method = 'predict' needs a family with a simulator",
             sim_note(rspec$family), call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  # the band is built from ROWWISE draws, so a family that only draws
  # whole is refused even though simulate() accepts it:
  # a sim_ctx may return the whole response, an n by D matrix for a
  # multivariate mixture, which the per-row quantiles cannot consume
  if (is.null(rspec$family[["sim"]])) {
    frm_stop("method = 'predict' needs a family that draws row by row; '",
             rspec$family[["family"]], "' draws the response whole",
             call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  invisible(NULL)
}

#' One simulated response per row of one grid, at the parameters of
#' `fit`. frmtmb.sample's `conditional_effects(method = "predict")`
#' calls it once per posterior draw, which gives the posterior
#' predictive draws that brms's `posterior_predict()` summarizes. The
#' ingredients are the ones the fit method's `method = "predict"` draws
#' from at the estimate: the natural-scale dpars on the grid, the
#' addition terms held where the grid holds them, and the family's own
#' simulator through `sim_response()`, so `trunc()` bounds hold.
#'
#' @noRd
ce_sim_one <- function(fit, nd, resp, re_form = NA,
                       allow_new_levels = FALSE) {
  rspec <- fit$spec$responses[[resp]]
  n <- nrow(nd)
  dpv <- dpars_natural(fit, rspec, nd, re_form, allow_new_levels)
  avc <- ce_aterms(rspec, nd, n)
  as.numeric(sim_response(rspec$family, dpv, avc, n,
                          extra = fit_extras(fit, resp)))
}

#' The population switch, in brms's spelling, which is now the only
#' spelling the package has. `re.form` is named in the refusal rather
#' than left to the generic unknown-argument message because it was a
#' live spelling of this setting until the rename, and is the one lme4
#' and glmmTMB users arrive with.
#'
#' @noRd
ce_re_formula <- function(re_formula, dots) {
  if ("re.form" %in% names(dots)) {
    frm_stop("`re.form` is lme4's spelling and this package no longer ",
             "takes it anywhere: brms is the tiebreaker on a name, so the ",
             "setting is `re_formula` in conditional_effects(), predict() ",
             "and simulate() alike. Pass re_formula = ", call. = FALSE)
  }
  if (!is.null(re_formula) && !inherits(re_formula, "formula") &&
        !(length(re_formula) == 1L && is.na(re_formula))) {
    frm_stop("`re_formula` must be NA to draw the population-level curve ",
             "(the default), NULL to condition on the grid reference ",
             "group levels, or a one-sided formula naming the terms to ",
             "keep, not ", arg_desc(re_formula), call. = FALSE)
  }
  re_formula
}

#' Identity of the grids one bootstrap was run over.
#'
#' The reuse check has to compare the grid CONTENT, not its shape. A
#' bootstrap taken under `conditions = list(f = "a")` holds percentiles
#' for a different curve than the one `conditions = list(f = "b")`
#' draws, yet the two calls agree on every structural feature - same
#' effect names, same row counts, same column layout - so a key built
#' from those accepted the wrong draws silently and produced a band that
#' need not contain its own estimate. The grid values and the condition
#' sets therefore go into the key themselves.
#'
#' `re_formula` goes in too: on `(1 + x | g)` at an observed `g`, the
#' calls under `NULL` and under `~ (1 | g)` read the same grid and hold
#' the same term in the simulation, and predict different curves.
#'
#' `serialize()` rather than a hash: no new dependency, and an exact
#' comparison has no collision to reason about. The data frames are
#' stripped to their columns first, so the key does not turn on row
#' names or on the class attribute. `prob` is deliberately absent - the
#' same draws answer any coverage.
#'
#' @noRd
ce_boot_key <- function(grids, categorical, resp, dpar, lens,
                        plan = NULL, kept = integer(0), re_form = NA) {
  serialize(list(
    resp = resp, dpar = dpar, categorical = categorical, lens = lens,
    re_formula = ce_re_key(re_form),
    new_level = ce_plan_key(plan),
    # a population grid and an observed-level grid can be byte
    # identical, and their refits are simulated differently
    kept = kept,
    grids = lapply(grids, function(g) {
      list(eff = g$eff, ci = g$ci, cset = g$cset, nd = as.list(g$nd))
    })
  ), NULL, xdr = FALSE)
}

#' `re_formula` as a comparable value: a formula's text, without the
#' environment that would make two equal formulas differ.
#'
#' @noRd
ce_re_key <- function(re_form) {
  if (inherits(re_form, "formula")) {
    paste(deparse(re_form, width.cutoff = 500L), collapse = " ")
  } else if (is.null(re_form)) {
    "NULL"
  } else {
    "NA"
  }
}

ce_re_label <- function(k) {
  if (k %in% c("NULL", "NA")) paste("re_formula =", k) else k
}

#' ONE parametric bootstrap for every grid of the call.
#'
#' The draws are grid predictions, not coefficients: `frm_bootstrap()`
#' already takes an arbitrary `FUN` of the refit, so the per-draw work
#' rides on the documented mechanism and nothing is stored for the calls
#' that do not ask for it. It also keeps the refit's own conditional
#' modes in play, which a saved coefficient vector could not do, and it
#' covers the ordinal per-category display for free.
#'
#' A refit whose predictions fail (a degenerate draw, a level that
#' disappeared) contributes an NA row rather than aborting the call:
#' `frm_bootstrap()` guards the refit but not `FUN`.
#'
#' @noRd
ce_boot_draws <- function(x, grids, categorical, resp, dpar, boot,
                          seed, re_form = NA, anl = FALSE, plan = NULL,
                          picks = NULL) {
  lens <- vapply(grids, function(g) {
    length(ce_boot_one(x, g$nd, categorical, resp, dpar, re_form, anl))
  }, 1L)
  tot <- sum(lens)
  nkey <- ce_plan_key(plan)
  # the blocks some row reads at an OBSERVED level. Each replicate draws
  # their effects afresh, as every other block's, and its draw at such a
  # level is the fit's prediction plus the replicate's prediction error,
  # refit minus the replicate's own true effect. Through 0.85.0 these
  # blocks were held at their fitted effects instead, so a draw was the
  # refit's mode of an effect that every replicate shared: it carried
  # the mode's sampling spread and none of the level's conditional
  # variance, and the band was 55 to 61 percent of the Wald band on 30
  # groups of 2 rows, where brms 2.23.0's is 93 to 97 percent
  kept <- if (is.null(plan)) integer(0) else ce_plan_kept(plan)
  key <- ce_boot_key(grids, categorical, resp, dpar, lens, plan, kept,
                     re_form)
  if (inherits(boot, "frmtmb_boot")) {
    # compared as VALUES: two calls can build the same key from objects
    # R stores differently (a factor's levels built by union() in one and
    # read off the data in the other), and their serialized bytes differ
    same <- is.raw(boot$ce_key) &&
      identical(unserialize(boot$ce_key), unserialize(key))
    if (!same) {
      frm_stop("boot = was not produced by a conditional_effects(band = ",
               "\"boot\") call on this grid: its draws are ",
               if (is.null(boot$ce_key)) {
                 "coefficients or another quantity"
               } else if (!identical(boot$ce_new %||% list(), nkey)) {
                 # the grids can be byte identical here, so this reason has
                 # to be checked before the grid one or it would never be
                 # the one reported
                 if (ce_plan_has_new(plan)) {
                   paste0("predictions for a different group: this call ",
                          "conditions on a NEW group (re_formula = NULL), ",
                          "and those draws do not carry that group's ",
                          "effects in the same rows")
                 } else {
                   paste0("predictions for a different group: those draws ",
                          "carry a NEW group's effects (they came from a ",
                          "re_formula = NULL call) and this call reads no ",
                          "new group, so their percentiles are too wide ",
                          "for it")
                 }
               } else if (!identical(boot$ce_kept %||% integer(0), kept)) {
                 # the grids are byte identical here too: a population
                 # grid holds a factor at its first level, which is an
                 # observed-level grid's value as well
                 paste0("draws of another kind: ",
                        if (length(kept)) {
                          paste0("this call reads observed groups, whose ",
                                 "draws carry each replicate's prediction ",
                                 "error there, and those draws do not")
                        } else {
                          paste0("those draws carry the prediction errors ",
                                 "of observed groups, and this call reads ",
                                 "none")
                        })
               } else if (!is.null(boot$ce_re) &&
                          !identical(boot$ce_re, ce_re_key(re_form))) {
                 paste0("predictions under a different re_formula (",
                        ce_re_label(boot$ce_re), " there, ",
                        ce_re_label(ce_re_key(re_form)), " here), which ",
                        "keeps different group-level terms")
               } else {
                 paste0("predictions over a different grid (the effects, ",
                        "the resolution, the conditions or the data are ",
                        "not the same)")
               },
               ", so its percentiles would not be a band for this curve. ",
               "Pass a number of draws instead, or reuse attr(ce, \"boot\") ",
               "from an otherwise identical call", call. = FALSE)
    }
    return(list(bs = boot, lens = lens,
                offsets = cumsum(c(0L, lens))))
  }
  if (!is.null(boot) &&
      !(is.numeric(boot) && length(boot) == 1L && is.finite(boot) &&
        boot >= 2)) {
    frm_stop("boot = takes a single number of bootstrap draws (>= 2) or a ",
             "frmtmb_boot object; got ", class(boot)[1L], call. = FALSE)
  }
  nsim <- if (is.null(boot)) 200L else as.integer(boot)
  # the observed blocks' effects in each simulation, which boot_refits()
  # and sim_fit_draws() fill in (rec$b[[s]] for replicate rec$s)
  rec <- new.env(parent = emptyenv())
  rec$idx <- unlist(lapply(x$frame[["re_blocks"]][kept], `[[`, "b_idx")) %||%
    integer(0)
  rec$b <- list()
  b_fit <- x$estimates[["b"]][rec$idx]
  FUN <- function(f) {
    if (!is.null(rec$s) && length(rec$idx)) {
      # the refit's mode moved by the fit's mode minus the replicate's
      # true effect: the display then reads the fit's prediction plus
      # this replicate's prediction error at every observed level
      f$estimates[["b"]][rec$idx] <- f$estimates[["b"]][rec$idx] +
        (b_fit - rec$b[[rec$s]])
    }
    # a new level is drawn ONCE per replicate and per written level, so
    # every row and panel that names it shares it
    cache <- new.env(parent = emptyenv())
    v <- tryCatch(
      unlist(lapply(seq_along(grids), function(gi) {
        if (is.null(plan) || !is.null(picks)) {
          # the design reads each new level at the seen one picked for it
          f[["new_level_pick"]] <- picks[[gi]]
          ce_boot_one(f, grids[[gi]]$nd, categorical, resp, dpar, re_form,
                      anl)
        } else {
          ce_plan_eval(f, plan, gi, cache, categorical, resp, dpar,
                       re_form, anl)
        }
      }), use.names = FALSE),
      error = keep_missing(NULL)
    )
    if (!is.numeric(v) || length(v) != tot) rep(NA_real_, tot) else v
  }
  if (is.null(boot)) {
    frm_message("conditional_effects(band = \"boot\"): refitting the model ",
                nsim, " times (one bootstrap shared by all ",
                length(grids), " grid(s)). Pass boot = <draws> for a ",
                "cheaper run, or boot = attr(ce, \"boot\") to reuse this one.")
  }
  # frm_bootstrap()'s own rule, which holds every smooth and redraws the
  # group-level terms
  re_plan <- sim_re_plan(x, NA)
  if (length(rec$idx)) re_plan$record <- rec
  bs <- boot_refits(x, FUN, nsim, seed, NA, re_plan)
  bs$ce_key <- key
  # kept beside the key so a mismatch can say WHICH part differs
  bs$ce_new <- nkey
  bs$ce_kept <- kept
  bs$ce_re <- ce_re_key(re_form)
  bs$ce_picks <- picks
  list(bs = bs, lens = lens, offsets = cumsum(c(0L, lens)))
}

#' Component label per position of the outer (optimized) parameter
#' vector, in `obj$par` order. `outer_par_names()` gives the names; the
#' profile band needs to know which block each position belongs to so a
#' design row can be written as a `lincomb` over `obj$par`.
#'
#' @noRd
ce_outer_comp <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  random <- c("b", "miss")
  if (fit$REML || isTRUE(fit$control$profile)) random <- c(random, "beta")
  comp <- character(0)
  for (cp in names(tpl)) {
    if (cp %in% random) next
    len <- length(tpl[[cp]])
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      len <- len - length(fit$frame[["betad_fixed_idx"]])
    }
    comp <- c(comp, rep(cp, len))
  }
  comp
}

#' Refusals for `band = "profile"`, all raised before any grid is built.
#'
#' The likelihood-root search inverts the LR for ONE linear combination
#' of the outer parameters. That covers the linear predictor of a single
#' distributional parameter, and (the link being monotone) anything the
#' link maps it to. It does not cover a quantity that mixes several
#' predictors, that runs through inner parameters, or that is not a
#' linear combination at all - so those are refused rather than
#' approximated.
#'
#' @noRd
ce_profile_check <- function(x, rspec, lp, dpar_given, categorical) {
  if (categorical && !identical(rspec$family[["type"]], "ordinal")) {
    frm_stop("band = \"profile\" cannot cover a category probability of ",
             "family '", rspec$family[["family"]], "': it is not a linear ",
             "combination of the parameters (every category's predictor ",
             "enters every probability), so there is no single likelihood ",
             "root to invert. Use band = \"wald\" (the default) or \"boot\", ",
             "or dpar = for one category's predictor", call. = FALSE)
  }
  if (categorical) {
    frm_stop("band = \"profile\" cannot cover an ordinal category ",
             "probability: it is not a linear combination of the ",
             "parameters (the thresholds and any cs() coefficients enter ",
             "every category), so there is no single likelihood root to ",
             "invert. Use band = \"boot\", or dpar = \"mu\" for the latent ",
             "predictor", call. = FALSE)
  }
  if (x$REML) {
    frm_stop("band = \"profile\" requires an ML fit: REML integrates the ",
             "fixed effects out of the outer problem, so the effect grid is ",
             "not a function of the parameters the likelihood is profiled ",
             "over. Use band = \"boot\", or refit with REML = FALSE",
             call. = FALSE)
  }
  if (isTRUE(x$control$profile)) {
    frm_stop("band = \"profile\" needs a fit without ",
             "frmtmb_control(profile = TRUE): the profiled coefficients are ",
             "not outer parameters there. Use band = \"boot\"",
             call. = FALSE)
  }
  if (!is.null(lp[["nl_body"]])) {
    frm_stop("band = \"profile\" is not available for a nonlinear ",
             "predictor: a grid value is not a linear combination of the ",
             "nonlinear parameters. Use band = \"boot\"", call. = FALSE)
  }
  if (!dpar_given && (!mean_is_mu(rspec$family) || has_trunc(rspec) ||
                      has_rate(rspec))) {
    frm_stop("band = \"profile\" cannot cover the expected response of ",
             "family '", rspec$family[["family"]], "': it runs through more ",
             "than one distributional parameter (zero inflation, a hurdle, ",
             "a dispersion) or through truncation bounds, so it is not a ",
             "single linear combination of the parameters. Use ",
             "band = \"boot\", or name one predictor with dpar =",
             call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  key <- linpred_key(lp[["resp"]], lp[["dpar"]])
  sm <- Filter(function(bk) {
    bk[["covstruct"]] %in% c("smooth", "gp", "hsgp") &&
      any(vapply(bk[["components"]], function(cp) cp$lp_key == key, TRUE))
  }, x$frame[["re_blocks"]])
  if (length(sm)) {
    frm_stop("band = \"profile\" cannot cover a predictor carrying a ",
             "smooth, gp() or hsgp() term: the basis coefficients are ",
             "inner (random) parameters, which a likelihood-root search ",
             "over the outer parameter vector does not move. Use ",
             "band = \"boot\"", call. = FALSE)
  }
  invisible(NULL)
}

#' Profile-likelihood band for one grid, on the LINK scale.
#'
#' Row `i` of the grid has `eta_i = a_i' par + c_i` with `a_i` the design
#' row over this predictor's coefficients and `c_i` whatever does not
#' move with them (the offset). [TMB::tmbroot()] inverts the likelihood
#' ratio along `lincomb = a_i`, and `c_i` shifts the interval back. The
#' link is monotone, so the caller maps the two endpoints through it.
#'
#' A numeric grid is profiled at `profile_points` points and the
#' endpoints are interpolated linearly between them: a root search is
#' two constrained optimizations, and 100 of them per effect is not a
#' default anyone would wait for. Interpolation happens on the link
#' scale, where the endpoints are smooth in the predictor.
#'
#' @noRd
ce_profile_eta_ci <- function(x, lp, nd, v1, n1, n2, prob,
                              profile_points) {
  quad_nested_refuse_profile(x, "conditional_effects(band = 'profile')")
  ed <- lp_eta_design(x, lp, nd, FALSE, FALSE)
  comp <- ce_outer_comp(x)
  par <- x$opt$par
  X <- as.matrix(ed[["X"]])
  if (lp[["par"]] == "beta") {
    pos <- which(comp == "beta")[lp[["idx"]]]
    keep <- rep(TRUE, ncol(X))
  } else {
    tpl_len <- length(x$frame[["par_template"]][["betad"]])
    est_rank <- match(lp[["idx"]], setdiff(seq_len(tpl_len),
                                      x$frame[["betad_fixed_idx"]]))
    keep <- !is.na(est_rank)
    pos <- which(comp == "betad")[est_rank[keep]]
  }
  X <- X[, keep, drop = FALSE]
  if (length(comp) != length(par) || anyNA(pos) || length(pos) != ncol(X)) {
    frm_stop("band = \"profile\" cannot line this fit's coefficients up ",
             "with its outer parameter vector (a mapped, fixed or profiled ",
             "coefficient block). Use band = \"boot\"", call. = FALSE)
  }
  eta <- ed[["eta"]]
  n <- length(eta)
  target <- 0.5 * stats::qchisq(prob, df = 1)
  sel <- if (is.numeric(v1) && !is.matrix(v1) && n1 > profile_points) {
    unique(round(seq(1, n1, length.out = max(2L, profile_points))))
  } else {
    seq_len(n1)
  }
  # the grid varies the first effect slowest (ce_build_nd), so the rows
  # of grid point `i` are (i - 1) * n2 + 1 ... i * n2
  rows <- as.vector(outer((sel - 1L) * n2, seq_len(n2), "+"))
  lo <- up <- rep(NA_real_, n)
  fails <- 0L
  for (r in rows) {
    if (!is.finite(eta[r])) next
    a <- X[r, ]
    if (all(a == 0)) {
      # nothing this fit estimates moves the row: the offset IS the
      # linear predictor, and it carries no uncertainty
      lo[r] <- up[r] <- eta[r]
      next
    }
    v <- numeric(length(par))
    v[pos] <- a
    const <- eta[r] - sum(a * par[pos])
    ci <- tryCatch(
      suppressWarnings(profile_run(x, NULL, TMB::tmbroot, lincomb = v,
                                   target = target)),
      error = function(e) c(NA_real_, NA_real_)
    )
    if (length(ci) != 2L || !all(is.finite(ci))) {
      fails <- fails + 1L
      next
    }
    lo[r] <- min(ci) + const
    up[r] <- max(ci) + const
  }
  if (length(sel) < n1) {
    xs <- as.numeric(v1)
    for (j in seq_len(n2)) {
      idx <- (seq_len(n1) - 1L) * n2 + j
      fill <- function(y) {
        if (sum(is.finite(y)) < 2L) return(rep(NA_real_, n1))
        # na.rm = FALSE: an interval touching a failed point stays NA
        # rather than being bridged over silently
        stats::approx(xs[sel], y, xout = xs, na.rm = FALSE)$y
      }
      lo[idx] <- fill(lo[idx[sel]])
      up[idx] <- fill(up[idx[sel]])
    }
  }
  list(lower = lo, upper = up, fails = fails, tried = length(rows))
}

#' Conditional effects of predictors
#'
#' For each requested effect, predicts over a grid of that predictor
#' with every other predictor held at a reference value (numeric: mean;
#' factor: first level; matrix covariate: column means) and random
#' effects excluded (`re_formula = NA`). Confidence bands are Wald
#' intervals computed on the link scale and back-transformed. Smooth
#' terms are part of the predicted curve; [conditional_smooths()] draws
#' each smooth term on its own, as brms's function of that name does.
#'
#' @section New rows of a model with me():
#' A grid row has no latent value. The estimate is the value at the held `x`,
#' which
#' is close to the median of brms's draws, and `se__`, `lower__` and `upper__`
#' carry the variance of the draw from `N(x, sdx)`, so they are not coefficient
#' uncertainty alone. The band is the draw's own quantiles on the response
#' scale.
#' A `me(gr = )` group is held at `NA`, as brms holds it, so each grid row is a
#' level of its own.
#'
#' With several responses, the panels are in brms's order: the effects outside,
#' over what any response reads, and the responses inside.
#'
#' @param x A `frmtmb_fit`.
#' @param effects Character vector of variable names, or `"x:z"` pairs;
#'   for a pair, the first variable is varied over its range while the
#'   second is held at its levels (factors) or at mean and mean plus or
#'   minus one SD (numeric). Default: every fixed-effect and smooth
#'   variable of the selected linear predictor, plus one `"a:b"` pair
#'   per fitted interaction (brms's default); a term of order three or
#'   more contributes its leading pair. A named effect is valid when
#'   each of its variables is one the model reads (a predictor of any
#'   parameter, or a grouping variable), as in brms. An invalid effect
#'   among valid ones is dropped with brms's warning "Some specified
#'   effects are invalid for this model", and when none is valid the
#'   call stops with brms's "All specified effects are invalid for this
#'   model". A variable that is in the data but not in the model is
#'   invalid.
#' @param resp,dpar Response and distributional parameter, as in
#'   [predict.frmtmb_fit()].
#' @param resolution Number of grid points for a varied numeric
#'   predictor.
#' @param prob Coverage of the confidence bands (brms spelling).
#' @param re_formula The population switch, in brms's spelling: `NA`
#'   (the default) draws the population-level curve, `NULL` conditions
#'   on a NEW, unobserved group, and a one-sided formula keeps the named
#'   terms for one. `NA` removes the `(x | g)` group-level terms and
#'   keeps every SMOOTH, as brms does, so on a model with
#'   `s(x, g, bs = "fs")` the drawn curve is the grouping factor's
#'   reference level's, that being where the display holds a predictor it
#'   is not varying. A new group's conditional modes are zero, so its
#'   curve IS the population curve and what the group costs is spread:
#'   the band carries the random-effect variance on top of the
#'   coefficient uncertainty, and the grouping column of the returned
#'   frame is `NA` to say which group it is. `band = "boot"` carries it
#'   too, by drawing that group's effects once per bootstrap replicate
#'   rather than by adding a variance. To condition on an OBSERVED
#'   group, name it in `conditions` (`conditions = list(g = "3")`) or
#'   vary it as an effect (`effects = "x:g"`). The rule is brms's, whose
#'   display predicts with `allow_new_levels = TRUE`: per grid row and
#'   per group-level term, the term reads its fitted effects where every
#'   one of its grouping variables is set to a level the fit saw, and a
#'   NEW level everywhere else, which covers a variable left unset or
#'   `NA`, a level the fit never saw (`"99"`, which the frame keeps), and
#'   a nested `(1 | g / h)` with `g` set and `h` unset, where `g`'s
#'   effect is read and a new `g:h` level is drawn within it. Each
#'   distinct new level is drawn once per replicate (per posterior draw
#'   on draws) and shared by the rows and panels that name it.
#'   brms draws a new group's random effects afresh from the fitted
#'   covariance in every posterior draw, so its curve is stochastic
#'   around this one; a maximum-likelihood fit has the mode and the
#'   variance instead of draws. [predict.frmtmb_fit()] spells the same
#'   setting the same way; lme4's `re.form` is refused and says so.
#'   `band = "profile"` exists only for the population-level curve.
#' @param band How the confidence band is built: `"wald"` (default,
#'   the delta method on the scale the band is symmetric on),
#'   `"profile"` (likelihood-root
#'   inversion per grid point) or `"boot"` (parametric-bootstrap
#'   percentiles). See the band section. Only for `method = "epred"`.
#' @param boot For `band = "boot"`: `NULL` (default) runs one
#'   [frm_bootstrap()] of 200 refits and says so, a number runs that
#'   many, and a `frmtmb_boot` object from an earlier identical call
#'   (`attr(ce, "boot")`) is reused without refitting anything.
#' @param profile_points For `band = "profile"`: how many points of a
#'   numeric grid are profiled, the band being interpolated between them
#'   on the link scale.
#' @param seed Seed for `band = "boot"`, passed to [frm_bootstrap()], and
#'   for the level that `sample_new_levels = "old_levels"` picks.
#' @param method `"epred"` (default): Wald bands for the expected
#'   response, which for a family whose mean is not the inverse link of
#'   its `mu` predictor (zero-inflated, hurdle, `trials()`, truncated)
#'   is the MEAN and not that predictor. brms's own spellings
#'   `"posterior_epred"` and `"posterior_predict"` are accepted as
#'   aliases. `"predict"`: prediction intervals - quantile bands from
#'   `ndraws` responses simulated from the family at each grid point
#'   (observation noise; random effects stay excluded, as in brms with
#'   `re_formula = NA`), with `estimate__` the MEDIAN of the same
#'   draws, as brms reports the median of its predictive draws: on the
#'   scale of the draws (a count under `trials()`, inside the bounds
#'   under `trunc()`), and a whole count for a discrete family when
#'   `ndraws` is odd. It is not the expected response, which
#'   `method = "epred"` shows. The
#'   draws respect the response's addition terms. As in brms, a
#'   `trials()` variable that `conditions` does not set is held at 1,
#'   and the variable of an `se()` term or a `trunc()` bound at its
#'   mean, like every other variable. An expression bound is evaluated
#'   on the grid, where the response is at its mean too, so
#'   `trunc(lb = min(y) - 1)` is `mean(y) - 1`. Set the variable in
#'   `conditions` for a bound of your choice. On the draws of
#'   `frmtmb.sample::frm_sample()`, `"predict"` draws one response per
#'   grid row and posterior draw, at the parameters of that draw, so the
#'   band is the posterior predictive band that brms draws: under the
#'   draws method's default `robust = TRUE`, `estimate__` is its median
#'   and `se__` its MAD. There, as in brms, `transform` applies to the
#'   predicted draws before they are summarized, with brms's warning that
#'   the argument is deprecated, and `seed` fixes the
#'   simulation.
#' @param ndraws Simulated responses per grid point for
#'   `method = "predict"`. For the draws method: how many evenly spaced
#'   posterior draws the curves are computed over (default all).
#' @param conditions Named list overriding reference values, e.g.
#'   `list(x2 = 1, g = "b")`; or a data frame whose rows define
#'   multiple condition sets (brms style), labeled by a `cond__`
#'   column from its row names. `NULL`, the default as in brms, sets
#'   none.
#' @param surface `TRUE` draws a two-variable effect `"x1:x2"` of two
#'   numeric predictors as a surface: both vary over their range at
#'   `resolution` values each, `effect2__` stays numeric, and `plot()`
#'   draws an image with contours. brms's argument, with brms's meaning.
#'   `FALSE` (the default) varies the first predictor at three values of
#'   the second.
#' @param spaghetti `TRUE` adds one curve per draw as the attribute
#'   `"spaghetti"` of an effect whose first predictor is numeric: the
#'   grid once per draw, stacked, with that draw's curve in `estimate__`
#'   and its id in `sample__`, as brms lays it out. A
#'   maximum-likelihood fit has draws only under `band = "boot"`, where a
#'   draw is one refit; with any other band it is refused. It cannot be
#'   combined with `surface = TRUE`.
#' @param select_points For `plot(points = TRUE)`: `0` (the default)
#'   draws the observations the faceting section describes. A positive
#'   number also drops each observation whose value of a numeric
#'   predictor is farther than this from the value the curve holds that
#'   predictor at, both scaled to the unit interval over the observed
#'   range. brms's argument; the points are in the attribute `"points"`.
#' @param too_far For `surface = TRUE`: remove the grid points farther
#'   than this from every observation, on the unit square, with
#'   [mgcv::exclude.too.far()]. `0` (the default) keeps all.
#' @param data The original model data. Only needed when the model frame
#'   does not store a raw variable (e.g. a variable used only inside
#'   `poly()`).
#' @param int_conditions Named list giving the values one or both
#'   variables of an effect are evaluated at, in place of the defaults
#'   (the range of a numeric grid, `mean +/- sd` for a numeric
#'   moderator). An element is either the values themselves or a
#'   function of the observed column, e.g.
#'   `int_conditions = list(z = c(-1, 0, 1))` or
#'   `list(z = function(v) quantile(v, c(0.1, 0.9)))`. Names on a
#'   numeric vector become the moderator's `effect2__` labels. brms's
#'   argument, with brms's meaning; `NULL`, the default, sets none.
#' @param categorical Per-category display for a polytomous family:
#'   `TRUE` (the default there) draws one curve per response category
#'   and keys the effect `"x:cats__"`, as brms's `categorical = TRUE`
#'   does; `FALSE` draws the expected CATEGORY NUMBER,
#'   `sum(k * p_k)`, which is brms's default. Only for an ordinal or
#'   categorical family with no `dpar`; a nominal family has no ordered
#'   categories to average and refuses `FALSE`.
#' @param ... `allow_new_levels`, passed to [predict.frmtmb_fit()], and
#'   brms's `sample_new_levels`, which sets how a new group level is
#'   drawn (see "New group levels"). Anything else is reported as
#'   unknown, by name, against `conditional_effects()`.
#' @return A named list of data frames (one per effect), in brms's
#'   column layout: the varied variable(s), then every other model
#'   variable at the value it is held at, then `cond__` (the condition
#'   label, always present), `effect1__` and, for a two-variable effect,
#'   `effect2__` (the moderator as a display label: rounded to two
#'   decimals, levels descending), then `estimate__`, `se__` (on the
#'   displayed scale, as in brms), `lower__` and `upper__`. Printing
#'   it draws the plots. A polytomous fit adds a `cats__` column, one
#'   block of rows per response category, and keys the effect
#'   `"x:cats__"`.
#'   `plot(ce, points = TRUE)` overlays the raw observations (the brms
#'   argument), each panel showing only the observations that belong to
#'   its own condition; see the faceting section. No points are drawn
#'   for a per-category ordinal display, a non-mean `dpar`, or a matrix
#'   response (a message says so).
#' @section Several conditions become one faceted page:
#' A `conditions` data frame of several rows gives the effect one panel
#' per row, laid out as small multiples on a SINGLE page with a shared
#' scale, the way brms's `facet_wrap("cond__")` does.
#' `plot(ce, ncol = )` sets the number of columns; the default lays the
#' panels out roughly square, as brms's `ncol = NULL` does.
#'
#' The panels are drawn with \pkg{tinyplot} when it is installed, which
#' supplies the shared axes and a single outer legend. Without it the
#' fallback is a grid of ordinary base-graphics panels, still one page
#' and still honoring `ncol`, labeled by condition on the y axis. The
#' per-category ordinal display always takes the fallback grid: its
#' grouping slot already carries the response category.
#'
#' `points = TRUE` draws only the observations belonging to each
#' condition, matching brms's `make_point_frame()`. A condition claims
#' the rows of the data that MATCH it on the variables it sets, so with
#' one condition per level of a factor each observation appears once, in
#' its own panel. Two rules bound that, both as in brms:
#'
#' * A NUMERIC condition variable is dropped from the match, because a
#'   reference value such as `list(x2 = 0.37)` is a point on a
#'   continuum that names no observation; matching on it would empty
#'   every panel. A grouping factor stored as a number is exempt, being
#'   a label rather than a continuum. A condition left with nothing to
#'   match on therefore claims EVERY observation, and its panel differs
#'   from the others only in its curve.
#' * A condition variable that names no column of the model data cannot
#'   select anything either, so the points are left unsplit and every
#'   panel draws all of them.
#'
#' Unlike brms, a variable the `conditions` data frame does not set is
#' not silently pinned to its first level for this purpose, so an
#' unmentioned factor does not drop observations from every panel.
#' @section Ordinal responses:
#' `cumulative()`, `sratio()`, `cratio()` and `acat()` have no mean, so
#' the display is per CATEGORY, as brms's `categorical = TRUE` is: each
#' effect data frame gains a `cats__` factor of the response's own
#' levels and carries the fitted category probability in `estimate__`,
#' with one curve per category in the plot (a second predictor gets a
#' panel of its own). A one-variable effect is keyed `"x:cats__"` there,
#' brms's key for that layout.
#'
#' That is the DEFAULT here and it is brms's non-default: brms's own
#' default summarizes the categories into an expected category number
#' and warns that it is treating an ordered factor as continuous.
#' `categorical = FALSE` asks for that summary anyway, `sum(k * p_k)`
#' with its own delta-method band (the category weights go on the
#' gradient, so the covariances between the category probabilities are
#' kept), keyed `"x"` and directly comparable with brms's default
#' curve. It gives brms's warning, "Predictions are treated as
#' continuous variables", because the display is the one brms warns
#' about; the default display gives none, because it treats nothing as
#' continuous.
#'
#' `se__` is then on the probability scale, and the band is a Wald
#' interval on the logit of the probability so it cannot leave `[0, 1]`.
#' The standard errors are the delta method over the joint covariance of
#' the coefficients, the thresholds AND the `cs()` coefficients: a
#' category probability depends on all of them, and holding the
#' thresholds fixed would understate every band.
#'
#' `method = "predict"` is refused there (the category probabilities are
#' already the whole predictive distribution). Naming a distributional
#' parameter, `dpar = "mu"`, opts back into the ordinary display of the
#' latent linear predictor.
#' @section Confidence bands:
#' `band` picks how `lower__` and `upper__` are found. The estimate is
#' the same curve in all three cases; only the band changes.
#'
#' - `"wald"` (default, and free): the delta-method standard error,
#'   back-transformed from the scale the band is symmetric on. For the
#'   ordinary display that scale is the link scale. For the expected
#'   response of a family whose mean runs through several distributional
#'   parameters (zero inflation, a hurdle, `trials()`, truncation) the
#'   standard error is the delta method over EVERY predictor's
#'   coefficients jointly, so the cross-parameter covariances are in the
#'   band; the band's scale is then the `mu` link's if the mean lives on
#'   it, the log scale if the mean is positive (so the band cannot cross
#'   zero), and the response scale otherwise. The two rules agree
#'   exactly wherever the mean IS the inverse link of `mu`.
#' - `"profile"`: one likelihood-root search ([TMB::tmbroot()]) per grid
#'   point. A grid point's linear predictor is a linear combination of
#'   the coefficients, so the search inverts the likelihood ratio along
#'   that combination; the link is monotone, so the two endpoints map
#'   through it. The band is not symmetric and does not assume a
#'   quadratic log-likelihood, which is what makes it worth its cost
#'   near a boundary or at a small sample size.
#' - `"boot"`: percentiles of the grid predictions across ONE
#'   parametric bootstrap of refits, run and read as [frm_bootstrap()]
#'   and its `confint()` do it.
#'   One bootstrap serves every effect, condition set and ordinal
#'   category of the call; `attr(ce, "boot")` returns it, and passing
#'   it back as `boot =` costs no refits at all. The responses are
#'   simulated with every smooth, `gp()` and `hsgp()` curve held at its
#'   fit, a smooth indexed by a grouping factor included, as
#'   `frm_bootstrap()` holds them: brms's band is the posterior of the
#'   smooth coefficients, not their prior. Every group-level term is
#'   redrawn fresh. Where the grid reads a term at an OBSERVED level
#'   (see `re_formula`), a replicate's draw is the fit's prediction plus
#'   that replicate's prediction error at the level: the refit's
#'   prediction minus the one at the replicate's own simulated effect.
#'   So the band carries the level's conditional variance, as the Wald
#'   band and brms's posterior do, and the rows of one call can read a
#'   term at observed levels and at new levels alike. Draws taken under
#'   `re_formula = NULL` carry a new group's effects and draws taken
#'   without it do not, and draws that carry an observed group's
#'   prediction errors are not population draws, so `boot =` refuses
#'   either swap by name rather than returning the wrong band.
#'
#' A Student-t random-effect block enters either band as a GAUSSIAN
#' with the t variance, `nu / (nu - 2)` times the scale matrix: the
#' delta method has no other shape to offer, and the bootstrap draws
#' the same way so that the two bands stay comparable. It is the right
#' variance around a heavier-tailed truth, not the right quantile.
#'
#' `se__` is on the displayed scale, as brms's MAD of its draws is. For
#' `"wald"` and `"profile"` it is the delta-method standard error of the
#' displayed value: the profile changes the endpoints, not the standard
#' error. For `"boot"` it is the standard deviation of the bootstrap
#' draws. The Wald band is symmetric on the link scale, so `se__` is not
#' its half width.
#'
#' The three bands answer the same question and need not give the same
#' interval. Wald and bootstrap agree in the middle of a grid, and the
#' remaining difference there is the bootstrap's own Monte Carlo error:
#' on a zero-inflated fit the widths differ by 13% at 200 refits and 4%
#' at 800. At the ENDS of a grid where the estimate is poorly
#' determined they need not converge at all: on a steep zero-inflated
#' shape the Wald band stays about 28% wider at 3000 refits, because it
#' is symmetric on its own scale and the percentile band is not. The
#' point estimate is the same curve either way.
#'
#' Cost, and how it is capped. A root search is two constrained
#' optimizations, so `band = "profile"` profiles at most
#' `profile_points` (default 25) of a numeric grid, spread over its
#' range and including both ends, and interpolates the endpoints
#' linearly between them on the link scale. `resolution` still governs
#' the estimate curve. A factor grid is profiled at every level. Points
#' whose search does not converge become `NA` and one warning names how
#' many. `band = "boot"` costs its refits once, however many effects are
#' asked for.
#'
#' Refusals. `band` other than `"wald"` needs `method = "epred"`: a
#' prediction interval is already a simulation quantile. `band =
#' "profile"` additionally needs the displayed quantity to BE a linear
#' combination of the parameters, so it is refused (naming `"boot"`) for
#' an ordinal category probability, for an expected response that runs
#' through several distributional parameters or through truncation
#' bounds (`dpar =` names one predictor and opts back in), for a
#' nonlinear predictor, for a predictor carrying `s()`, `gp()` or
#' `hsgp()` (basis coefficients are inner parameters), and for a REML
#' fit or `frmtmb_control(profile = TRUE)` (the coefficients are not
#' outer parameters there).
#'
#' A nonlinear predictor (`nl = TRUE`) gets its `"wald"` band from the
#' Jacobian of the nonlinear body, which [frm_lp_basis()] tapes: the
#' delta method on the link scale, back-transformed, as for a linear
#' predictor. On `y ~ a * exp(b * z)` fitted to 150 rows the standard
#' error agreed with the standard deviation of 20000 curves drawn from
#' the fit's covariance to within that Monte Carlo error. It is a
#' first-order
#' approximation, which is a stronger assumption for a curved body than
#' for a linear one; `band = "boot"` makes none. The Wald band is refused
#' for a nonlinear display that runs through several predictors (the
#' expected response of a zero-inflated or hurdle family, a reported
#' mixing weight, the ordinal categories) and at a new level of a term
#' the displayed predictor itself reads, where the Jacobian of one
#' predictor is not enough; `band = "boot"` covers both. `band =
#' "profile"` stays refused.
#' The per-category display of a nominal family has no Wald band either,
#' since its probabilities have no threshold Jacobian to differentiate.
#' @section New group levels:
#' Under `re_formula = NULL`, or a formula that keeps a term, each grid
#' row reads each group-level term at an observed level or at a new
#' level (see `re_formula`). Some terms read a row in their own way:
#'
#' - `gr(g, by = f)` is one term per level of `f`. A row reads only the
#'   term of its own `f` level. With `g` unset, the row reads a new
#'   level of that term, drawn with the covariance of that `f` level,
#'   as brms draws it.
#' - `mm(g1, g2)` has one grouping variable per member. An unset member
#'   is `NA` and reads a new level. Members with the same new value (for
#'   example, two unset members) read one new level, and their weights
#'   add, as in brms. Members with different unseen values (`"99"` and
#'   `"98"`) read different new levels, each drawn on its own, as two
#'   unseen levels of `(1 | g)` are. brms 2.24.0 gives them one shared
#'   draw, because it numbers unseen values per member, not by value.
#' - `mm(g1, g2, by = cbind(f1, f2))` is one block per by-level. A
#'   member at an observed group reads the block that holds the group,
#'   and a new member reads the block of its own by-value, where its
#'   new level is drawn with that by-level's covariance. Two new
#'   members with the same value and the same by-value read one new
#'   level, and their weights add. brms 2.24.0 cannot draw a new level
#'   of such a term; it stops.
#' - A factor-smooth (`s(x, g, bs = "fs")`) or a smooth with a `by`
#'   factor has no curve for a level that the fit did not see. When
#'   `conditions` sets such a factor to an unseen level, or the grid
#'   leaves it unset, the call is refused by name. brms also refuses the
#'   unseen level.
#'
#' On draws, a new level's effects follow brms's `sample_new_levels`,
#' given in `...`:
#'
#' - `"uncertainty"` (the default, as in brms): in each posterior draw,
#'   the effects of one level the fit saw, picked at random, at that
#'   draw's values. For a `gr(g, by = f)` term the pick is among the
#'   levels of the row's `f` level.
#' - `"old_levels"`: the same, with one level picked for the whole call.
#' - `"gaussian"`: a draw from the term's covariance at that draw.
#'
#' On a fit the default is `"gaussian"`, as in [predict.frmtmb_fit()]
#' and [fitted.frmtmb_fit()]:
#'
#' - `"gaussian"`: `band = "boot"` draws a new level's effects from the
#'   term's covariance in each replicate. The Wald band does not draw.
#'   It adds the term's variance for a new level.
#' - `"uncertainty"`: needs `band = "boot"`. Each replicate reads the new
#'   level as one level the fit saw, picked at random, with the
#'   replicate's prediction error at that level. The estimate stays the
#'   curve of a level whose effects are zero.
#' - `"old_levels"`: `band = "boot"` and the Wald band. One level that the
#'   fit saw is picked for the whole call, and the estimate and the band
#'   are those of that level. `seed` sets the pick. To choose the level,
#'   set it in `conditions`.
#'
#' The terms of one grouping factor read the same picked level, as in
#' brms.
#'
#' The rows are predicted at a placeholder level of the term, and the
#' draw replaces the effects of that level. The placeholder can change
#' only a grouping column that no other part of the model reads: not a
#' column of a fixed effect, a smooth, a `by` variable or a nonlinear
#' body, and not a column of a term that the same rows read at an
#' observed level. Two terms that both read a new level in the same rows
#' can share a placeholder column (for example `mm(g1, g2)` beside
#' `(1 | g1)`), because their effects are separate coefficients. If no
#' placeholder moves the rows without moving such a column, the rows
#' keep their columns and the term's level is renamed instead: in a
#' copy of the fit used for those rows alone, one level of the term
#' takes the label the rows carry, and the draw replaces its effects.
#' That is how crossed terms such as `(1 | g) + (1 | h) + (1 | g:h)`
#' are drawn when `g` and `h` are set to observed levels that the data
#' never has together: `g` and `h` keep their levels, and `g:h` reads a
#' new level. With one new level in the call, the band on draws equals
#' brms's at the same draws and the same seed, with
#' `sample_new_levels = "gaussian"` on both sides; with
#' several, brms draws level by level and this draw by draw, so the
#' bands agree in law but not number. A row whose grouping variable is
#' unset there has no label to rename to, and is refused by name. A
#' multi-membership member that no
#' placeholder serves is still refused by name ("cannot draw a new
#' level of the group-level term"); then set the members in
#' `conditions` to levels the fit saw, or use `re_formula = NA`.
#' @section Draws objects:
#' On a `frmtmb_draws` object from `frmtmb.sample::frm_sample()` the
#' same grids are evaluated once per posterior draw, and `estimate__`,
#' `lower__`,
#' `upper__` and `se__` are the pointwise median, quantiles and median
#' absolute deviation of the drawn curves under brms's default
#' `robust = TRUE` (the mean and standard deviation under
#' `robust = FALSE`). `spaghetti = TRUE` keeps the curves themselves.
#' There is no `band =` or `method =` to
#' choose (the band IS the posterior quantile band), a nonlinear
#' predictor and a nominal per-category display work without a delta
#' method, and the method runs on formula-route draws that have no
#' maximum-likelihood fit behind them. `ndraws` thins the draws
#' evenly for a cheaper curve. Draws from a sampling run with
#' `laplace = TRUE`
#' are refused: the sampled vector no longer aligns with the model's
#' parameter template.
#' @section Which predictors are plotted by default:
#' brms's rule (`get_all_effects()`), over the predictors of EVERY
#' distributional parameter of the response and then of every nonlinear
#' parameter, whichever `dpar` the display draws:
#'
#' - each fixed-effect term and each `cs()` term is one display of the
#'   variables it reads: `x * z` gives `x`, `z` and `x:z`, `exp(x):z`
#'   gives `x:z` alone, and `poly(x, 2)` gives `x`;
#' - each `mo()`, `me()`, `mi()`, smooth and `gp()` term gives its
#'   variables (a `by` variable and a `mo(k):z` multiplier included)
#'   alone and in pairs, so `t2(x, z)` and `mo(k):z` give `x`, `z` and
#'   `x:z`;
#' - a nonlinear formula gives its covariates alone and in pairs.
#'
#' A display of three or more variables is left out, as in brms; name
#' its leading pair in `effects =` and pin the rest in `conditions =`.
#' A variable that only a group-level term or an `offset()` reads is not
#' a display, nor is a factor-smooth's own grouping factor (its curve is
#' dropped at the population level). Matrix-valued columns are excluded,
#' a grid over a matrix covariate not being a curve. On a multivariate
#' model the displays of all responses are drawn for each response, as
#' in brms. Naming `effects =` overrides the search.
#'
#' A response whose predictor reads `mi(x, idx = )` is refused by name.
#' Such a term reads `x` on the row whose `index()` value equals the
#' row's `idx` value, and a display grid holds both at one reference
#' value, so every grid row names the same row. brms 2.24.0 stops on
#' the same grid. Predict over rows you build, with
#' `fitted(newdata = )`.
#' @examples
#' set.seed(5)
#' dd <- data.frame(x = rnorm(120), f = factor(rep(c("a", "b"), 60)))
#' dd$y <- rnorm(120, 1 + 0.5 * dd$x + (dd$f == "b"), 1)
#' fit <- frm(bf(y ~ x * f), family = gaussian(), data = dd)
#' ce <- conditional_effects(fit, effects = c("x", "x:f"))
#' plot(ce, ask = FALSE)
#' # prediction intervals instead of epred bands
#' ce_p <- conditional_effects(fit, effects = "x", method = "predict")
#' \donttest{
#' # a likelihood-profile band: asymmetric, and no quadratic assumption
#' ce_pr <- conditional_effects(fit, effects = "x", band = "profile",
#'                              resolution = 20, profile_points = 5)
#'
#' # a bootstrap band, reused for a second effect without refitting
#' ce_b <- conditional_effects(fit, effects = "x", band = "boot",
#'                             boot = 25, seed = 1)
#' ce_b2 <- conditional_effects(fit, effects = "x", band = "boot",
#'                              boot = attr(ce_b, "boot"))
#' }
#' @export
conditional_effects <- function(x, ...) UseMethod("conditional_effects")

#' A structured family's refusal, shared by the fit and draws methods so
#' the two speak with one message.
#'
#' The expected response of a family whose likelihood does not factorize
#' over rows can depend on the observed responses of a whole sequence or
#' group, which the synthetic grid this function builds does not carry.
#' A structured family whose per-row mean IS rowwise (a group-level
#' mixture) declares `conditional_effects` and passes straight through.
#'
#' @noRd
ce_structure_check <- function(rspec) {
  structure_gate(fam_structure(rspec$family), "conditional_effects",
                 structure_generic(rspec$family, "conditional_effects()"))
  invisible(NULL)
}

#' Effect grids for one conditional_effects() call: the plottable
#' variables, the deduplicated effects, the condition sets and one grid
#' (with its newdata) per effect x condition set. Shared by the fit and
#' draws methods so the two build identical curves.
#'
#' @noRd
ce_grids_build <- function(x, rspec, lp, effects, resp, dpar, resolution,
                           conditions, data, int_conditions = list(),
                           na_vars = character(0), surface = FALSE,
                           too_far = 0, re_formula = NA) {
  base <- ce_code_factors(x, data %||% ce_base_frame(x))
  ce_mi_idx_check(x, resp)

  # an offset's variable is held at its mean like any other, but it is
  # not a default display: brms draws the terms, and an offset is not
  # one, nor is its deprecated reserved `intercept`
  vars <- ce_plot_vars(x, rspec, lp, resp, rsv = !is.null(effects))
  # a model whose SELECTED predictor has no terms still has covariates
  # somewhere (bf(y ~ 1, theta1 ~ x)): naming the one predictor the
  # search looked at was a refusal to draw a model that has something
  # to draw
  if (is.null(effects) && !length(intersect(vars, names(base)))) {
    vars <- ce_plot_vars_any(x, rspec, resp, rsv = FALSE)
  }
  vars <- vars[vars %in% names(base)]
  # every numeric mo() variable of the model takes whole values only,
  # whichever predictor reads it, as brms's get_int_vars() lists them
  step_vars <- union(ce_step_vars(x, rspec, lp, resp), ce_mo_vars(x))
  # a matrix column is a whole function per row, so there is no single
  # value to hold it at while another predictor varies. Remember which
  # ones were dropped: on a scalar-on-function fit they are the only
  # candidates there were, and the refusal has to say so.
  mat_vars <- vars[vapply(vars, function(v) is.matrix(base[[v]]), TRUE)]
  vars <- setdiff(vars, mat_vars)
  named_effects <- !is.null(effects)
  if (is.null(effects)) {
    # brms's default (get_all_effects()): one display per term of every
    # parameter's predictor, of the variables that term reads, so
    # exp(x):z is the one display x:z. A display whose variable the grid
    # cannot vary (a matrix column, a variable not in the frame) is left
    # out, as the old main-effect search left it out.
    effects <- ce_default_effects(x)
    ok_vars <- names(base)[vapply(base, function(v) !is.matrix(v), NA)]
    dv <- unique(unlist(strsplit(effects, ":", fixed = TRUE)))
    mat_vars <- union(mat_vars, intersect(dv, setdiff(names(base), ok_vars)))
    effects <- effects[vapply(strsplit(effects, ":", fixed = TRUE),
                              function(v) all(v %in% ok_vars), NA)]
    effects <- ce_numeric_first(effects, base,
                                ce_kept_group_vars(x, re_formula))
    if (!length(effects) && length(mat_vars)) {
      terms_on <- vapply(lp[["smooths"]] %||% list(), function(si) {
        if (any(smooth_pred_vars(si$sm) %in% mat_vars)) si$label else ""
      }, "")
      terms_on <- terms_on[nzchar(terms_on)]
      frm_stop("conditional_effects() has nothing to draw for dpar '", dpar,
               "': the only predictor(s) of that parameter are the matrix ",
               "column(s) ", paste0("`", mat_vars, "`", collapse = ", "),
               if (length(terms_on)) {
                 paste0(" (carried by ", paste(terms_on, collapse = ", "), ")")
               },
               ", which the display excludes. A matrix column is a whole ",
               "function per row, so it has neither a one-dimensional axis ",
               "to vary along nor a single value to hold the other ",
               "predictors at. Draw the coefficient function with ",
               "predict(newdata = ) over a grid you build yourself: one row ",
               "per grid point, the matrix column holding the grid, and the ",
               "weight column an indicator of the point",
               call. = FALSE)
    }
    if (!length(effects)) {
      frm_stop("No plottable predictors found for dpar '", dpar, "'",
               call. = FALSE)
    }
  }
  # one grid per effect: a repeated name would otherwise stack the same
  # grid twice inside its own data frame
  effects <- unique(effects)
  if (named_effects) effects <- ce_valid_effects(x, effects)
  # a misspelled int_conditions name silently conditioned on nothing
  unknown <- setdiff(names(int_conditions), names(base))
  if (length(unknown)) {
    frm_warning("int_conditions names no variable of the model data: ",
                paste(unknown, collapse = ", "), call. = FALSE)
  }

  # a data-frame `conditions` defines one condition set per row (brms
  # style); a named list is a single condition set
  cond_sets <- if (is.data.frame(conditions)) {
    stats::setNames(lapply(seq_len(nrow(conditions)), function(r) {
      as.list(conditions[r, , drop = FALSE])
    }), rownames(conditions))
  } else {
    list(conditions)
  }

  tv <- ce_trial_vars(rspec, base)
  if (length(tv)) {
    unpinned <- character(0)
    for (i in seq_along(cond_sets)) {
      miss <- setdiff(tv, names(cond_sets[[i]]))
      unpinned <- union(unpinned, miss)
      for (v in miss) cond_sets[[i]][[v]] <- 1
    }
    if (length(unpinned)) {
      frm_message("conditional_effects(): holding the trials variable(s) ",
                  paste(unpinned, collapse = ", "), " at 1, so the display ",
                  "is a probability per trial (brms's default too). Pin ",
                  "them in conditions = list(...) for a count.")
    }
  }
  # thres(), vint() and registered terms take whole values, and a mean
  # is none: a dec() variable held at 0.573 is no boundary, and a vint()
  # count at 9.985 draws NA. brms holds its integer variables
  # (get_int_vars(): trials, thres, vint) at round(median())
  iv <- setdiff(ce_int_vars(rspec, base), c(tv, unlist(strsplit(
    effects, ":", fixed = TRUE))))
  held <- numeric(0)
  for (v in iv) {
    val <- round(stats::median(base[[v]], na.rm = TRUE))
    for (i in seq_along(cond_sets)) {
      if (is.null(cond_sets[[i]][[v]])) {
        cond_sets[[i]][[v]] <- val
        held[[v]] <- val
      }
    }
  }
  if (length(held)) {
    frm_message("conditional_effects(): holding the addition-term ",
                "variable(s) ", paste0(names(held), " at ", held,
                                       collapse = ", "),
                ", the rounded median, because the term takes whole ",
                "values (brms's default too). Pin them in conditions = ",
                "list(...) for another value.")
  }
  # subset(): brms holds a subset variable at TRUE, so the grid is on
  # the rows the response is fitted on (its prepare_conditions())
  for (v in intersect(all.vars(rspec$aterms[["subset"]]), names(base))) {
    for (i in seq_along(cond_sets)) {
      if (is.null(cond_sets[[i]][[v]])) {
        cond_sets[[i]][[v]] <- if (is.numeric(base[[v]])) 1 else TRUE
      }
    }
  }
  grids <- list()
  for (eff in effects) {
    # a named effect of more than two variables stopped in
    # ce_valid_effects(), and a default one has two at most
    ev <- strsplit(eff, ":", fixed = TRUE)[[1L]]
    missing_ev <- setdiff(ev, names(base))
    if (length(missing_ev)) {
      frm_stop("Variable '", missing_ev[1L], "' is not stored in the model ",
               "frame; pass the original data via data =", call. = FALSE)
    }
    v1 <- ce_grid_values(base[[ev[1L]]], resolution, ev[1L],
                         int_conditions[[ev[1L]]],
                         stepwise = ev[1L] %in% step_vars,
                         step_range = ce_mo_range(x, resp, ev[1L]))
    # brms's surface: two numeric predictors, both over their range, so
    # the display is a grid over the plane rather than three curves
    surf <- surface && length(ev) == 2L &&
      all(vapply(base[ev], function(v) is.numeric(v) && !is.matrix(v), NA))
    v2 <- if (surf) {
      ce_grid_values(base[[ev[2L]]], resolution, ev[2L],
                     int_conditions[[ev[2L]]],
                     stepwise = ev[2L] %in% step_vars,
                     step_range = ce_mo_range(x, resp, ev[2L]))
    } else if (length(ev) == 2L) {
      ce_second_values(base[[ev[2L]]], int_conditions[[ev[2L]]],
                       step = ev[2L] %in% step_vars)
    }
    n1 <- length(v1)
    n2 <- max(1L, length(v2))
    for (ci in seq_along(cond_sets)) {
      nd <- ce_build_nd(base, ev, v1, v2, cond_sets[[ci]], n1 * n2, n2,
                        na_vars, setdiff(na_vars, ce_locked_vars(x)),
                        step_vars)
      if (surf && too_far > 0) {
        # brms's too_far: grid points farther than this from every
        # observation, on the unit square, are not drawn at all
        far <- mgcv::exclude.too.far(g1 = nd[[ev[1L]]], g2 = nd[[ev[2L]]],
                                     d1 = base[[ev[1L]]],
                                     d2 = base[[ev[2L]]], dist = too_far)
        nd <- nd[!far, , drop = FALSE]
        rownames(nd) <- NULL
      }
      grids[[length(grids) + 1L]] <- list(
        eff = eff, ev = ev, ci = ci, v1 = v1, v2 = v2, n1 = n1, n2 = n2,
        n = nrow(nd), cset = cond_sets[[ci]], nd = nd, surface = surf
      )
    }
  }
  ce_check_smooth_levels(x, cond_sets, grids, base)
  # brms exempts a random-effects grouping factor from the rule that
  # drops numeric condition variables from the raw-point match: a group
  # id is a label an observation carries, even when it is stored as a
  # number, so it matches exactly
  groups <- vapply(x$frame[["re_blocks"]] %||% list(),
                   function(bk) bk[["group_name"]] %||% "", "")
  groups <- unique(unlist(strsplit(groups, ":", fixed = TRUE)))

  list(base = base, effects = effects, cond_sets = cond_sets,
       grids = grids, groups = groups[nzchar(groups)],
       pred_vars = intersect(ce_plot_vars_any(x, rspec, resp), names(base)))
}

#' The frame a display's grid and points are built from: the model
#' frame, with the raw variables it reads through a transform
#' (`x` in `poly(x, 2)`) added beside it, as brms's model frame has
#' them. Without them such a variable could not be named as an effect,
#' and the default display found nothing to vary.
#'
#' @noRd
ce_base_frame <- function(x) {
  mf <- x$frame[["data_frame"]]
  raw <- x$frame[["raw_vars"]]
  if (is.null(raw) || !nrow(mf) || nrow(raw) != nrow(mf)) return(mf)
  # the frame a refit reads, on the fitted rows
  fit_refit_data(x)
}

#' The numeric columns that the model reads as `factor(v)` alone, made
#' factors. The model has a coefficient for each value in the data and
#' none between them, so the display takes the values one by one, as for
#' a factor column. A variable the model also reads as a number stays
#' one, and carries the values it can take on a grid: `factor(v)` has no
#' level between them.
#'
#' @noRd
ce_code_factors <- function(x, base) {
  reads <- as.list(attr(attr(x$frame[["data_frame"]], "terms"),
                        "variables"))[-1L]
  codes <- vapply(reads, function(e) {
    is.call(e) && length(e) > 1L && is.name(e[[2L]]) &&
      as.character(e[[1L]])[1L] %in% c("factor", "as.factor", "ordered",
                                       "as.ordered")
  }, NA)
  for (v in unique(vapply(reads[codes], function(e) deparse1(e[[2L]]), ""))) {
    on <- vapply(reads, function(e) v %in% all.vars(e), NA)
    if (!is.numeric(base[[v]]) || is.matrix(base[[v]])) next
    if (all(codes[on])) {
      base[[v]] <- factor(base[[v]])
    } else {
      attr(base[[v]], "ce_codes") <- sort(unique(as.numeric(base[[v]])))
    }
  }
  base
}

#' The refusal of a display whose response reads `mi(x, idx = )`.
#'
#' Such a term reads `x` on the row whose `index()` value equals the
#' row's `idx` value, matched within the rows predicted. A display grid
#' holds both variables at one reference value, so every grid row names
#' the same row of `x`, and the match is not a lookup of anything. brms
#' 2.23.0 stops on the same grid with "Index of response 'x' contains
#' duplicated values."; this says why. A
#' response that does not read the term, such as `x` itself, is not
#' refused.
#'
#' @noRd
ce_mi_idx_check <- function(x, resp) {
  for (lp in x$frame[["linpreds"]] %||% list()) {
    if (!identical(lp[["resp"]], resp)) next
    for (m in lp[["mi"]] %||% list()) {
      if (is.null(m$idx_expr)) next
      ix <- x$spec$responses[[m$var]]$aterms[["index"]]
      frm_stop("conditional_effects() cannot display response '", resp,
               "': its predictor reads mi(", m$var, ", idx = ",
               deparse1(m$idx_expr), "), so each row reads ", m$var,
               " on the row whose index(", deparse1(ix), ") equals its ",
               deparse1(m$idx_expr), ". The display grid holds both at ",
               "one reference value, so every grid row names the same ",
               "row and the index cannot be matched. brms 2.24.0 stops ",
               "on the same grid (\"Index of response '", m$var,
               "' contains duplicated values.\"). Predict over rows you ",
               "build, with fitted(newdata = ), where the index names ",
               "real rows", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Every variable the model reads as a predictor, brms's
#' `get_all_effects(comb_all = TRUE)` set: the variables of every
#' distributional and nonlinear parameter's terms (fixed effects,
#' smooths, `gp()`, `mo()`, `mi()`, `me()`, `cs()`), the covariates of a
#' nonlinear body, the `by` variables of `gr()`, and the grouping
#' variables. A nonlinear or distributional parameter's own name is not
#' a variable, as it is not in brms.
#'
#' Kept apart from `ce_locked_vars()` on purpose, though the two walk
#' the same terms: that set decides which columns a new level's
#' placeholder may move, this one which effects a caller may name, and a
#' change to one must not silently change the other.
#'
#' @noRd
ce_model_vars <- function(x) {
  pars <- unlist(lapply(x$spec$responses, function(r) {
    c(r$nlpars, names(r$dpars))
  }))
  v <- unlist(lapply(x$frame[["linpreds"]] %||% list(), function(lp) {
    # brms's set leaves out a variable that only an offset() reads but
    # keeps its reserved `intercept`; the frame holds offset variables
    # for the grids, so without this `effects = "time"` drew a curve
    # that brms refuses
    c(ce_lp_vars(lp, rsv = FALSE),
      if (isTRUE(lp[["rsv_lower"]])) "intercept",
      unlist(lapply(lp[["smooths"]] %||% list(), function(si) {
        smooth_pred_vars(si$sm)
      })),
      unlist(lapply(lp[["gps"]] %||% list(), function(gi) {
        unlist(lapply(c(gi$exprs, gi[["by"]][["expr"]]), all.vars))
      })),
      # a cs() term's variable lives with the term, not in `terms`
      unlist(lapply(lp[["cs"]] %||% list(), function(ct) {
        all.vars(ct[["expr"]] %||% str2lang(sub("^cs", "", ct[["label"]])))
      })),
      setdiff(c(names(lp[["data_list"]]),
                if (!is.null(lp[["nl_body"]])) all.vars(lp[["nl_body"]])),
              pars))
  }))
  by <- unlist(lapply(x$frame[["re_blocks"]] %||% list(), function(bk) {
    all.vars(bk[["by"]][["expr"]])
  }))
  unique(c(v, by, ce_group_vars(x)))
}

#' brms's rule for requested effects: an effect is valid when each of
#' its variables is one the model reads (a predictor of any
#' distributional or nonlinear parameter, or a grouping variable), and a
#' pair must name two different variables. One invalid effect among
#' valid ones is dropped with brms's warning; when none is valid, brms's
#' error. A variable that is in the data but not in the model is
#' invalid, as in brms: its curve would be flat by construction.
#'
#' The check on effects of more than two variables comes first, as in
#' brms, so that such an effect gets that message rather than this one.
#'
#' @noRd
ce_valid_effects <- function(x, effects) {
  evs <- strsplit(effects, ":", fixed = TRUE)
  long <- effects[lengths(evs) > 2L]
  if (length(long)) {
    frm_stop("Effects support at most two variables: '", long[1L], "'",
             call. = FALSE)
  }
  valid <- ce_model_vars(x)
  ok <- vapply(evs, function(v) {
    all(v %in% valid) && !anyDuplicated(v)
  }, NA)
  if (all(ok)) return(effects)
  quote <- function(v) paste0("'", v, "'", collapse = ", ")
  if (!any(ok)) {
    frm_stop("All specified effects are invalid for this model.\n",
             "Valid effects are (combinations of): ", quote(valid),
             call. = FALSE)
  }
  frm_warning("Some specified effects are invalid for this model: ",
              quote(effects[!ok]), "\nValid effects are (combinations ",
              "of): ", quote(valid), call. = FALSE)
  effects[ok]
}

#' A smooth's factor (a factor-smooth's, or a `by` factor's) set to a
#' level the fit never saw, or left unset by `re_formula = NULL`: the
#' smooth has no curve there, and the estimate came back NA without a
#' word. brms refuses the unseen level too.
#'
#' @noRd
ce_check_smooth_levels <- function(x, cond_sets, grids, base) {
  sms <- unlist(lapply(x$frame[["linpreds"]] %||% list(), function(lp) {
    lp[["smooths"]] %||% list()
  }), recursive = FALSE)
  for (si in sms) {
    for (v in smooth_pred_vars(si$sm)) {
      if (!is.factor(base[[v]])) next
      lev <- levels(base[[v]])
      for (cs in cond_sets) {
        val <- as.character(cs[[v]])
        bad <- setdiff(val[!is.na(val)], lev)
        if (length(bad)) {
          frm_stop("conditions sets ", v, " to ",
                   paste0("\"", bad, "\"", collapse = ", "), ", a level ",
                   "the fit never saw, and the smooth ", si$label,
                   " reads ", v, ": it has no curve for that level. Set ",
                   v, " to one of ", paste(utils::head(lev, 5L),
                                           collapse = ", "),
                   if (length(lev) > 5L) ", ...", call. = FALSE)
        }
      }
      if (any(vapply(grids, function(g) anyNA(g$nd[[v]]), NA))) {
        frm_stop("the grid leaves ", v, " unset (NA), and the smooth ",
                 si$label, " reads ", v, ": it has no curve for an unset ",
                 "level. Under re_formula = NULL an unset grouping ",
                 "variable is a new group; set ", v, " in conditions to ",
                 "a level the fit saw, or use re_formula = NA",
                 call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

#' Split the raw observations across the condition sets the way brms's
#' make_point_frame() does, so each panel shows its own condition's data
#' rather than all of it.
#'
#' A condition row claims the observations that MATCH it on the
#' variables it sets. Two rules make that workable, both measured
#' against brms rather than invented here:
#'
#' A numeric condition variable is dropped from the match, because a
#' reference value like `z = 0.37` is a point on a continuum that names
#' no observation; filtering on it would empty every panel. (This is
#' brms's `select_points = 0` default. A grouping factor stored as a
#' number is exempt: it is a label, not a continuum.) A condition that
#' has nothing left to match on therefore claims every observation, and
#' the panels differ only in their curves.
#'
#' A condition variable that names no column of the model data cannot
#' select anything either, so the points are left unsplit and every
#' panel draws all of them, as brms's ggplot layer does when the point
#' frame carries no `cond__`.
#'
#' `select_points > 0` is brms's argument of that name: a numeric
#' variable then selects the observations within that distance of its
#' value, both scaled to the unit interval over the observed range. That
#' value is the one the curve holds the variable at (`held`, one list
#' per condition), whether a condition set it or it sits at its mean,
#' because either way it is where the curve was evaluated. A factor
#' still selects only when a condition sets it.
#'
#' @noRd
ce_points_by_cond <- function(pts, base, cond_sets, ev, groups,
                              select_points = 0, held = NULL) {
  near <- select_points > 0 && length(held)
  if (is.null(pts) || (length(cond_sets) < 2L && !near)) return(pts)
  cvars <- intersect(names(cond_sets[[1L]]), setdiff(names(base), ev))
  if (!length(cvars) && !near) return(pts)
  labs <- names(cond_sets) %||% as.character(seq_along(cond_sets))
  parts <- lapply(seq_along(cond_sets), function(i) {
    cs <- cond_sets[[i]][cvars]
    # brms treats NA and its "zero__" placeholder as "unset here"
    set <- vapply(cs, function(v) {
      length(v) == 1L && !is.na(v) && !identical(as.character(v), "zero__")
    }, TRUE)
    mv <- cvars[set]
    num <- vapply(mv, function(v) is.numeric(base[[v]]), TRUE) &
      !mv %in% groups
    mv <- mv[!num]
    ok <- rep(TRUE, nrow(pts))
    if (length(mv)) {
      # "\r" cannot occur in a factor level, so pasting the columns
      # together compares the whole condition in one shot
      lhs <- do.call(paste, c(lapply(mv, function(v) {
        as.character(base[[v]])
      }), sep = "\r"))
      rhs <- do.call(paste, c(lapply(cs[mv], as.character), sep = "\r"))
      ok <- lhs %in% rhs
    }
    if (near) {
      hv <- held[[i]]
      for (v in names(hv)) {
        col <- base[[v]]
        lo <- min(col, na.rm = TRUE)
        hi <- max(col, na.rm = TRUE)
        d <- abs((col - lo) / (hi - lo) - (hv[[v]] - lo) / (hi - lo))
        ok <- ok & !is.na(d) & d <= select_points
      }
    }
    rows <- which(ok)
    if (!length(rows)) return(NULL)
    d <- pts[rows, , drop = FALSE]
    d$cond__ <- labs[i]
    d
  })
  out <- do.call(rbind, parts)
  if (is.null(out)) {
    out <- pts[0L, , drop = FALSE]
    out$cond__ <- character(0)
  }
  out$cond__ <- factor(out$cond__, levels = labs)
  rownames(out) <- NULL
  out
}

#' Assemble the per-effect data frames into the classed result, with the
#' display attributes and the raw points for plot(points = TRUE).
#' Shared by the fit and draws methods.
#'
#' @noRd
ce_finalize <- function(dfs_by_eff, effects, rspec, resp, dpar, band,
                        base, categorical, cond_sets = list(),
                        groups = character(0), cats_key = FALSE,
                        select_points = 0, pred_vars = character(0),
                        draws_by_eff = NULL, resp_prefix = FALSE) {
  out <- list()
  for (eff in effects) {
    ev <- strsplit(eff, ":", fixed = TRUE)[[1L]]
    df <- do.call(rbind, dfs_by_eff[[eff]])
    # brms's surface flag: set only where both predictors were numeric
    attr(df, "surface") <- isTRUE(attr(dfs_by_eff[[eff]][[1L]],
                                       "surface_grid"))
    attr(df, "surface_grid") <- NULL
    if (!is.null(draws_by_eff[[eff]])) {
      m <- do.call(cbind, draws_by_eff[[eff]])
      grid <- df[setdiff(names(df), c("estimate__", "se__", "lower__",
                                      "upper__"))]
      if (is.numeric(df[[ev[1L]]]) && ncol(m) == nrow(grid)) {
        attr(df, "spaghetti") <- ce_spaghetti(
          grid, m, if (isTRUE(cats_key) && length(ev) == 1L) {
            c(ev, "cats__")
          } else {
            ev
          })
      }
    }
    # the value each numeric predictor is held at, per condition: what
    # select_points measures an observation's distance from
    held <- if (select_points > 0) {
      lapply(dfs_by_eff[[eff]], function(d) {
        hv <- setdiff(pred_vars, c(ev, groups))
        hv <- hv[vapply(hv, function(v) {
          is.numeric(base[[v]]) && !is.matrix(base[[v]])
        }, NA)]
        as.list(d[1L, hv, drop = FALSE])
      })
    }
    # brms keys the per-category layout "x:cats__", the category being
    # the second display dimension, and its own plot() reads the pair
    # back out of the effects attribute
    key <- eff
    if (isTRUE(cats_key) && length(ev) == 1L) {
      ev <- c(ev, "cats__")
      key <- paste(ev, collapse = ":")
    }
    attr(df, "effects") <- ev
    attr(df, "response") <- resp
    attr(df, "dpar") <- dpar
    attr(df, "band") <- band
    # raw observations for plot(..., points = TRUE): only meaningful on
    # the expected-response display, and only when the response is a
    # plain numeric column of the data (not cbind()/matrix responses)
    default_dpar <- if ("mu" %in% names(rspec$dpars)) "mu" else
      rspec$primary_dpars[1]
    if (!categorical && identical(dpar, default_dpar) &&
        resp %in% names(base) && is.numeric(base[[resp]]) &&
        is.null(dim(base[[resp]]))) {
      pdf_ <- data.frame(x = base[[ev[1L]]], y = base[[resp]])
      if (length(ev) == 2L) pdf_$grp <- base[[ev[2L]]]
      pts <- ce_points_by_cond(pdf_, base, cond_sets, ev, groups,
                               select_points, held)
      attr(df, "points_df") <- pts
      attr(df, "points") <- ce_points_brms(pts, ev)
    }
    # brms keys a multivariate model's panel `<resp>.<resp>_<effect>`
    if (isTRUE(resp_prefix)) key <- paste0(resp, ".", resp, "_", key)
    out[[key]] <- df
  }
  structure(out, class = "frmtmb_conditional_effects")
}

#' The band of a display's rows that hold a new `me()` value: the draw's own
#' quantiles on the response scale (`me_band_end()`), whatever the family's mean
#' is. A delta-method band reads 0.38 to 10.6 on a hurdle mean at sdx 1.2 where
#' brms's quantiles are 0.84 and 15.4.
#'
#' @noRd
ce_me_band <- function(df, x, nd, re_formula, resp, dpar, anl, prob) {
  mm <- fitted_me_moments(x, nd, re_formula, resp, dpar, anl)
  if (is.null(mm)) return(df)
  cf <- tryCatch(suppressWarnings(frm_linpred(
    me_coef_only(x), newdata = nd, type = "response", dpar = dpar, resp = resp,
    re_formula = re_formula, allow_new_levels = anl, se.fit = TRUE)$se.fit),
    error = keep_missing(NULL))
  if (is.null(cf)) return(df)
  # the standard error fitted() reads on the row, the draw's beside the
  # coefficients': through a body the first order read 1.82 where the
  # draw's sd is 3.93
  df$se__ <- sqrt((as.numeric(cf) * mm$slope)^2 + mm$var)
  # no standard error where the exact mean is infinite (fitted_me_moments())
  if (any(mm$inf)) df$se__[mm$inf] <- NA_real_
  # a row with no draw keeps the band it came with
  at <- mm$drawn
  df$lower__[at] <- me_band_end(mm, cf, (1 - prob) / 2)[at]
  df$upper__[at] <- me_band_end(mm, cf, 1 - (1 - prob) / 2)[at]
  df
}

#' The band of a category display's rows that hold a draw (a new `me()`
#' value, a latent residual, a new level's effects): `fitted()`'s `Q`
#' columns, the draw's own quantiles of each category's probability, or
#' `NULL` where the rows hold none. A Wald interval on the logit about the
#' value at the held `x` cannot read a middle category's hump: category 3 of
#' a `cumulative()` row at `sdx = 1.2` read 0.196 to 0.305, where the draw's
#' quantiles at the estimates are 0.098 to 0.247.
#'
#' @noRd
ce_cat_draw_band <- function(x, nd, re_formula, resp, anl, prob, K) {
  mm <- fitted_me_moments(x, nd, re_formula, resp, NULL, anl,
                          mean_only = TRUE)
  if (is.null(mm)) return(NULL)
  f <- fitted(x, newdata = nd, re_formula = re_formula, resp = resp,
              allow_new_levels = anl,
              probs = c((1 - prob) / 2, 1 - (1 - prob) / 2))
  if (length(dim(f)) != 3L || dim(f)[3L] != K) return(NULL)
  list(lower = matrix(f[, 3L, ], nrow(f)), upper = matrix(f[, 4L, ], nrow(f)))
}

#' `conditional_effects()` of a multivariate model for several responses, in
#' brms's layout: the effects outside, over the union of what the responses
#' read,
#' and each response in the order asked inside, so a response that does not read
#' an effect has its flat panel, as brms's `y2.y2_f` is. `one(r, effects)` is
#' one
#' response's panel set. Exported through the sampling-API page.
#'
#' @noRd
ce_by_response <- function(resps, one, effects = NULL) {
  sets <- lapply(resps, function(r) unclass(one(r, effects)))
  names(sets) <- resps
  eff_of <- function(r) sub(paste0("^", r, "[.]", r, "_"), "", names(sets[[r]]))
  all_eff <- unique(unlist(lapply(resps, eff_of), use.names = FALSE))
  out <- list()
  for (e in all_eff) {
    for (r in resps) {
      key <- paste0(r, ".", r, "_", e)
      p <- sets[[r]][[key]]
      if (is.null(p)) p <- unclass(one(r, e))[[key]]
      out[[key]] <- p
    }
  }
  structure(out, class = "frmtmb_conditional_effects")
}

#' The raw points in brms's `points` layout: the effect columns, the
#' response as `resp__`, `cond__` where the points are split, then
#' `effect1__` and `effect2__`. A ported script reads this attribute by
#' name and counts its rows.
#'
#' @noRd
ce_points_brms <- function(pts, ev) {
  if (is.null(pts)) return(NULL)
  out <- stats::setNames(list(pts$x), ev[1L])
  if (length(ev) == 2L) out[[ev[2L]]] <- pts$grp
  out$resp__ <- pts$y
  if (!is.null(pts[["cond__"]])) out$cond__ <- pts$cond__
  out$effect1__ <- pts$x
  if (length(ev) == 2L) out$effect2__ <- pts$grp
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}

#' A distance argument of brms's (`select_points`, `too_far`): one
#' number of at least zero, zero meaning off.
#'
#' @noRd
ce_check_distance <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
    frm_stop("`", arg, "` must be one number of at least 0, not ",
             arg_desc(x), call. = FALSE)
  }
  invisible(x)
}

#' brms's refusal of spaghetti on a surface, raised where brms raises it:
#' only for an effect whose first predictor is numeric, since that is
#' the only effect spaghetti would draw.
#'
#' @noRd
ce_spaghetti_check <- function(spaghetti, surface, grids, base) {
  if (!spaghetti || !surface) return(invisible(NULL))
  first_num <- vapply(grids, function(g) {
    is.numeric(base[[g$ev[1L]]])
  }, NA)
  if (any(first_num)) {
    frm_stop("Cannot use 'spaghetti' and 'surface' at the same time.",
             call. = FALSE)
  }
  invisible(NULL)
}

#' The Wald band of a nonlinear predictor on its link scale: the delta
#' method through the Jacobian [frm_lp_basis()] tapes, the same variance
#' `A V A'` a linear predictor's `se.fit` is, plus the variance that is
#' not coefficient uncertainty.
#'
#' @noRd
ce_nl_link_se <- function(x, nd, dpar, resp, re_formula) {
  # asked of the DISPLAYED predictor alone: a new group that only
  # another parameter reads (sigma ~ (1 | g) under a nonlinear mu) puts
  # no variance through this body
  lb <- tryCatch(
    frm_lp_basis(x, newdata = nd, dpar = dpar, resp = resp,
                 re_formula = re_formula),
    frmtmb_new_levels = function(e) {
      frm_stop("conditional_effects() has no Wald band for a nonlinear ",
               "predictor at a new group: ", e$what, ". A ",
               "new level contributes its block's marginal variance, and ",
               "how that variance passes through the nonlinear body has ",
               "not been measured. Use band = \"boot\", which draws the ",
               "group's effects per refit, or set the group in conditions ",
               "to a level the fit saw", call. = FALSE)
    })
  se <- sqrt(pmax(rowSums((lb$A %*% lb$V) * lb$A), 0) + lb$extra_var)
  se[lb$nonest] <- NA_real_
  se[lb$se_nonest] <- NaN
  se_pred_warn(lb$se_nonest)
  list(fit = as.vector(lb$eta), se.fit = se)
}

#' @rdname conditional_effects
#' @exportS3Method brms::conditional_effects
#' @export
conditional_effects.frmtmb_fit <- function(x, effects = NULL, resp = NULL,
                                           dpar = NULL, resolution = 100,
                                           prob = 0.95,
                                           method = c("epred", "predict"),
                                           band = c("wald", "profile",
                                                    "boot"),
                                           re_formula = NA,
                                           ndraws = 400, boot = NULL,
                                           profile_points = 25,
                                           seed = NULL,
                                           conditions = NULL,
                                           surface = FALSE,
                                           spaghetti = FALSE,
                                           select_points = 0, too_far = 0,
                                           data = NULL,
                                           int_conditions = NULL,
                                           categorical = NULL, ...) {
  method <- ce_method(method)
  band <- frm_match_arg(band)
  # the predictive band is drawn at sigma's value, and a dpar display
  # can be sigma itself
  if (identical(method, "predict")) {
    autocor_check_fit(x)
  } else {
    autocor_check_dpar(x, dpar)
  }
  # prob becomes a normal quantile that RECYCLES along the grid, so a
  # length-2 prob drew a band whose coverage alternated point by point.
  # A length-2 resolution silently used only its first element.
  check_probability(prob, "prob")
  check_count(resolution, "resolution", min = 1L)
  check_count(ndraws, "ndraws", min = 1L)
  check_count(profile_points, "profile_points", min = 1L)
  check_flag(surface, "surface")
  check_flag(spaghetti, "spaghetti")
  ce_check_distance(select_points, "select_points")
  ce_check_distance(too_far, "too_far")
  # brms's default for both is NULL, which a ported call may spell out
  conditions <- conditions %||% list()
  int_conditions <- int_conditions %||% list()
  check_named_list(conditions, "conditions", "conditions = list(z = 0)")
  check_named_list(int_conditions, "int_conditions",
                   "int_conditions = list(z = c(-1, 0, 1))")
  dots <- list(...)
  re_formula <- ce_re_formula(re_formula, dots)
  # the dots used to go straight to predict(), so an argument this
  # function does not know was reported against a function the user
  # never called - and only on the branches that forward, which left
  # the ordinal display discarding arguments in silence
  allow_new_levels <- ce_dots(dots)
  # read on every band, so a misspelled rule, or one a band cannot
  # honor, is refused where it is not used too, as an unknown argument is
  snl <- ce_snl_fit(dots, band)
  pop_level <- !inherits(re_formula, "formula") &&
    length(re_formula) == 1L && is.na(re_formula)
  mv <- length(x$spec$responses) > 1L
  # a univariate model does not read `resp`, as in brms
  if (!mv) resp <- NULL
  if (mv && length(resp) != 1L) {
    # brms's layout: one panel set per response, in the order asked
    want <- brms_validate_resp(x, if (length(resp)) resp)
    if (length(resp) && anyDuplicated(resp)) {
      frm_stop("`resp` names the response '", resp[anyDuplicated(resp)],
               "' twice. Name each response once", call. = FALSE)
    }
    return(ce_by_response(want, effects = effects, function(r, effects) {
      conditional_effects(x, effects = effects, resp = r, dpar = dpar,
                          resolution = resolution, prob = prob,
                          method = method, band = band,
                          re_formula = re_formula, ndraws = ndraws,
                          boot = boot, profile_points = profile_points,
                          seed = seed, conditions = conditions,
                          surface = surface, spaghetti = spaghetti,
                          select_points = select_points, too_far = too_far,
                          data = data, int_conditions = int_conditions,
                          categorical = categorical, ...)
    }))
  }
  if (mv) brms_validate_resp(x, resp)
  resp <- resp %||% names(x$spec$responses)[1L]
  rspec <- x$spec$responses[[resp]]
  ce_structure_check(rspec)
  # brms drops every autocorrelation term here (incl_autocor = FALSE):
  # a grid has no response for a cov = FALSE term to regress on, and a
  # covariance term's rows are not the grid's. The cov = FALSE and
  # registered terms leave the frame; a cov = TRUE ar(), ma(), arma(),
  # cosy() or unstr() term stays in it, but the grid never reads it, so
  # method = "predict" draws each grid point at the dpar sigma, which
  # under ar(), ma() and arma() is the innovation sd, as brms draws it
  x <- autocor_cond_strip(x)
  # a per-category effect display is on the CATEGORIES, not the latent
  # scale; naming a dpar explicitly is the way back to the predictor
  kind <- ce_display_kind(rspec, dpar, categorical, method)
  categorical <- identical(kind, "cats")
  cats_mean <- identical(kind, "cats_mean")
  # the delta method for a category probability runs through the ordinal
  # THRESHOLDS (ord_prob_se); a nominal family has none, so its bands
  # come from refits until someone writes that Jacobian
  # a simplex family's category means are its fitted() values, whose
  # delta-method standard error differences the whole mean
  if (categorical && band != "boot" &&
      !identical(rspec$family[["type"]], "ordinal") &&
      !ce_fitted_bands(rspec$family)) {
    frm_stop("conditional_effects() has no analytic standard error for the ",
             "category probabilities of family '", rspec$family[["family"]],
             "': the delta method it uses is written for ordinal thresholds. ",
             "Use band = \"boot\"", call. = FALSE,
             package = frm_family_package(rspec$family))
  }
  if (band != "wald" && method == "predict") {
    frm_stop("band = \"", band, "\" does not apply to method = \"predict\": ",
             "a prediction interval is already a quantile of simulated ",
             "responses, not a Wald band, and adding parameter uncertainty ",
             "to it twice is not an interval for anything. Use ",
             "method = \"epred\"", call. = FALSE)
  }
  # properties of the FAMILY, so they are settled before any grid is
  # built: raised from inside the loop they arrived after the point
  # estimate had already been computed, and a family whose expected
  # response is not one number per row died there on a replacement
  # length instead
  if (method == "predict") ce_predict_family_check(rspec)
  dpar_given <- !is.null(dpar)
  dpar <- dpar %||% if ("mu" %in% names(rspec$dpars)) "mu" else
    rspec$primary_dpars[1]
  lp <- find_linpred(x, resp, dpar)
  # the display quantity when no dpar is named and the family's mean is
  # not the inverse link of mu: the EXPECTED RESPONSE, which is what
  # method = "epred" has always been documented to draw and what
  # fitted() and frm_linpred(type = "response") return. Taking the estimate
  # from the mu predictor alone plotted (1 - zi) times too little on a
  # zero-inflated fit and a sign-changing error on a hurdle one.
  pred_dpar <- ce_pred_dpar(rspec, dpar, dpar_given, categorical,
                            cats_mean)
  # `dpar` is resolved by now, so NULL here means, and only means, that
  # the display quantity is the expected response
  mean_display <- is.null(pred_dpar)
  # a dpar whose RESPONSE scale is not its own link inverse (a
  # mixture's mixing weight, which is a softmax over the component
  # predictors) is displayed on that scale, not on the predictor the
  # band happens to be computed from
  hook <- if (!categorical && !cats_mean) {
    dpar_report_hook(rspec$family, dpar, rspec)
  }
  if (band == "profile") {
    ce_profile_check(x, rspec, lp, dpar_given, categorical || cats_mean)
    if (!pop_level) {
      frm_stop("band = \"profile\" draws its band over the OUTER ",
               "parameters, so it exists only for the population-level ",
               "curve (re_formula = NA). Use band = \"wald\" or ",
               "\"boot\" to condition on random effects", call. = FALSE)
    }
  }
  if ((categorical || cats_mean) && !pop_level &&
      identical(rspec$family[["type"]], "ordinal") && band != "boot") {
    frm_stop("the ordinal per-category delta method is written for the ",
             "population-level curve; with re_formula use band = ",
             "\"boot\", or ask for dpar = \"mu\"", call. = FALSE)
  }
  # a nonlinear predictor's Wald band is the delta method through the
  # Jacobian frm_lp_basis() tapes. That Jacobian is of ONE predictor, so
  # a display that runs through several (the expected response of a
  # zero-inflated family, a reported mixing weight) has no band from it
  # and still needs refits. An ordinal family's categories run through
  # the one latent predictor, and ord_prob_se() reads that Jacobian. The
  # refusal names only what this family takes: method = "predict" has no
  # meaning on a category
  nl <- !is.null(lp[["nl_body"]])
  ord_one <- identical(rspec$family[["type"]], "ordinal") &&
    is.null(rspec$family[["mix"]])
  if (nl && band == "wald" && method != "predict" && !ord_one &&
      (mean_display || !is.null(hook) || categorical || cats_mean)) {
    frm_stop("conditional_effects() has no Wald band for this display of a ",
             "nonlinear predictor: the delta method differentiates one ",
             "predictor, and this display runs through several. Use ",
             "band = \"boot\", which refits instead of differentiating, ",
             if (!categorical && !cats_mean) {
               paste0("method = \"predict\", whose band is a quantile of ",
                      "simulated responses, ")
             },
             "or display the predictor itself with dpar = \"", dpar, "\"",
             call. = FALSE)
  }
  # every grid of the call is built before any band is: one bootstrap
  # covers all of them, which is the whole point of doing it here rather
  # than per effect
  # re_formula = NULL keeps the random effects, and the frequentist
  # answer for "the group this curve belongs to" is a NEW one: its
  # modes are zero, so the curve is the population one and the band
  # carries the random-effect variance on top (lp_extra_var() adds it
  # for an unobserved level). brms draws a new group's effects per
  # posterior draw instead, which is the paradigm difference; what
  # frmtmb did before was to take the FIRST OBSERVED level silently.
  # A grouping variable the grid sets (in `conditions` or as an effect)
  # keeps its value, and ce_level_plan() decides per row and per block
  # whether that value is a level the fit saw.
  na_vars <- ce_na_vars(x, pop_level)
  gb <- ce_grids_build(x, rspec, lp, effects, resp, dpar, resolution,
                       conditions, data, int_conditions, na_vars,
                       surface = surface, too_far = too_far,
                       re_formula = re_formula)
  base <- gb$base
  effects <- gb$effects
  cond_sets <- gb$cond_sets
  grids <- gb$grids
  ce_spaghetti_check(spaghetti, surface, grids, base)
  if (spaghetti && band != "boot") {
    frm_stop("spaghetti = TRUE draws one curve per draw, and with band = \"",
             band, "\" a maximum-likelihood fit has only its estimate. Use ",
             "band = \"boot\", whose refits give one curve each, or draw ",
             "from the posterior with frmtmb.sample::frm_sample()",
             call. = FALSE)
  }
  if (band == "profile" && too_far > 0 &&
      any(vapply(grids, function(g) isTRUE(g$surface), NA))) {
    frm_stop("band = \"profile\" interpolates along the first predictor, ",
             "and too_far removes points from that line. Use band = ",
             "\"wald\" or \"boot\", or too_far = 0", call. = FALSE)
  }
  # brms predicts every conditional-effects grid with allow_new_levels =
  # TRUE: a row whose group is unset or unseen reads a new level, and
  # that is an answer, not an error
  # a display holds a me(gr = ) group at NA, a new level per row
  anl <- allow_new_levels || !pop_level || ce_me_grouped(x)
  picks <- if (!pop_level && identical(snl, "old_levels")) {
    # a reused bootstrap's draws read the levels its own call picked
    if (inherits(boot, "frmtmb_boot")) boot$ce_picks else {
      if (!is.null(seed)) set.seed(seed)
      ce_old_picks(x, grids, resp)
    }
  }
  z <- stats::qnorm(1 - (1 - prob) / 2)
  bd <- if (band == "boot") {
    # a new level's effects are DRAWN per replicate rather than left at
    # their zero modes; without that the interval collapsed onto the
    # population one while the frame's grouping column claimed otherwise
    plan <- if (!pop_level) {
      ce_level_plan(x, grids, base, re_formula, snl)
    }
    ce_boot_draws(x, grids, categorical, resp, pred_dpar, boot, seed,
                  re_formula, anl, plan, picks)
  }
  pfail <- c(0L, 0L)
  # grid points whose band the link's domain does not reach, counted
  # across every effect so that the report is one warning and not one
  # per panel
  bfail <- c(0L, 0L)
  blink <- NULL

  dfs_by_eff <- list()
  draws_by_eff <- list()
  for (gi in seq_along(grids)) {
    g <- grids[[gi]]
    ev <- g$ev
    nd <- g$nd
    n <- g$n
    ci <- g$ci
    cset <- g$cset
    if (!is.null(picks)) x[["new_level_pick"]] <- picks[[gi]]
    bcols <- if (band == "boot") {
      bd$bs$t[, bd$offsets[gi] + seq_len(bd$lens[gi]), drop = FALSE]
    }
    # brms's frame always carries cond__, with one level when there is
    # one condition set: its own plot() facets on the column, so a
    # ported faceting call needs it there rather than only when
    # conditions = was passed
    clev <- names(cond_sets) %||% as.character(seq_along(cond_sets))
    cond <- factor(clev[ci], levels = clev)
    if (categorical) {
      if (identical(rspec$family[["type"]], "ordinal")) {
        ed <- lp_eta_or_body(x, lp, nd, !pop_level, anl)
        ps <- ord_prob_se(x, rspec, lp, ed, nd, !pop_level,
                          allow_new_levels = anl)
      } else if (ce_fitted_bands(rspec$family) && band != "boot") {
        # the category means and their standard errors are fitted()'s,
        # which is also where logistic_normal() is refused in brms's
        # words: its mean has no closed form
        f <- fitted(x, newdata = nd, re_formula = re_formula, resp = resp,
                    allow_new_levels = anl)
        # the categories as fitted() names its layers, P(Y = k)
        cats <- sub("^P[(]Y = (.*)[)]$", "\\1", dimnames(f)[[3L]])
        ps <- list(P = matrix(f[, "Estimate", ], nrow(f),
                              dimnames = list(NULL, cats)),
                   se = matrix(f[, "Est.Error", ], nrow(f)))
      } else {
        # a nominal family has no thresholds, so the ordinal delta
        # method does not apply; under band = "boot" (the only band
        # allowed here) the draws supply the se and the bounds
        P <- frm_linpred(x, newdata = nd, type = "response", resp = resp,
                         re_formula = re_formula, allow_new_levels = anl)
        ps <- list(P = P, se = matrix(NA_real_, nrow(P), ncol(P)))
      }
      cats <- colnames(ps$P)
      qb <- if (band != "boot") {
        ce_cat_draw_band(x, nd, re_formula, resp, anl, prob, length(cats))
      }
      df <- do.call(rbind, lapply(seq_along(cats), function(k) {
        d <- ce_frame(nd, ev, g$v2, cond,
                      cats = factor(cats[k], levels = cats))
        pk <- ps$P[, k]
        sk <- ps$se[, k]
        d$estimate__ <- pk
        d$se__ <- sk
        # the band is a Wald interval on the LOGIT of the probability:
        # on the probability scale itself it would leave [0, 1] near a
        # category that is nearly certain or nearly impossible
        sl <- sk / pmax(pk * (1 - pk), .Machine$double.eps)
        d$lower__ <- stats::plogis(stats::qlogis(pk) - z * sl)
        d$upper__ <- stats::plogis(stats::qlogis(pk) + z * sl)
        if (!is.null(qb)) {
          d$lower__ <- qb$lower[, k]
          d$upper__ <- qb$upper[, k]
        }
        d
      }))
    } else if (cats_mean) {
      # brms's ordinal default: the expected CATEGORY NUMBER,
      # sum_k k p_k. One quantity per row, so its delta-method standard
      # error is the per-category one with the same category weights
      # applied to the gradient before the quadratic form. The weights
      # are the category codes, so a hurdle family's 0 scores 0; brms
      # weights by column position and reads one higher there.
      ed <- lp_eta_or_body(x, lp, nd, !pop_level, anl)
      ps <- ord_prob_se(x, rspec, lp, ed, nd, !pop_level,
                        weights = ordinal_codes(x, rspec$resp_name),
                        allow_new_levels = anl)
      df <- ce_frame(nd, ev, g$v2, cond, surface = isTRUE(g$surface))
      df$estimate__ <- as.vector(ps$P)
      df$se__ <- as.vector(ps$se)
      df$lower__ <- df$estimate__ - z * df$se__
      df$upper__ <- df$estimate__ + z * df$se__
    } else {
      df <- ce_frame(nd, ev, g$v2, cond, surface = isTRUE(g$surface))
      if (band == "boot" || method == "predict") {
        # the draws (or simulated responses) are the band AND the
        # standard error here, so the delta method is not asked for:
        # that is what lets a nonlinear predictor, which has no
        # analytic se, reach a band at all
        df$estimate__ <- as.vector(frm_linpred(x, newdata = nd,
                                               type = "response",
                                               dpar = pred_dpar,
                                               resp = resp,
                                               re_formula = re_formula,
                                               allow_new_levels = anl))
        df$se__ <- NA_real_
        df$lower__ <- NA_real_
        df$upper__ <- NA_real_
      } else if (mean_display || !is.null(hook)) {
        if (mean_display) {
          # the mean runs through the addition terms as well as the
          # dpars, so a term the grid cannot evaluate is refused here,
          # with the message method = "predict" uses
          ce_aterms(rspec, nd, n)
        }
        # the expected response (or the reported dpar) and ITS standard
        # error: for the mean the delta method runs over every dpar's
        # linear predictor jointly (predict_mean_se()), so the
        # cross-dpar covariances are in the band rather than dropped
        p <- frm_linpred(x, newdata = nd, type = "response",
                         dpar = pred_dpar, resp = resp,
                         re_formula = re_formula, se.fit = TRUE,
                         allow_new_levels = anl)
        # a reported probability gets a logit band, which cannot leave
        # (0, 1); anything else keeps the predictor's own link
        bl <- if (!is.null(hook) && all(is.finite(p$fit)) &&
                    all(p$fit > 0 & p$fit < 1)) {
          get_link("logit")
        } else {
          lp[["link"]]
        }
        # a mean no link inverse gives, on an identity link: lognormal()'s
        # exp(mu + sigma^2 / 2), whose band lives on the log
        if (mean_display && identical(bl[["name"]], "identity") &&
              !mean_is_mu(rspec$family) && all(p$fit > 0, na.rm = TRUE)) {
          bl <- get_link("log")
        }
        bs <- ce_band_scale(bl, p$fit)
        df$estimate__ <- p$fit
        # on the displayed scale, as brms's MAD of its draws is: on the
        # band's scale it read 0.027 where this reads 0.045 on a lognormal
        df$se__ <- p$se.fit
        # abs(): a decreasing link (1/mu) has a negative derivative,
        # and a standard error is not negative
        se_t <- p$se.fit / abs(bs$dm)
        be <- ce_band_ends(bs$inv, bs$t - z * se_t, bs$t + z * se_t, bs$dm)
        df$lower__ <- be$lower
        df$upper__ <- be$upper
        bfail <- bfail + c(be$outside, length(be$lower))
        blink <- blink %||% bl[["name"]]
        df <- ce_me_band(df, x, nd, re_formula, resp, pred_dpar, anl, prob)
      } else {
        p <- if (nl) {
          ce_nl_link_se(x, nd, dpar, resp, re_formula)
        } else {
          frm_linpred(x, newdata = nd, type = "link", dpar = dpar,
                      resp = resp, re_formula = re_formula,
                      se.fit = TRUE, allow_new_levels = anl)
        }
        lk <- dpar_response_link(rspec, lp, dpar)
        df$estimate__ <- lk$linkinv(p$fit)
        # on the displayed scale, as brms's MAD of its draws is: on the
        # link scale it read 2.1 times this on a lognormal's sigma
        df$se__ <- p$se.fit * abs(lk$mu_eta(p$fit))
        be <- ce_band_ends(lk$linkinv, p$fit - z * p$se.fit,
                           p$fit + z * p$se.fit, lk$mu_eta(p$fit))
        df$lower__ <- be$lower
        df$upper__ <- be$upper
        bfail <- bfail + c(be$outside, length(be$lower))
        blink <- blink %||% lk[["name"]]
        df <- ce_me_band(df, x, nd, re_formula, resp, dpar, anl, prob)
      }
      if (method == "predict") {
        fam <- rspec$family
        # the NATURAL scale, which is the one the density and the
        # simulator consume: a mixture's theta reports as a softmax
        # probability on the response scale and would reach log_pi()
        # already normalized
        dpv <- dpars_natural(x, rspec, nd, re_formula, anl)
        avc <- ce_aterms(rspec, nd, n)
        # sim_response(), not fam$sim(): trunc() bounds are respected by
        # rejection, as everywhere else responses are drawn
        # a grid row of a me() term has no latent value: a replicate draws
        # one from normal(x, sdx), as predict() does (me_newdata_value())
        me_rows <- any(vapply(x$frame[["linpreds"]], function(l) {
          identical(l[["resp"]], rspec$resp_name) && length(l[["me"]]) > 0L
        }, NA))
        sims <- replicate(ndraws, {
          dpr <- if (me_rows) {
            xd <- x
            xd[["me_draw"]] <- new.env(parent = emptyenv())
            dpars_natural(xd, rspec, nd, re_formula, anl)
          } else {
            dpv
          }
          sim_response(fam, dpr, avc, n, extra = fit_extras(x, rspec$resp_name))
        })
        # the point estimate is the median of the same simulated
        # responses the band is a quantile band of, as brms's estimate__
        # is the median of its predictive draws (posterior_summary(robust
        # = TRUE)): on the response scale the band lives on, a whole
        # count for a discrete family (with an odd ndraws), inside the
        # bounds of a truncated one
        df$estimate__ <- apply(sims, 1, stats::quantile, 0.5)
        df$lower__ <- apply(sims, 1, stats::quantile, (1 - prob) / 2)
        df$upper__ <- apply(sims, 1, stats::quantile, 1 - (1 - prob) / 2)
        df$se__ <- apply(sims, 1, stats::sd)
      }
    }
    # the estimate is the fit's; only the band changes with `band`
    if (band == "boot") {
      df$lower__ <- ce_pctl(bcols, (1 - prob) / 2)
      df$upper__ <- ce_pctl(bcols, 1 - (1 - prob) / 2)
      df$se__ <- apply(bcols, 2, function(v) {
        if (sum(is.finite(v)) < 2L) NA_real_ else stats::sd(v, na.rm = TRUE)
      })
    } else if (band == "profile") {
      pci <- ce_profile_eta_ci(x, lp, nd, g$v1, g$n1, g$n2, prob,
                               profile_points)
      # the link is monotone but not necessarily increasing (inverse,
      # 1/mu^2), so the endpoints are ordered after the transform
      be <- ce_band_ends(lp[["link"]]$linkinv, pci$lower, pci$upper,
                         lp[["link"]]$mu_eta(pci$lower))
      df$lower__ <- be$lower
      df$upper__ <- be$upper
      bfail <- bfail + c(be$outside, length(be$lower))
      blink <- blink %||% lp[["link"]][["name"]]
      pfail <- pfail + c(pci$fails, pci$tried)
    }
    dfs_by_eff[[g$eff]] <- c(dfs_by_eff[[g$eff]], list(df))
    if (spaghetti) {
      draws_by_eff[[g$eff]] <- c(draws_by_eff[[g$eff]], list(bcols))
    }
  }
  if (pfail[1L] > 0L) {
    frm_warning("band = \"profile\": the likelihood-root search did not ",
                "converge at ", pfail[1L], " of ", pfail[2L],
                " profiled grid point(s); their bounds are NA",
                call. = FALSE)
  }
  if (bfail[1L] > 0L) {
    frm_warning("The '", blink %||% "?", "' link does not reach the band at ",
                bfail[1L], " of ", bfail[2L], " grid point(s): the interval ",
                "runs past the link's domain, so that bound is NA rather ",
                "than a number", call. = FALSE)
  }

  out <- ce_finalize(dfs_by_eff, effects, rspec, resp, dpar, band, base,
                     categorical, cond_sets, gb$groups, categorical,
                     select_points = select_points,
                     pred_vars = gb$pred_vars,
                     draws_by_eff = if (spaghetti) draws_by_eff,
                     resp_prefix = mv)
  # the bootstrap rides along so a second call can reuse it: refits are
  # the expensive part and nobody should pay for them twice
  if (!is.null(bd)) attr(out, "boot") <- bd$bs
  attr(out, "pool_scale") <- ce_pool_scale(band, method, categorical,
                                           cats_mean, hook, rspec, lp, blink)
  out
}

#' The scale on which a Wald band of `conditional_effects()` is
#' symmetric, which is where `conditional_effects()` of a
#' `frm_multiple()` result pools the imputations by Rubin's rules.
#'
#' `link` maps `estimate__` to that scale, and `se_on` says whether
#' `se__` is already on it (`"link"`, the expected category number) or
#' on the displayed scale (`"response"`, every other display). `NULL`
#' where the band is not a Wald band of one
#' transform per call: a bootstrap or profile band, a predictive
#' interval, and a reported dpar whose band scale is chosen grid by
#' grid.
#'
#' @noRd
ce_pool_scale <- function(band, method, categorical, cats_mean, hook,
                          rspec, lp, blink = NULL) {
  if (band != "wald" || method == "predict" || !is.null(hook)) return(NULL)
  if (categorical) {
    if (!identical(rspec$family[["type"]], "ordinal")) return(NULL)
    return(list(link = get_link("logit"), se_on = "response"))
  }
  if (cats_mean) return(list(link = get_link("identity"), se_on = "link"))
  # the band's own scale, which on a mean no link inverse gives (lognormal's)
  # is the log and not the predictor's link
  link <- if (!is.null(blink) && !identical(blink, lp[["link"]][["name"]])) {
    tryCatch(get_link(blink), error = function(e) NULL)
  }
  list(link = link %||% lp[["link"]], se_on = "response")
}

#' Pointwise percentile of a matrix of bootstrap draws (in rows), NA
#' where a column has no usable draw rather than an error out of
#' `quantile()`.
#'
#' The percentile is the draw of rank `p (B + 1)`, as `boot::boot.ci()`
#' reads it: a new draw falls below that one with probability `p`. R's
#' default rank, `1 + p (B - 1)`, lies further in. At 200 draws its 95
#' percent band holds a new draw 94.1 percent of the time, and it
#' covered an observed level's mean 1.0 to 1.3 points of 100 less often
#' on poisson and bernoulli models of 20 groups of 5.
#'
#' @noRd
ce_pctl <- function(m, p) {
  apply(m, 2, function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) NA_real_ else unname(stats::quantile(v, p, type = 6L))
  })
}

#' @export
print.frmtmb_conditional_effects <- function(x, ...) {
  plot(x, ...)
  invisible(x)
}

#' Plot conditional effects
#'
#' Draws the displays of a [conditional_effects()] or
#' [conditional_smooths()] result, one page per effect, with base
#' graphics. The method takes the arguments of brms's
#' `plot.brms_conditional_effects()`, in brms's order.
#'
#' @section What `plot = FALSE` returns:
#' brms returns a list of ggplot objects, one per effect, and draws them
#' unless `plot = FALSE`. frmtmb draws with base graphics and does not
#' depend on ggplot2, so it cannot return ggplot objects. It returns the
#' closest thing base graphics has: a list of `frmtmb_ce_plot` objects,
#' one per effect and named as the effects are. Each object holds the
#' effect's data frame and the settings of the call. Printing or
#' plotting one draws it, as printing a ggplot object draws it. The
#' objects cannot be extended with `+` the way a ggplot object can. The
#' list is returned invisibly whether or not the call draws, as brms
#' returns its list.
#'
#' @section The layer arguments:
#' brms passes `line_args`, `cat_args`, `errorbar_args`,
#' `surface_args`, `spaghetti_args`, `point_args`, `rug_args` and
#' `facet_args` to the ggplot2 layer that draws each part. This method
#' translates each element that has a base-graphics counterpart and
#' ignores the rest with one warning that names them:
#'
#' * `colour` (or `color`, `col`), `fill`, `alpha`, `linewidth` (or
#'   `lwd`), `linetype` (or `lty`), `shape` (or `pch`) and `size` are
#'   translated. `size` is the point size (`cex`) for points and the
#'   line width for lines. In `line_args`, `fill` and `alpha` color the
#'   band, as they color the ribbon of brms's `geom_smooth()`.
#' * `width` in `errorbar_args` is the width of the error-bar caps in
#'   units of the axis, as in ggplot2. `width` in `point_args` spreads
#'   the observations horizontally by up to that much on either side.
#' * `sides` in `rug_args` picks the axis the rug is on: `"b"` (the
#'   default) or `"t"`. The rug marks values of the horizontal axis, so
#'   `"l"` and `"r"` draw nothing, as in brms.
#' * `bins` in `surface_args` is the number of contour levels.
#' * `ncol`, `nrow` and `scales` in `facet_args` lay out the panels of a
#'   display with several conditions. `scales = "free"` or `"free_y"`
#'   gives each panel its own vertical range.
#'
#' As in brms, `mapping`, `data` and `inherit.aes` cannot be set, and
#' each list must be named.
#'
#' @param x A `frmtmb_conditional_effects` object, or one `frmtmb_ce_plot`
#'   for the print and plot methods of a plot object.
#' @param ncol Number of panel columns for a display with several
#'   conditions. The default lays the panels out roughly square.
#' @param points If `TRUE`, draw the observations over the curves. Not
#'   allowed for a [conditional_smooths()] result, whose curves are not
#'   on the response scale.
#' @param rug If `TRUE`, draw a rug of the observed values of the
#'   varied predictor along the horizontal axis, for a numeric
#'   predictor.
#' @param mean If `FALSE`, omit the estimate line where the effect
#'   carries spaghetti curves. Without spaghetti the line is always
#'   drawn, as in brms.
#' @param jitter_width Deprecated in brms in favor of
#'   `point_args = list(width = )`, and it warns here as it warns there.
#'   A non-zero value spreads the observations horizontally.
#' @param stype How a surface (`conditional_effects(surface = TRUE)`) is
#'   drawn: `"contour"` (default) draws colored contour lines,
#'   `"raster"` draws a colored image.
#' @param line_args,cat_args,errorbar_args,surface_args Named lists of
#'   settings for each part of the display; see the section on the
#'   layer arguments.
#' @param spaghetti_args,point_args,rug_args,facet_args Named lists of
#'   settings for each part of the display, as the four above.
#' @param theme brms's ggplot2 theme. `NULL` (the default) changes
#'   nothing. A ggplot2 theme object has no meaning for base graphics:
#'   it is not applied, and a warning says so. Use [graphics::par()]
#'   instead. Anything else is an error, as in brms.
#' @param ask If `TRUE` (the default), prompt before each new page after
#'   the first on an interactive device. `NULL`, the default before
#'   this version, is taken as `TRUE`.
#' @param plot If `FALSE`, return the plot objects without drawing
#'   them.
#' @param ... `do_plot`, brms's deprecated name for `plot`, is accepted
#'   with brms's warning. Base graphical parameters (`col`, `main`,
#'   ...) are accepted, as every `plot()` method must accept them, and
#'   ignored with a warning that names them. Any other argument is an
#'   error that names it.
#' @return A named list of `frmtmb_ce_plot` objects, invisibly.
#' @seealso [conditional_effects()], [conditional_smooths()]
#' @examples
#' set.seed(5)
#' dd <- data.frame(x = rnorm(120), f = factor(rep(c("a", "b"), 60)))
#' dd$y <- rnorm(120, 1 + 0.5 * dd$x + (dd$f == "b"), 1)
#' fit <- frm(bf(y ~ x * f), family = gaussian(), data = dd)
#' ce <- conditional_effects(fit, effects = c("x", "f"))
#' plot(ce, points = TRUE, rug = TRUE, ask = FALSE)
#' # the plot objects, drawn one at a time
#' p <- plot(ce, plot = FALSE)
#' names(p)
#' p$x
#' @export
plot.frmtmb_conditional_effects <- function(x, ncol = NULL,
                                            points = FALSE, rug = FALSE,
                                            mean = TRUE, jitter_width = 0,
                                            stype = c("contour", "raster"),
                                            line_args = list(),
                                            cat_args = list(),
                                            errorbar_args = list(),
                                            surface_args = list(),
                                            spaghetti_args = list(),
                                            point_args = list(),
                                            rug_args = list(),
                                            facet_args = list(),
                                            theme = NULL, ask = TRUE,
                                            plot = TRUE, ...) {
  plot <- ce_do_plot(plot, ...)
  frm_check_dots(..., .hidden = "do_plot")
  ce_plot_ignored(...)
  stype <- frm_match_arg(stype)
  if (!is.null(ncol)) check_count(ncol, "ncol", min = 1L)
  check_flag(points, "points")
  check_flag(rug, "rug")
  check_flag(mean, "mean")
  # NULL, the default of 0.66.0, asks as brms's TRUE does
  if (is.null(ask)) ask <- TRUE
  check_flag(ask, "ask")
  check_flag(plot, "plot")
  if (points && isTRUE(attr(x, "smooths_only"))) {
    frm_stop("Argument 'points' is invalid for objects returned by ",
             "'conditional_smooths'.", call. = FALSE)
  }
  if (!is.numeric(jitter_width) || length(jitter_width) != 1L ||
      !is.finite(jitter_width) || jitter_width < 0) {
    frm_stop("`jitter_width` must be one number of at least 0, not ",
             arg_desc(jitter_width), call. = FALSE)
  }
  if (jitter_width != 0) {
    frm_warning("'jitter_width' is deprecated. Please use ",
                "'point_args = list(width = <width>)' instead.",
                call. = FALSE)
  }
  ce_theme_check(theme)
  layers <- list(
    line_args = ce_gg_par(line_args, "line_args", "line"),
    cat_args = ce_gg_par(cat_args, "cat_args", "point"),
    errorbar_args = ce_gg_par(errorbar_args, "errorbar_args", "errorbar"),
    surface_args = ce_gg_par(surface_args, "surface_args", "surface"),
    spaghetti_args = ce_gg_par(spaghetti_args, "spaghetti_args", "line"),
    point_args = ce_gg_par(point_args, "point_args", "point"),
    rug_args = ce_gg_par(rug_args, "rug_args", "rug"),
    facet_args = ce_gg_par(facet_args, "facet_args", "facet")
  )
  ce_gg_ignored(layers)
  if (jitter_width != 0 && is.null(layers$point_args$width)) {
    layers$point_args$width <- jitter_width
  }
  # facet_args replaces ncol as brms's replace_args() replaces it
  if (is.null(layers$facet_args$ncol)) layers$facet_args$ncol <- ncol
  drawn <- setdiff(names(layers), "facet_args")
  o <- c(list(points = points, rug = rug, mean = mean, stype = stype,
              custom = any(lengths(layers[drawn]) > 0L) || rug || !mean ||
                !is.null(layers$facet_args$scales)),
         layers)
  plots <- stats::setNames(vector("list", length(x)), names(x))
  for (nm in names(x)) {
    df <- x[[nm]]
    if (points && is.null(attr(df, "points_df"))) {
      frm_message("points = TRUE: no observations to draw for effect '", nm,
                  "' (the display is per-category, on a non-mean ",
                  "distributional parameter, or the response is not a ",
                  "plain numeric column)")
    }
    plots[[nm]] <- structure(list(data = df, opts = o),
                             class = "frmtmb_ce_plot")
  }
  if (plot) {
    # brms's page rule: the first page never prompts, and `ask` governs
    # the pages after it. A condition set is a FACET, not a page, so
    # the prompt counts effects, not conditions
    oask <- grDevices::devAskNewPage(FALSE)
    on.exit(grDevices::devAskNewPage(oask), add = TRUE)
    for (i in seq_along(plots)) {
      ce_draw(plots[[i]])
      if (i == 1L) grDevices::devAskNewPage(ask)
    }
  }
  invisible(plots)
}

#' @rdname plot.frmtmb_conditional_effects
#' @export
print.frmtmb_ce_plot <- function(x, ...) {
  # printing a plot object draws it, so it takes the graphical
  # parameters plot() takes, and names them as ignored the same way
  frm_check_dots(..., .hidden = s3_contract_args[["plot"]])
  ce_plot_ignored(...)
  ce_draw(x)
  invisible(x)
}

#' @rdname plot.frmtmb_conditional_effects
#' @export
plot.frmtmb_ce_plot <- function(x, ...) {
  frm_check_dots(...)
  ce_plot_ignored(...)
  ce_draw(x)
  invisible(x)
}

#' Draw one plot object: a surface, a faceted page of condition sets, or
#' one panel.
#'
#' @noRd
ce_draw <- function(p) {
  df <- p[["data"]]
  o <- p[["opts"]]
  if (isTRUE(attr(df, "surface"))) {
    ce_plot_surface(df, o)
  } else if (!is.null(df$cond__) && length(unique(df$cond__)) > 1L) {
    ce_plot_facets(df, o)
  } else {
    ce_plot_one(df, o = o)
  }
  invisible(NULL)
}

#' brms's `plot` argument and its deprecated alias `do_plot`, which
#' brms's `use_alias()` accepts with a warning.
#'
#' @noRd
ce_do_plot <- function(plot, ...) {
  dots <- list(...)
  if (!"do_plot" %in% names(dots)) return(plot)
  frm_warning("Argument 'do_plot' is deprecated. Please use argument ",
              "'plot' instead.", call. = FALSE)
  dots[["do_plot"]]
}

#' The graphical parameters (`col`, `main`, `xlab`, `lwd`, ...) that
#' `frm_check_dots()` lets through, because every `plot()` method must
#' tolerate them, but that the drawing does not read. A setting the
#' caller asked for must not pass in silence, so they are named in a
#' warning, with where the setting does act.
#'
#' @noRd
ce_plot_ignored <- function(...) {
  nms <- ...names()
  nms <- setdiff(nms[!is.na(nms) & nzchar(nms)], "do_plot")
  if (length(nms)) {
    frm_warning("plot() ignores the graphical parameter(s) ",
                paste0("`", nms, "`", collapse = ", "), ": the display ",
                "sets its own. Use the *_args lists (line_args, ",
                "point_args, ...) or par() instead", call. = FALSE)
  }
  invisible(NULL)
}

#' brms's `theme` is a ggplot2 theme. Base graphics has no use for one,
#' so a theme is accepted with a warning rather than applied in silence;
#' anything else is brms's own error.
#'
#' @noRd
ce_theme_check <- function(theme) {
  if (is.null(theme)) return(invisible(NULL))
  if (inherits(theme, "theme")) {
    frm_warning("`theme` is a ggplot2 theme, and frmtmb draws with base ",
                "graphics, so it is not applied. Set graphical parameters ",
                "with par() instead", call. = FALSE)
    return(invisible(NULL))
  }
  frm_stop("Argument 'theme' should be a 'theme' object.", call. = FALSE)
}

#' Translate one of brms's ggplot2 layer-argument lists into base
#' graphical parameters.
#'
#' `kind` says which base call the list reaches, because ggplot2's
#' `size` is a point size for a point layer and a line width for a line
#' layer. Elements with no counterpart are kept in the `ignored`
#' attribute so that one warning can name all of them.
#'
#' @noRd
ce_gg_par <- function(args, arg, kind) {
  if (!is.list(args)) {
    frm_stop("`", arg, "` must be a named list, not ", arg_desc(args),
             call. = FALSE)
  }
  if (!length(args)) return(list())
  nms <- names(args)
  if (is.null(nms) || !all(nzchar(nms))) {
    frm_stop("Argument '", arg, "' must be named.", call. = FALSE)
  }
  fixed <- intersect(nms, c("mapping", "data", "inherit.aes"))
  if (length(fixed)) {
    frm_stop("Argument(s) ", paste(fixed, collapse = ", "),
             " cannot be replaced.", call. = FALSE)
  }
  common <- c(colour = "col", color = "col", col = "col", fill = "fill",
              alpha = "alpha", linewidth = "lwd", lwd = "lwd",
              linetype = "lty", lty = "lty", shape = "pch", pch = "pch",
              cex = "cex")
  extra <- switch(kind,
    point = c(size = "cex", width = "width"),
    line = c(size = "lwd"),
    errorbar = c(size = "lwd", width = "width"),
    rug = c(size = "lwd", sides = "sides"),
    surface = c(size = "lwd", bins = "bins"),
    facet = c(ncol = "ncol", nrow = "nrow", scales = "scales"))
  map <- if (identical(kind, "facet")) extra else c(common, extra)
  out <- list()
  ignored <- character(0)
  for (nm in nms) {
    to <- map[nm]
    if (is.na(to)) {
      ignored <- c(ignored, nm)
    } else {
      out[[to]] <- args[[nm]]
    }
  }
  if (identical(kind, "facet")) {
    if (!is.null(out$ncol)) check_count(out$ncol, "facet_args$ncol", 1L)
    if (!is.null(out$nrow)) check_count(out$nrow, "facet_args$nrow", 1L)
    sc <- c("fixed", "free", "free_x", "free_y")
    if (!is.null(out$scales) &&
        !(is.character(out$scales) && length(out$scales) == 1L &&
          out$scales %in% sc)) {
      frm_stop("facet_args$scales must be one of ",
               paste0("\"", sc, "\"", collapse = ", "), ", not ",
               arg_desc(out$scales), call. = FALSE)
    }
  }
  if (identical(kind, "rug") && !is.null(out$sides)) {
    s <- match(strsplit(as.character(out$sides), "")[[1L]],
               c("b", "l", "t", "r"))
    if (anyNA(s) || !length(s)) {
      frm_stop("rug_args$sides must be letters among \"b\", \"l\", \"t\" ",
               "and \"r\", not ", arg_desc(out$sides), call. = FALSE)
    }
    out$sides <- s
  }
  if (length(ignored)) attr(out, "ignored") <- paste0(arg, "$", ignored)
  out
}

#' One warning for every layer element the base-graphics translation
#' has no counterpart for: a setting the caller asked for and did not
#' get would otherwise pass in silence.
#'
#' @noRd
ce_gg_ignored <- function(layers) {
  ign <- unlist(lapply(layers, attr, "ignored"), use.names = FALSE)
  if (length(ign)) {
    frm_warning("plot() ignores ", paste(ign, collapse = ", "), ": brms ",
                "passes these to ggplot2, and frmtmb draws with base ",
                "graphics, which has no counterpart for them",
                call. = FALSE)
  }
  invisible(NULL)
}

#' A base color with a ggplot2 `alpha` applied, or the fallback when the
#' layer sets no color.
#'
#' @noRd
ce_col <- function(par, fallback, alpha = NULL) {
  col <- par$col %||% fallback
  a <- par$alpha %||% alpha
  if (is.null(a)) col else grDevices::adjustcolor(col, alpha.f = a)
}

#' Panel grid for a faceted display. brms hands `ncol` straight to
#' facet_wrap(), whose NULL default lays the panels out roughly square;
#' asking for more columns than there are panels only wastes the page,
#' so the request is capped. `nrow` alone sets the columns it implies.
#'
#' @noRd
ce_facet_layout <- function(n, ncol = NULL, nrow = NULL) {
  nc <- if (!is.null(ncol)) {
    min(as.integer(ncol), n)
  } else if (!is.null(nrow)) {
    ceiling(n / min(as.integer(nrow), n))
  } else {
    ceiling(sqrt(n))
  }
  nc <- max(1L, as.integer(nc))
  c(nrow = as.integer(ceiling(n / nc)), ncol = nc)
}

#' The drawing settings plot() passes down, at their defaults.
#'
#' @noRd
ce_plot_defaults <- function() {
  list(points = FALSE, rug = FALSE, mean = TRUE, stype = "contour",
       custom = FALSE, line_args = list(), cat_args = list(),
       errorbar_args = list(), surface_args = list(),
       spaghetti_args = list(), point_args = list(), rug_args = list(),
       facet_args = list())
}

#' The raw observations belonging to one condition. A points frame with
#' no `cond__` column was never split (no condition variable named a
#' column of the model data), so every panel draws all of it, which is
#' what brms's ggplot layer does when the point frame lacks the facet
#' variable.
#'
#' @noRd
ce_points_at <- function(pts, cv) {
  if (is.null(pts) || is.null(pts[["cond__"]])) return(pts)
  out <- pts[as.character(pts$cond__) == cv, , drop = FALSE]
  if (!nrow(out)) NULL else out
}

#' One page of small multiples, one panel per condition set. tinyplot
#' does the shared axes and the outer legend natively; without it the
#' fallback is a par(mfrow) grid of the same base panels, which is still
#' ONE page honoring `ncol`.
#'
#' The per-category ordinal display already spends its grouping slot on
#' the category and its panel slot on a second predictor, so it takes
#' the base grid rather than a second facet dimension. So does a call
#' that sets a layer argument, a rug or `mean = FALSE`: the tinyplot
#' layer has no slot for them, and dropping them would draw something
#' other than what was asked.
#'
#' @noRd
ce_plot_facets <- function(df, o = ce_plot_defaults()) {
  lv <- unique(as.character(df$cond__))
  lay <- ce_facet_layout(length(lv), o$facet_args$ncol, o$facet_args$nrow)
  pts <- if (o$points) attr(df, "points_df")
  # the tinyplot layer has no slot for one curve per draw, and dropping
  # them silently would hide what the caller asked to see
  if (!isTRUE(o$custom) && is.null(df[["cats__"]]) &&
      is.null(attr(df, "spaghetti")) &&
      requireNamespace("tinyplot", quietly = TRUE)) {
    ce_facet_tinyplot(df, lv, lay, pts)
  } else {
    ce_facet_base(df, lv, lay, o)
  }
  invisible(NULL)
}

#' @noRd
ce_facet_base <- function(df, lv, lay, o = ce_plot_defaults()) {
  pts <- if (o$points) attr(df, "points_df")
  # the panels share one scale unless facet_args asks for free scales: a
  # per-panel range would make curves of different heights look alike,
  # which is the opposite of what small multiples are for
  free <- isTRUE(o$facet_args$scales %in% c("free", "free_y"))
  ylim <- if (!free) {
    range(df$lower__, df$upper__, df$estimate__,
          attr(df, "spaghetti")$estimate__,
          if (!is.null(pts)) pts$y, na.rm = TRUE)
  }
  op <- graphics::par(mfrow = c(lay[["nrow"]], lay[["ncol"]]),
                      mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op), add = TRUE)
  for (cv in lv) {
    sub <- df[as.character(df$cond__) == cv, , drop = FALSE]
    for (a in c("effects", "response", "dpar", "spaghetti")) {
      attr(sub, a) <- attr(df, a)
    }
    attr(sub, "points_df") <- ce_points_at(pts, cv)
    ce_plot_one(sub, cond = cv, o = o, ylim = ylim)
  }
}

#' @noRd
ce_facet_tinyplot <- function(df, lv, lay, pts) {
  ev <- attr(df, "effects")
  xv <- df[[ev[1L]]]
  ylim <- range(df$lower__, df$upper__, df$estimate__,
                if (!is.null(pts)) pts$y, na.rm = TRUE)
  args <- list(
    x = if (is.numeric(xv)) xv else factor(xv),
    y = df$estimate__, ymin = df$lower__, ymax = df$upper__,
    facet = factor(as.character(df$cond__), levels = lv),
    facet.args = list(ncol = lay[["ncol"]]),
    type = if (is.numeric(xv)) "ribbon" else "pointrange",
    xlab = ev[1L],
    ylab = ce_ylab(df),
    ylim = ylim,
    # tinyplot leaves the facet layout in par() otherwise, and the next
    # effect of the same call may be an ordinary single base panel
    restore.par = TRUE
  )
  if (length(ev) == 2L) {
    args$by <- factor(df[[ev[2L]]])
    args$legend <- list(title = ev[2L])
  }
  do.call(tinyplot::tinyplot, args)
  if (!is.null(pts) && nrow(pts)) {
    if (is.null(pts[["cond__"]])) {
      np <- nrow(pts)
      pts <- pts[rep(seq_len(np), times = length(lv)), , drop = FALSE]
      pts$cond__ <- rep(lv, each = np)
    }
    # tinyplot_add() inherits the previous layer's aesthetics, so the
    # band has to be cleared explicitly: the points carry none, and
    # there are usually more of them than there are grid rows, which
    # ends the call on a length mismatch. Clearing `by` the same way is
    # right only when the curves HAD one; asking to clear a grouping
    # that was never set walks off the end of tinyplot's palette
    add <- list(
      x = if (is.numeric(xv)) pts$x else factor(pts$x, levels = levels(args$x)),
      y = pts$y, facet = factor(as.character(pts$cond__), levels = lv),
      ymin = NULL, ymax = NULL,
      # one uniform translucent color, as in the single-panel display
      type = "p", pch = 16, cex = 0.5,
      col = grDevices::adjustcolor("black", 0.25)
    )
    # single-bracket assignment: `add$by <- NULL` would DROP the element
    # rather than pass a NULL that clears the inherited grouping
    if (!is.null(args$by)) add["by"] <- list(NULL)
    do.call(tinyplot::tinyplot_add, add)
  }
}

#' Draw one conditional-effect panel: the estimate over the varied
#' predictor with its band, lines and a shaded band for a numeric
#' predictor, points and error bars for a discrete one, split by the
#' optional second predictor.
#'
#' @noRd
ce_plot_one <- function(df, cond = NULL, o = ce_plot_defaults(),
                        ylim = NULL) {
  pts <- if (o$points) attr(df, "points_df")
  ev <- attr(df, "effects")
  if (!is.null(df[["cats__"]])) {
    # an ordinal display carries one curve per response category, so the
    # category takes the grouping slot; a second predictor then needs a
    # panel of its own rather than a second set of colors
    ylab <- paste0("P(", attr(df, "response"), ")")
    if (!is.null(cond)) ylab <- paste0(ylab, " | ", cond)
    # the estimate is in the range too: a band that is NaN (a lost
    # direction) leaves the curve to be drawn alone
    ylim <- ylim %||% range(df$lower__, df$upper__, df$estimate__,
                            na.rm = TRUE)
    # "cats__" is the category dimension itself, which already has the
    # grouping slot; only a real second PREDICTOR needs its own panel
    if (length(ev) == 2L && !identical(ev[2L], "cats__")) {
      for (lv in unique(df[[ev[2L]]])) {
        sub <- df[df[[ev[2L]]] == lv, , drop = FALSE]
        ce_draw_panel(sub, ev[1L], factor(sub$cats__,
                                          levels = levels(df$cats__)),
                      "category",
                      paste0(ylab, " | ", ev[2L], " = ", lv), ylim, o = o)
      }
    } else {
      ce_draw_panel(df, ev[1L], df$cats__, "category", ylab, ylim, o = o)
    }
    return(invisible(NULL))
  }
  ylab <- ce_ylab(df)
  if (!is.null(cond)) ylab <- paste0(ylab, " | ", cond)
  grp <- if (length(ev) == 2L) factor(df[[ev[2L]]])
  spag <- attr(df, "spaghetti")
  if (!is.null(spag) && !is.null(cond) && !is.null(spag[["cond__"]])) {
    spag <- spag[as.character(spag$cond__) == cond, , drop = FALSE]
  }
  ylim <- ylim %||% range(df$lower__, df$upper__, df$estimate__,
                          spag$estimate__, if (!is.null(pts)) pts$y,
                          na.rm = TRUE)
  # brms's `mean`: with spaghetti, FALSE leaves the estimate line out;
  # without spaghetti the line is the display and is always drawn
  line <- o$mean || is.null(spag)
  ce_draw_panel(df, ev[1L], grp, ev[2L], ylab, ylim, pts = pts, o = o,
                line = line)
  # one thin line per draw over the band, as brms draws them
  if (!is.null(spag) && nrow(spag) && is.numeric(spag[[ev[1L]]])) {
    sp <- o$spaghetti_args
    for (s in split(spag, spag$sample__, drop = TRUE)) {
      col <- if (length(ev) == 2L) {
        match(as.character(s[[ev[2L]]][1L]), levels(grp))
      } else {
        1L
      }
      graphics::lines(s[[ev[1L]]], s$estimate__, lwd = sp$lwd %||% 0.5,
                      lty = sp$lty %||% 1,
                      col = ce_col(sp, col, alpha = 0.2))
    }
  }
  # brms's rug: the observed values of a numeric first predictor, read
  # from the same point frame `points = TRUE` draws. It maps x alone,
  # so a left or right side has nothing to draw, as in ggplot2
  if (o$rug && is.numeric(df[[ev[1L]]])) {
    rp <- attr(df, "points_df")
    if (!is.null(rp) && nrow(rp)) {
      for (side in intersect(o$rug_args$sides %||% 1L, c(1L, 3L))) {
        graphics::rug(rp$x, side = side, lwd = o$rug_args$lwd %||% 0.5,
                      col = ce_col(o$rug_args, "black"))
      }
    }
  }
}

#' The y-axis label: the response and the parameter drawn, or, for a
#' smooth term, its key alone, which already names both.
#'
#' @noRd
ce_ylab <- function(df) {
  dp <- attr(df, "dpar")
  if (is.null(dp)) return(attr(df, "response"))
  paste0(attr(df, "response"), " (", dp, ")")
}

#' A surface over two numeric predictors, one panel per condition:
#' colored contour lines (brms's `stype = "contour"`) or a colored image
#' (`"raster"`). Grid points `too_far` removed stay blank.
#'
#' @noRd
ce_plot_surface <- function(df, o = ce_plot_defaults()) {
  ev <- attr(df, "effects")
  sa <- o$surface_args
  for (cv in unique(as.character(df$cond__ %||% "1"))) {
    sub <- if (is.null(df$cond__)) df else
      df[as.character(df$cond__) == cv, , drop = FALSE]
    xs <- sort(unique(sub[[ev[1L]]]))
    ys <- sort(unique(sub[[ev[2L]]]))
    z <- matrix(NA_real_, length(xs), length(ys))
    z[cbind(match(sub[[ev[1L]]], xs), match(sub[[ev[2L]]], ys))] <-
      sub$estimate__
    main <- ce_ylab(df)
    if (length(unique(df$cond__)) > 1L) main <- paste0(main, " | ", cv)
    if (identical(o$stype, "raster") || length(xs) < 2L ||
        length(ys) < 2L) {
      graphics::image(xs, ys, z, xlab = ev[1L], ylab = ev[2L], main = main,
                      col = grDevices::hcl.colors(50))
    } else {
      nl <- sa$bins %||% 10L
      graphics::contour(xs, ys, z, nlevels = nl, xlab = ev[1L],
                        ylab = ev[2L], main = main,
                        lwd = sa$lwd %||% 1.3, lty = sa$lty %||% 1,
                        col = if (is.null(sa$col)) {
                          grDevices::hcl.colors(nl)
                        } else {
                          ce_col(sa, 1L)
                        })
    }
  }
}

#' Draw one panel: the estimate over the varied predictor `xv` with its
#' band, lines and a shaded band for a numeric predictor, points and
#' error bars for a discrete one, split by the optional grouping factor
#' `grp`. `o` carries the layer settings plot() translated.
#'
#' @noRd
ce_draw_panel <- function(df, xv, grp, grp_title, ylab, ylim,
                          pts = NULL, o = ce_plot_defaults(),
                          line = TRUE) {
  v1 <- df[[xv]]
  ev <- c(xv, grp_title)
  la <- o$line_args
  pp <- o$point_args
  pt_col <- ce_col(pp, "black", alpha = 0.25)
  band_col <- function(k, a) {
    grDevices::adjustcolor(la$fill %||% k, alpha.f = la$alpha %||% a)
  }
  # the spread of the observations: ggplot2's jitter width, in axis
  # units on either side. Deterministic, with no RNG, so replotting
  # looks identical and the user's random seed is left alone
  spread <- function(n, w) ((seq_len(n) * 7L) %% 17L - 8L) / 8 * w

  if (is.numeric(v1)) {
    graphics::plot(range(v1), ylim, type = "n", xlab = ev[1L],
                   ylab = ylab)
    if (!is.null(pts)) {
      graphics::points(pts$x + spread(length(pts$x), pp$width %||% 0),
                       pts$y, pch = pp$pch %||% 16, cex = pp$cex %||% 0.5,
                       col = pt_col)
    }
    if (is.null(grp)) {
      graphics::polygon(c(v1, rev(v1)), c(df$lower__, rev(df$upper__)),
                        col = band_col("black", 0.15), border = NA)
      if (line) {
        graphics::lines(v1, df$estimate__, lwd = la$lwd %||% 2,
                        lty = la$lty %||% 1, col = la$col %||% 1)
      }
    } else {
      for (k in seq_along(levels(grp))) {
        i <- grp == levels(grp)[k]
        graphics::polygon(c(v1[i], rev(v1[i])),
                          c(df$lower__[i], rev(df$upper__[i])),
                          col = band_col(k, 0.12), border = NA)
        if (line) {
          graphics::lines(v1[i], df$estimate__[i], col = la$col %||% k,
                          lwd = la$lwd %||% 2, lty = la$lty %||% 1)
        }
      }
      graphics::legend("topleft", legend = levels(grp), col =
                         la$col %||% seq_along(levels(grp)),
                       lwd = la$lwd %||% 2, title = ev[2L], bty = "n")
    }
  } else {
    xi <- as.integer(factor(v1))
    if (!is.null(grp)) {
      xi <- xi + (as.integer(grp) - (nlevels(grp) + 1) / 2) * 0.15
    }
    graphics::plot(range(xi) + c(-0.5, 0.5), ylim, type = "n",
                   xaxt = "n", xlab = ev[1L], ylab = ylab)
    graphics::axis(1, at = seq_len(nlevels(factor(v1))),
                   labels = levels(factor(v1)))
    if (!is.null(pts)) {
      xp <- as.integer(factor(pts$x, levels = levels(factor(v1))))
      graphics::points(xp + spread(length(xp), pp$width %||% 0.08),
                       pts$y, pch = pp$pch %||% 16, cex = pp$cex %||% 0.5,
                       col = pt_col)
    }
    cols <- if (is.null(grp)) 1L else as.integer(grp)
    eb <- o$errorbar_args
    ecol <- ce_col(eb, cols)
    if (is.null(eb$width)) {
      graphics::arrows(xi, df$lower__, xi, df$upper__, angle = 90,
                       code = 3, length = 0.05, col = ecol,
                       lwd = eb$lwd %||% 1, lty = eb$lty %||% 1)
    } else {
      # ggplot2's width: the cap spans that much of the axis in total
      hw <- eb$width / 2
      graphics::segments(xi, df$lower__, xi, df$upper__, col = ecol,
                         lwd = eb$lwd %||% 1, lty = eb$lty %||% 1)
      graphics::segments(xi - hw, df$lower__, xi + hw, df$lower__,
                         col = ecol, lwd = eb$lwd %||% 1)
      graphics::segments(xi - hw, df$upper__, xi + hw, df$upper__,
                         col = ecol, lwd = eb$lwd %||% 1)
    }
    cp <- o$cat_args
    graphics::points(xi, df$estimate__, pch = cp$pch %||% 16,
                     cex = cp$cex %||% 1, col = ce_col(cp, cols))
    if (!is.null(grp)) {
      graphics::legend("topleft", legend = levels(grp),
                       col = cp$col %||% seq_along(levels(grp)),
                       pch = cp$pch %||% 16, title = ev[2L], bty = "n")
    }
  }
}

#' brms's `plot.brmsfit()` arguments, each with the reason a
#' maximum-likelihood fit cannot honor it.
#'
#' They used to reach the generic refusal of the dots, which suggested
#' `x` for `N` and named none of them; and an unknown argument that is
#' a graphical parameter would be accepted silently by base graphics.
#' Each is refused by name instead, and the reason names the display
#' that has them.
#'
#' @noRd
plot_fit_brms_args <- local({
  tail <- paste0(
    "plot() of a maximum-likelihood fit draws residual diagnostics, and ",
    "a fit has no draws and no per-parameter panels. For brms's display, ",
    "sample first: plot(frmtmb.sample::frm_sample(fit), variable = , ",
    "regex = , N = ). For one parameter's likelihood, ",
    "plot(profile(fit, parm))")
  sel <- paste0("brms chooses the parameters whose posterior draws it ",
                "plots with it. ", tail)
  lay <- paste0("brms sets how many parameters' posterior panels go on ",
                "one page with it. ", tail)
  look <- paste0("brms passes it to the bayesplot panels of the posterior ",
                 "draws. ", tail)
  draw <- paste0("brms decides with it whether the pages of posterior ",
                 "panels are drawn or only returned. ", tail)
  page <- paste0("brms decides with it whether the first page of ",
                 "posterior panels starts a new graphics page. ", tail)
  c(N = lay, nvariables = lay, variable = sel, regex = sel, pars = sel,
    fixed = sel, combo = look, bins = look, theme = look, plot = draw,
    newpage = page)
})

#' Diagnostic plots for a fit
#'
#' Panel 1: Pearson residuals against fitted values with a lowess
#' trend. Panel 2: normal QQ plot of the Pearson residuals. For
#' simulation-based residuals that are exact for discrete families, use
#' [dharma_residuals()] or `residuals(type = "osa")`.
#'
#' On an ordinal fit [fitted()] is a matrix of category probabilities,
#' so panel 1 uses the expected category index `sum_k k * P(y = k)` -
#' the same scalar the Pearson residual is taken against - and labels
#' the axis accordingly.
#'
#' @param x A `frmtmb_fit`.
#' @param which Subset of `1:2`.
#' @param ask Whether to prompt between plots; defaults to the usual
#'   interactive-device rule.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing. brms's
#'   `plot.brmsfit()` arguments (`N`, `nvariables`, `variable`, `regex`,
#'   `pars`, `fixed`, `combo`, `bins`, `theme`, `plot`, `newpage`) are
#'   refused by name with the reason: they choose and lay out the
#'   per-parameter panels of posterior draws, and a maximum-likelihood
#'   fit has no draws and no such panels.
#' @return `x`, invisibly. Called for the plots it draws.
#'
#' @section brms's display:
#' brms's `plot()` of a fit draws a histogram and a trace of the
#' posterior draws of each parameter, `nvariables` (or `N`) parameters
#' to a page, selected with `variable` and `regex`. A
#' maximum-likelihood fit has one estimate per parameter and no chains,
#' so this method draws the residual diagnostics a frequentist fit is
#' read with, and refuses brms's arguments by name. For brms's display,
#' sample and plot the draws:
#' `plot(frmtmb.sample::frm_sample(fit), variable = "^b_", regex = TRUE)`.
#' For one parameter's likelihood, `plot(profile(fit, parm))`.
#'
#' @srrstats {RE6.0} A `frmtmb_fit` has a default `plot()` method, so
#'   `plot(fit)` works without the user naming a function. It draws the
#'   two standard regression diagnostics: Pearson residuals against
#'   fitted values with a lowess trend, and a normal QQ plot of those
#'   residuals.
#' @srrstats {RE6.2} The first panel of the default `plot()` method plots
#'   the fitted values (on the horizontal axis, against the Pearson
#'   residuals), so the model's fitted response is visualized by default.
#'   Bands for the fitted response are available through
#'   [conditional_effects()], which draws Wald or predictive intervals.
#' @srrstats {RE6.1} The method is a real S3 method dispatched on the
#'   class of the returned object (`plot.frmtmb_fit`), registered in
#'   `NAMESPACE`, so the generic reaches it and no separate signposting
#'   is needed. [conditional_effects()] and [pp_check()] have their own
#'   plot methods for effect displays and posterior-predictive checks,
#'   and this page points at [dharma_residuals()] and
#'   `residuals(type = "osa")` for residuals that stay exact under
#'   discrete families.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # both panels, side by side
#' op <- par(mfrow = c(1, 2))
#' plot(fit, ask = FALSE)
#' par(op)
#'
#' # just the QQ panel
#' plot(fit, which = 2)
#' @export
plot.frmtmb_fit <- function(x, which = 1:2, ask = NULL, ...) {
  require_fit_packages(x)
  frm_check_dots(..., .unsupported = plot_fit_brms_args)
  # the values, not brms's summary matrix: a scatter plot needs one
  # number per row
  r <- residual_values(x, type = "pearson")
  ask <- ask %||% (length(which) > 1L && grDevices::dev.interactive())
  if (ask) {
    oask <- grDevices::devAskNewPage(TRUE)
    on.exit(grDevices::devAskNewPage(oask), add = TRUE)
  }
  if (1L %in% which) {
    # fitted() is a K-column probability matrix on an ordinal fit, and
    # the panel needs one number per row: the expected category index,
    # which is what the residual on the vertical axis was taken against
    rspec <- x$spec$responses[[1L]]
    ordinal <- identical(rspec$family[["type"]], "ordinal")
    ft <- if (ordinal) {
      napred(x, ord_cat_moments(x, rspec)$mean)
    } else {
      fitted_point(x)
    }
    graphics::plot(ft, r,
                   xlab = if (ordinal) "Expected category" else
                     "Fitted values",
                   ylab = "Pearson residuals")
    graphics::abline(h = 0, lty = 2)
    ok <- is.finite(ft) & is.finite(r)
    graphics::lines(stats::lowess(ft[ok], r[ok]), col = 2, lwd = 2)
  }
  if (2L %in% which) {
    stats::qqnorm(r, main = "Pearson residuals")
    stats::qqline(r, lty = 2)
  }
  invisible(x)
}

#' Predictive check against simulated responses
#'
#' The frequentist analog of brms's `pp_check()`: responses are
#' simulated from the fitted model (marginally over the random effects)
#' and handed to the corresponding bayesplot `ppc_*` function
#' (bayesplot must be installed, but not necessarily attached).
#'
#' @param object A `frmtmb_fit` for a univariate model.
#' @param ... Passed to the `ppc_*` function.
#' @return A ggplot object, as returned by the bayesplot `ppc_*`
#'   function that `type` selects.
#' @examples
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   set.seed(1)
#'   dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#'   dd$y <- rpois(100, exp(0.3 + 0.4 * dd$x + rnorm(10, 0, 0.6)[dd$g]))
#'   fit <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dd)
#'
#'   # the observed density against draws from the fit
#'   pp_check(fit, ndraws = 20)
#'
#'   # any bayesplot ppc_* check, named by its suffix. A statistic the
#'   # model was not fitted to is the informative one: here, the share
#'   # of zeros, which is how zero inflation shows up.
#'   pp_check(fit, type = "stat", stat = function(y) mean(y == 0),
#'            ndraws = 50)
#' }
#' @export
pp_check <- function(object, ...) {
  # frmtmb ships its own generic so pp_check(fit) works without
  # attaching bayesplot; the methods are ALSO registered on
  # bayesplot::pp_check, so whichever generic sits in front on the
  # search path dispatches to the same code
  UseMethod("pp_check")
}

#' The one retired spelling `pp_check()` has to refuse itself.
#'
#' Its dots go to bayesplot, which accepts any name, so without this the
#' spelling that used to select the population check would go on
#' selecting nothing.
#'
#' Measured rather than reasoned: brms's `pp_check()` puts its dots into
#' `pred_args` and calls `do_call("posterior_predict", pred_args)`, and
#' `posterior_predict.brmsfit` DECLARES `re.form`, so brms honors
#' `re.form` on `pp_check()` while warning "unrecognized and ignored".
#' That is a leak, not an intention, and warn-then-honor is the exact
#' failure this item exists to stop, so it is refused rather than
#' reproduced. Contrast `predictive_interval()`, where brms honors the
#' alias silently and deliberately and this package follows it.
#'
#' @noRd
pp_check_retired <- c(
  re.form = paste("lme4's spelling, no longer accepted. brms LEAKS it:",
                  "pp_check.brmsfit() forwards its dots to",
                  "posterior_predict(), so brms honors `re.form` there",
                  "while WARNING that it ignored it. Warn-then-honor is",
                  "the failure this refusal exists to stop, so the",
                  "spelling is refused here rather than copied. Pass",
                  "re_formula ="),
  draw_ids = paste("a fit simulates `ndraws` fresh replicates from its",
                   "estimate, so there are no posterior draws to choose.",
                   "Sample with frmtmb.sample::frm_sample() and call",
                   "pp_check() on the draws"),
  nsamples = paste("brms's retired spelling of `ndraws`, which is the",
                   "number of simulated replicates here"),
  subset = paste("brms's retired spelling of `draw_ids`: a fit",
                 "simulates `ndraws` fresh replicates from its estimate,",
                 "so there are no posterior draws to choose")
)

#' @rdname pp_check
#' @param type The bayesplot check, i.e. the part after `ppc_`
#'   (`"dens_overlay"`, `"hist"`, `"stat"`, `"stat_grouped"`,
#'   `"scatter_avg"`, ...). With `prefix = "ppc"` a name that
#'   `bayesplot::available_ppc()` does not list is refused, as brms
#'   refuses it.
#' @param ndraws Number of simulated response vectors.
#' @param prefix `"ppc"` (the default) plots the observed response
#'   against the simulated ones; `"ppd"` plots the simulated ones alone,
#'   through bayesplot's `ppd_*` function of the same name.
#' @param group The name of a model variable to stratify by, for the
#'   `*_grouped` types, which need it. The name is looked up in the
#'   model frame, as brms looks it up in the model's data, so a column
#'   the model does not use is refused.
#' @param x The name of a model variable for the types that take an `x`
#'   (`"intervals"`, `"ribbon"`, `"error_scatter_avg_vs_x"`, ...),
#'   looked up as `group` is.
#' @param newdata,resp brms's arguments. With `newdata` the check is on
#'   its rows: [simulate()] draws for them, the observed series is its
#'   response column (needed for `prefix = "ppc"` only), and `group` and
#'   `x` are read from it, as brms reads them. A row with a missing
#'   response is dropped with brms's warning. On a multivariate fit
#'   `resp` names the one response to check, as in brms, which refuses
#'   the call without it: that response's observed values against its
#'   own simulated replicates, on its own rows (a `subset()` response
#'   on the rows of its subset). On a model with one response `resp` is
#'   accepted and ignored, which is what brms does with it there.
#' @param re_formula The random-effect switch, in brms's spelling
#'   (`pp_check()` is a brms function). On a fit it is passed to
#'   [simulate()] and defaults to `NA`, which redraws every group-level
#'   effect in each replicate and holds every SMOOTH at its estimate,
#'   a smooth indexed by a grouping factor included; `~0` and `~1` mean
#'   the same, and a
#'   one-sided formula keeps the terms it names and redraws the rest
#'   (see [simulate.frmtmb_fit()]). On draws it is passed to
#'   `posterior_predict()` and
#'   defaults to `NULL`, because a draw already carries its own. lme4's
#'   `re.form` is refused. brms honors it on `pp_check()` and warns that
#'   it ignored it, which is a leak through its dots rather than a
#'   decision to copy.
#' @section Types a fit cannot draw:
#' The `loo_*` types weight posterior draws by Pareto-smoothed importance
#' sampling, and a maximum-likelihood fit has no posterior draws, so
#' they are refused on a fit. `pp_check()` on the draws of
#' `frmtmb.sample::frm_sample()` is the route to them.
#' `"error_binned"` is refused on an ordinal, categorical or multinomial
#' fit, as brms refuses it.
#' @exportS3Method bayesplot::pp_check
#' @export
pp_check.frmtmb_fit <- function(object, type = "dens_overlay",
                                ndraws = 10, prefix = c("ppc", "ppd"),
                                group = NULL, x = NULL, newdata = NULL,
                                resp = NULL, ..., re_formula = NA) {
  # brms:::pp_check.brmsfit's slots in its order, so a positional brms
  # call lands where brms lands it; `re_formula` used to sit where brms
  # has `prefix`.
  #
  # bayesplot's function takes dots of its own, so an unknown name there
  # is its business. The retired spellings are not: each named a setting
  # a caller expects to be honored, so each is refused here rather than
  # passed on to be ignored.
  frm_check_dots(..., .allow = TRUE, .unsupported = pp_check_retired)
  prefix <- frm_match_arg(prefix)
  if (!is.character(type) || length(type) != 1L || is.na(type)) {
    frm_stop("pp_check(): `type` must be a single string", call. = FALSE)
  }
  fun <- pp_check_fun(prefix, type)
  # `resp` is carried so that a positional brms call lands where brms
  # lands it, and on a model with one response it is IGNORED for the
  # same reason brms ignores it: brms's validate_resp() returns NULL
  # there, so brms plots whatever `resp` says, including a name the
  # model does not have. On a multivariate fit it selects the response,
  # in brms's words.
  rspec <- pp_check_resp(object, resp)
  mv <- length(object$spec$responses) > 1L
  if (!is.null(newdata) && !is.data.frame(newdata)) {
    frm_stop("pp_check(): `newdata` must be a data frame, or NULL to ",
             "check the fitted rows, not ", arg_desc(newdata),
             call. = FALSE)
  }
  # a subset() response is checked on the newdata rows its subset keeps,
  # as brms's posterior_predict(resp = ) keeps them
  if (mv) newdata <- subset_newdata(object, rspec$resp_name, newdata)
  fargs <- names(formals(fun))
  if (any(c("lw", "psis_object") %in% fargs)) {
    frm_stop("pp_check(type = \"", type, "\") weights posterior draws by ",
             "Pareto-smoothed importance sampling, and a maximum-likelihood ",
             "fit has no posterior draws. Sample with ",
             "frmtmb.sample::frm_sample() and call pp_check() on the draws",
             call. = FALSE)
  }
  if (fam_is_simplex(rspec$family)) {
    # brms 2.23.0's sentence, for every type
    frm_stop("'pp_check' is not implemented for this family. The '",
             rspec$family[["family"]], "' response is a row of proportions, ",
             "and bayesplot's checks compare one number per observation, ",
             "as in brms. Compare predict(fit) with the observed ",
             "proportions instead", call. = FALSE)
  }
  if (identical(type, "error_binned") && fam_is_polytomous(rspec$family)) {
    frm_stop("Type 'error_binned' is not available for polytomous models: ",
             "the '", rspec$family[["family"]], "' response is ",
             pp_check_polytomous_noun(rspec$family), ", and a binned error ",
             "needs a numeric one, as in brms", call. = FALSE)
  }
  if (is.matrix(object$frame[["y"]][[rspec$resp_name]])) {
    frm_stop("pp_check() on a fit supports vector responses", call. = FALSE)
  }
  # brms reads `group` and `x` off the model's data, not off the call:
  # bayesplot wants one value per observation, and a name is one string.
  # As in brms, a name is looked up only for a type that takes it.
  for (v in list(group, x)) {
    if (!is.null(v) && (!is.character(v) || length(v) != 1L || is.na(v))) {
      frm_stop("pp_check(): `group` and `x` each name one variable, as a ",
               "single string", call. = FALSE)
    }
  }
  if ("group" %in% fargs && is.null(group)) {
    frm_stop("Argument 'group' is required for ppc type '", type, "'.",
             call. = FALSE)
  }
  # with newdata, brms's current_data() is the newdata itself, so the
  # names are looked up there
  mf <- if (!is.null(group) || !is.null(x)) {
    newdata %||% stats::model.frame(object)
  }
  # brms looks the name UP only for a type that takes it, and hands
  # bayesplot whatever `data[[name]]` gives whatever the type: for a type
  # with no such argument that is the column when the name resolves, and
  # bayesplot then warns "unrecognized and ignored". Both halves are
  # copied, the warning included.
  for (v in c(if ("group" %in% fargs) group, if ("x" %in% fargs) x)) {
    if (!v %in% names(mf)) {
      frm_stop("Variable '", v, "' could not be found in the data.",
               call. = FALSE)
    }
  }
  # brms is ASYMMETRIC here, and the asymmetry is copied rather than
  # tidied: it writes `ppc_args$group <- data[[group]]` and
  # `ppc_args$x <- as.numeric(data[[x]])`, so a name the data does not
  # carry gives NULL for `group`, which drops out of the argument list
  # and warns nothing, and `numeric(0)` for `x`, which STAYS and makes
  # bayesplot warn. Measured, not read off the source.
  use <- c(group = !is.null(group) && group %in% names(mf),
           x = !is.null(x))
  y <- if (identical(prefix, "ppc")) {
    if (is.null(newdata)) {
      # NA at a missing mi() row, which the NA rule below then drops
      frame_observed_y(object, rspec$resp_name)
    } else {
      pp_check_newdata_y(object, rspec, newdata)
    }
  }
  # NA, not NULL: a fit has ONE estimate of the random effects, so
  # conditioning on it would compare the data against draws that already
  # know each group's deviation. New levels per replicate are what makes
  # this the frequentist analog of the posterior predictive check.
  sims <- if (mv) {
    # the one response's marginal replicates, which simulate() itself
    # does not offer for a multivariate fit
    sim_fit_draws(object, nsim = ndraws, re_formula = re_formula,
                  newdata = newdata, resp = rspec$resp_name)
  } else {
    simulate(object, nsim = ndraws, re_formula = re_formula,
             newdata = newdata)
  }
  if (is.null(newdata)) sims <- na_unpad(object, sims)
  # ordinal and categorical draws come back as factors carrying the
  # response's levels; bayesplot compares them with y, which is the
  # 1..K codes the likelihood uses
  yrep <- if (isTRUE(rspec$family[["type"]] %in% c("ordinal",
                                                     "categorical"))) {
    # a factor's position is its code less one for a hurdle family,
    # whose first level is the category 0
    shift <- ord_code0(rspec$family) - 1L
    matrix(unlist(lapply(sims, function(s) {
      if (is.factor(s)) as.integer(s) + shift else as.integer(s)
    }), use.names = FALSE), nrow = nrow(sims))
  } else {
    as.matrix(sims)
  }
  yrep <- t(yrep)
  # brms drops a newdata row whose response is missing, and says so
  take <- rep(TRUE, ncol(yrep))
  if (!is.null(y) && anyNA(y)) {
    frm_warning("NA responses are not shown in 'pp_check'.", call. = FALSE)
    take <- !is.na(y)
  }
  args <- if (identical(prefix, "ppc")) {
    list(y = as.numeric(y)[take], yrep = yrep[, take, drop = FALSE])
  } else {
    list(ypred = yrep)
  }
  if (any(use) && nrow(mf) != ncol(yrep)) {
    frm_stop("pp_check(): the model frame has ", nrow(mf), " rows and the ",
             "fit simulates ", ncol(yrep), ", so `group` and `x` cannot be ",
             "matched to the observations", call. = FALSE)
  }
  if (use[["group"]]) args$group <- mf[[group]][take]
  if (use[["x"]]) {
    xv <- mf[[x]][take]
    args$x <- if (is.factor(xv) || is.character(xv) || is.logical(xv)) {
      xv
    } else {
      as.numeric(xv)
    }
  }
  do.call(fun, c(args, list(...)))
}

#' The response `pp_check()` checks. A model with one response ignores
#' `resp`, as brms's `validate_resp()` does. A multivariate one needs
#' exactly one response named, and the three refusals are brms 2.23.0's
#' own words for the same calls.
#'
#' @noRd
pp_check_resp <- function(object, resp) {
  rs <- object$spec$responses
  if (length(rs) == 1L) return(rs[[1L]])
  if (is.null(resp)) resp_refuse_single()
  if (!is.character(resp) || length(resp) != 1L || is.na(resp)) {
    frm_stop("Cannot coerce 'resp' to a single character value.",
             call. = FALSE)
  }
  # an unknown name is refused by brms_validate_resp(), in brms's words
  rs[[brms_validate_resp(object, resp)]]
}

#' What a polytomous response IS, for the `error_binned` refusal: a
#' category for an ordinal or categorical family, and a set of counts
#' over categories for a multinomial one, which is how the `residuals()`
#' refusal beside it says it.
#'
#' @noRd
pp_check_polytomous_noun <- function(fam) {
  if (fam_is_multinomial(fam)) {
    "a set of counts over categories"
  } else {
    "a category"
  }
}

#' The observed response of `newdata`'s rows, on the scale the fitted
#' `y` is on: a category response as its 1..K codes against the fitted
#' levels, as the draws are.
#'
#' brms refuses a `pp_check(newdata = )` whose newdata lacks the
#' response ("Response variables must be specified in 'newdata'"), and
#' so does this, for the one prefix that plots it.
#'
#' @noRd
pp_check_newdata_y <- function(object, rspec, newdata) {
  y <- tryCatch(eval(rspec$resp_expr, newdata, rspec$formula_env),
                error = function(e) NULL)
  if (is.null(y) || length(y) != nrow(newdata)) {
    frm_stop("pp_check(newdata = ) plots the observed response against ",
             "the draws, and newdata does not supply '",
             deparse1(rspec$resp_expr), "' for its ", nrow(newdata),
             " rows. Add the response column, or use prefix = \"ppd\" to ",
             "plot the draws alone", call. = FALSE)
  }
  # a bernoulli response is plotted on the 0/1 codes the draws are on
  y <- response_codes_newdata(rspec, y, "pp_check(newdata = )")
  lv <- object$frame[["y_levels"]][[rspec$resp_name]]
  if (!is.null(lv)) {
    code <- match(as.character(y), lv)
    bad <- !is.na(y) & is.na(code)
    if (any(bad)) {
      frm_stop("pp_check(newdata = ): the response takes the value(s) ",
               paste0("'", unique(as.character(y[bad])), "'",
                      collapse = ", "), ", which are not categories of ",
               "the fitted response (", paste(lv, collapse = ", "), ")",
               call. = FALSE)
    }
    y <- code + ord_code0(rspec$family) - 1L
  }
  y
}

#' The bayesplot function a `pp_check()` type names, or a refusal.
#'
#' brms checks a `ppc` type against `bayesplot::available_ppc()` and
#' refuses anything else with the list of valid types. Pasting the name
#' and calling `get()` instead reported "object 'ppc_violin' not found",
#' which names neither the argument nor what it can be.
#'
#' @noRd
pp_check_fun <- function(prefix, type) {
  if (!requireNamespace("bayesplot", quietly = TRUE)) {
    frm_stop("pp_check() needs the 'bayesplot' package", call. = FALSE)
  }
  ns <- asNamespace("bayesplot")
  nm <- paste0(prefix, "_", type)
  valid <- if (identical(prefix, "ppc")) {
    sub("^ppc_", "", as.character(bayesplot::available_ppc("")))
  } else {
    sub("^ppd_", "", as.character(bayesplot::available_ppd("")))
  }
  if (!type %in% valid || !exists(nm, envir = ns, inherits = FALSE)) {
    frm_stop("Type '", type, "' is not a valid ", prefix, " type. Valid ",
             "types are: ", paste0("'", valid, "'", collapse = ", "),
             call. = FALSE)
  }
  get(nm, envir = ns)
}
