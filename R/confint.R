# Confidence intervals, convergence diagnostics, model comparison.

#' One-line label for a fit including dpar formulas, so two models that
#' share a primary formula (e.g. plain vs distributional) stay
#' distinguishable in anova tables.
#'
#' @noRd
model_label <- function(fit) {
  one <- function(bform) {
    parts <- deparse1(bform$formula)
    for (nm in names(bform$pforms)) {
      parts <- c(parts, deparse1(bform$pforms[[nm]]))
    }
    for (nm in names(bform$pfix)) {
      parts <- c(parts, paste(nm, "=", bform$pfix[[nm]]))
    }
    paste(parts, collapse = ", ")
  }
  bf0 <- fit$bform
  if (inherits(bf0, "frmtmb_mvformula")) {
    paste(vapply(bf0$forms, one, ""), collapse = " + ")
  } else {
    one(bf0)
  }
}

#' Names of the outer (optimized) parameters, in obj$par order, with the
#' template component each one came from: template component order,
#' minus `random` components, minus mapped entries. The component is
#' what lets a natural-scale alias (a `theta` or `thetaac` position) be
#' turned into a position in this vector.
#'
#' @noRd
outer_par_map <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  # mirror the MakeADFun random= construction in fit_assembled: b and
  # the mi() latent component are always inner, beta under REML or
  # control profile = TRUE
  random <- c("b", "miss")
  if (fit$REML || isTRUE(fit$control$profile)) {
    random <- c(random, "beta")
  }
  nm <- character(0)
  comp <- character(0)
  for (cp in names(tpl)) {
    if (cp %in% random) next
    v <- names(tpl[[cp]])
    if (is.null(v)) {
      v <- paste0(cp, "_", seq_along(tpl[[cp]]), recycle0 = TRUE)
    }
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    nm <- c(nm, v)
    comp <- c(comp, rep(cp, length(v)))
  }
  list(names = nm, comp = comp)
}

#' @noRd
outer_par_names <- function(fit) outer_par_map(fit)$names

#' The names `confint()` and `vcov(full = TRUE)` print for the outer
#' parameters: `outer_par_names()`, with an ordinal fit's thresholds and
#' `cs()` coefficients under the names of what they are.
#'
#' The template holds those as `tau_raw_<k>` and `bcs<j>_<k>`, which say
#' nothing a user can read. Where the internal parameter IS a reported
#' one, it gets that name, as `fixef()` and brms spell it:
#' `Intercept[1]`, `Intercept[a,2]`, `delta`, a `cs()` row `z[1]`.
#' Where it is a transform of them, the name says the transform, so a
#' row never carries a name its value does not have: `cumulative()`
#' holds its later thresholds as log increments,
#' `log(Intercept[2] - Intercept[1])`, and its equidistant distance as
#' `log(delta)`. The interval stays on the internal scale, as every
#' `confint()` row is. A family from another package keeps the
#' template names.
#'
#' @noRd
outer_par_labels <- function(fit) {
  nm <- outer_par_names(fit)
  lab <- ord_internal_labels(fit)
  hit <- match(nm, names(lab))
  nm[!is.na(hit)] <- lab[hit[!is.na(hit)]]
  nm
}

#' `outer_par_labels()`'s map for the ordinal blocks, named by the
#' template names it replaces.
#'
#' An ordinal mixture has one block per component (`ord_lp_blocks()`),
#' each labeled through the family it reads its block with, as
#' `mu1_Intercept[1]` under `order = "none"`. Under `order = "mu"` every
#' component reads one shared vector. It is labeled once, by its own
#' structure and with no component in the name (`Intercept[1]`, the
#' spelling of brms's prior row; brms's parameter is
#' `fixed_Intercept`): a sum-to-zero component centers the shared
#' vector, so that component's names would describe other values.
#'
#' @noRd
ord_internal_labels <- function(fit) {
  out <- character(0)
  ex <- tryCatch(brms_extra_fixef(fit), error = function(e) list())
  if (!length(ex)) return(out)
  dl <- ord_delta_info(fit)
  blocks <- ord_lp_blocks(fit$frame, fit$spec)
  builtin <- c("cumulative", "sratio", "cratio", "acat", "hurdle_cumulative")
  for (e in ex) {
    raw_n <- length(fit$frame[["par_template"]][[e$comp]])
    if (!raw_n) next
    tnm <- paste0(e$comp, "_", seq_len(raw_n))
    if (!identical(e$cls, "b")) {
      # a cs() block: the internal vector is the reported one
      if (length(e$names) == raw_n) out[tnm] <- e$names
      next
    }
    # under order = "mu" the second component reads the vector the
    # first one labeled
    if (all(tnm %in% names(out))) next
    ob <- Find(function(b) identical(b$comp, e$comp), blocks)
    if (is.null(ob)) next
    fam <- ob$fam
    if (!fam[["family"]] %in% builtin) next
    th <- fam[["thres"]]
    type <- th[["type"]] %||% fam[["threshold"]] %||% "flexible"
    lay <- thres_layout(th[["nthres"]] %||% length(e$names), type)
    ordered <- ob$ordered
    if (isTRUE(ob$shared)) e$names <- sub("^mu[0-9]+_", "", e$names)
    dn <- vapply(Filter(function(d) identical(d$comp, e$comp), dl),
                 `[[`, "", "name")
    incr <- function(t) {
      k <- length(t)
      paste0("log(", t[-1L], " - ", t[-k], ")")
    }
    lab <- unlist(lapply(seq_len(lay$G), function(g) {
      t <- e$names[lay$start[g]:lay$end[g]]
      k <- lay$nthres[g]
      switch(type,
        flexible = if (ordered) c(t[1L], incr(t)) else t,
        equidistant = c(t[1L], if (ordered) {
          paste0("log(", dn[g], ")")
        } else dn[g]),
        sum_to_zero = if (k < 2L) character(0) else
          if (ordered) incr(t) else t[-k])
    }))
    if (length(lab) == raw_n) out[tnm] <- lab
  }
  out
}

## Addressing a parameter by name. Three vocabularies meet here: the
## internal names of outer_par_map() (`tarsus_(Intercept)`, `theta_1`),
## the parenthesis-free spelling hypothesis() and variables() use
## (`tarsus_Intercept`), and the natural-scale summaries
## (`sd_dam__tarsus.muIntercept`). Every parm-style argument accepts all
## three; output rows keep the internal name.

#' The comparison form of a parameter name: parentheses dropped, which
#' is the only difference between the internal spelling and the one
#' hypothesis() expressions must use (a name in an R expression cannot
#' carry parentheses).
#'
#' @noRd
par_name_bare <- function(x) gsub("[()]", "", x)

#' Positions of `x` in `nm`, exact first and then with parentheses
#' dropped on both sides. `NA` where nothing matches. Parentheses only
#' ever wrap `Intercept`, so a stripped match is unique in practice; the
#' ambiguity check guards the case rather than assuming it.
#'
#' @noRd
match_par_name <- function(x, nm) {
  idx <- match(x, nm)
  if (!anyNA(idx)) return(idx)
  bare <- par_name_bare(nm)
  for (k in which(is.na(idx))) {
    hit <- which(bare == par_name_bare(x[k]))
    if (length(hit) > 1L) {
      frm_stop("Parameter name '", x[k], "' is ambiguous once parentheses ",
               "are dropped: it matches ", paste(nm[hit], collapse = ", "),
               ". Write the full internal name", call. = FALSE)
    }
    if (length(hit) == 1L) idx[k] <- hit
  }
  idx
}

#' Natural-scale names that address exactly ONE internal parameter, as
#' positions in `outer_par_map()`. A standard deviation is one log-sd
#' entry of `theta` (`sd_idx` from the covariance-structure registry).
#' A correlation is one internal parameter only when the block has a
#' single non-sd `theta` entry - true of a 2x2 `us` block, `cs` and
#' `ar1`, false of a wider `us` whose Cholesky terms mix - and an
#' autocorrelation parameter only when its block has one `thetaac`
#' entry. Anything else is a function of several internal parameters
#' and is refused rather than aliased to one of them.
#'
#' @noRd
par_alias_index <- function(fit) {
  map <- outer_par_map(fit)
  th_pos <- which(map$comp == "theta")
  ac_pos <- which(map$comp == "thetaac")
  got <- new.env(parent = emptyenv())
  got$nms <- character(0)
  got$pos <- integer(0)
  add <- function(nm, p) {
    if (nm %in% got$nms || is.na(p) || length(p) != 1L) return(invisible())
    got$nms <- c(got$nms, nm)
    got$pos <- c(got$pos, p)
  }
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    # the same blocks hyp_env_vals names, for the same reason
    if (cs_is_field(bk)) next
    reg <- cs_entry(bk[["covstruct"]])
    if (is.null(reg) || is.null(reg$sd_idx)) next
    si <- tryCatch(as.integer(reg$sd_idx(bk)),
                   error = function(e) integer(0))
    if (!length(si)) next
    g <- brms_group_name(bk)
    tn <- brms_re_rnames(fit, bk)
    at <- function(i) {
      ti <- bk[["theta_idx"]][i]
      if (is.na(ti) || ti < 1L || ti > length(th_pos)) NA_integer_ else
        th_pos[ti]
    }
    for (j in seq_along(tn)) {
      add(paste0("sd_", g, "__", tn[j]), at(si[min(j, length(si))]))
    }
    if (length(tn) > 1L) {
      rest <- setdiff(seq_len(reg$npar(bk)), si)
      if (length(rest) == 1L) {
        for (j in seq_len(length(tn) - 1L)) {
          for (k in seq(j + 1L, length(tn))) {
            add(paste0("cor_", g, "__", tn[j], "__", tn[k]), at(rest))
          }
        }
      }
    }
  }
  for (ac in fit$frame[["autocor"]] %||% list()) {
    if (length(ac[["theta_idx"]]) != 1L) next
    nat <- autocor_natural(fit$estimates[["thetaac"]][ac[["theta_idx"]]], ac)
    if (length(nat) != 1L) next
    p <- ac[["theta_idx"]][1L]
    add(names(nat)[1L],
        if (p >= 1L && p <= length(ac_pos)) ac_pos[p] else NA_integer_)
  }
  # a 2 x 2 correlation matrix is ONE chart coordinate, theta, with
  # r = theta / sqrt(1 + theta^2), so its correlation names that
  # coordinate: the residual correlation of two responses, and that of
  # a three-category logistic_normal() response
  tr_pos <- which(map$comp == "thetar")
  if (isTRUE(fit$spec[["rescor"]]) && length(tr_pos) == 1L &&
        length(fit$spec$responses) == 2L) {
    rs <- brms_stan_name(names(fit$spec$responses))
    add(paste0("rescor__", rs[1L], "__", rs[2L]), tr_pos)
  }
  for (b in lncor_blocks(fit)) {
    p <- which(map$comp == b$comp)
    if (length(p) != 1L) next
    add(names(lncor_values(fit$estimates[[b$comp]], b$sx, b$prefix)), p)
  }
  stats::setNames(got$pos, got$nms)
}

#' Bare nonlinear-parameter names, as positions in `outer_par_map()`.
#' An `nl` parameter declared `la ~ 1` has exactly one coefficient,
#' `la_(Intercept)`, so the bare `la` names it without ambiguity. That
#' is the one-to-one rule the `sd_`/`ar[1]` aliases already follow. A
#' parameter
#' with a design matrix wider than one column names several, and is
#' reported in `ambiguous` for the caller to refuse by name.
#'
#' Only nonlinear parameters, deliberately: a distributional parameter's
#' bare name (`sigma`) is already the NATURAL-scale summary that
#' [hypothesis()] reports, and aliasing it to the internal
#' `sigma_(Intercept)` would make the same word mean a value and its
#' link transform in two neighbouring arguments.
#'
#' @noRd
nlpar_bare_alias <- function(fit) {
  spec <- fit$frame[["spec"]]
  nm <- outer_par_names(fit)
  tpl <- fit$frame[["par_template"]]
  mv <- length(spec$responses) > 1L
  pos <- integer(0)
  pnm <- character(0)
  amb <- list()
  for (resp in spec$responses) {
    for (np in resp$nlpars %||% character(0)) {
      bare <- if (mv) paste0(resp$resp_name, "_", np) else np
      # never displace a real parameter name, and never claim a bare
      # name twice (two responses can declare the same nlpar)
      if (bare %in% nm || bare %in% pnm || bare %in% names(amb)) next
      for (lp in fit$frame[["linpreds"]]) {
        if (!identical(lp[["resp"]], resp$resp_name) ||
            !identical(lp[["dpar"]], np)) {
          next
        }
        full <- names(tpl[[lp[["par"]]]])[lp[["idx"]]]
        hit <- stats::na.omit(match(full, nm))
        if (length(hit) == 1L) {
          pnm <- c(pnm, bare)
          pos <- c(pos, hit)
        } else if (length(hit) > 1L) {
          amb[[bare]] <- nm[hit]
        }
        break
      }
    }
  }
  list(pos = stats::setNames(pos, pnm), ambiguous = amb)
}

#' Fold the bare nonlinear-parameter aliases into a partly resolved
#' index vector, refusing a bare name that stands for several
#' coefficients rather than picking one of them.
#'
#' @noRd
apply_nlpar_alias <- function(fit, x, idx) {
  if (!anyNA(idx)) return(idx)
  al <- nlpar_bare_alias(fit)
  hit <- match(x, names(al$pos))
  took <- which(is.na(idx) & !is.na(hit))
  idx[took] <- al$pos[hit[took]]
  bad <- intersect(x[is.na(idx)], names(al$ambiguous))
  if (length(bad)) {
    frm_stop("Nonlinear parameter '", bad[1L], "' has more than one ",
             "coefficient, so the bare name does not identify one of them. ",
             "Name the coefficient in full: ",
             paste(al$ambiguous[[bad[1L]]], collapse = ", "), call. = FALSE)
  }
  idx
}

#' Resolve a `parm`-style argument to positions in `outer_par_map()`,
#' accepting the internal names, their parenthesis-free spelling, and
#' the one-to-one natural-scale aliases. An alias is reported, because
#' what gets profiled and returned is the internal parameter it names,
#' on the internal scale.
#'
#' @noRd
resolve_par_index <- function(fit, parm, what) {
  map <- outer_par_map(fit)
  nm <- map$names
  if (is.numeric(parm)) return(as.integer(parm))
  idx <- match_par_name(parm, nm)
  # a bare nlpar is a SPELLING of one internal parameter, like dropping
  # the parentheses, so it resolves silently; the natural-scale aliases
  # below name a different scale and say so
  idx <- apply_nlpar_alias(fit, parm, idx)
  if (anyNA(idx)) {
    # the printed name of an ordinal threshold or cs() row, with or
    # without brms's `b_` (`b_Intercept[1]`, as variables() spells it),
    # names the same internal parameter, so it resolves silently
    lab <- outer_par_labels(fit)
    lab_own <- ifelse(lab == nm, NA_character_, lab)
    hit <- match(parm, lab_own)
    hit2 <- match(sub("^b_", "", parm), lab_own)
    hit[is.na(hit)] <- hit2[is.na(hit)]
    took <- which(is.na(idx) & !is.na(hit))
    idx[took] <- hit[took]
    # `delta` of an ordered family is held as log(delta): an alias that
    # names another scale, said as the sd aliases say it
    dl <- match(paste0("log(", parm, ")"), lab_own)
    took <- which(is.na(idx) & !is.na(dl))
    if (length(took)) {
      idx[took] <- dl[took]
      frm_message(what, "(): ",
                  paste0("'", parm[took], "' is ", lab[dl[took]],
                         collapse = ", "),
                  ". The result is on that parameter's internal ",
                  "(unconstrained) scale, not the natural one; fixef() ",
                  "and hypothesis() report the natural scale.")
    }
  }
  if (anyNA(idx)) {
    # brms's `b_` spelling, which variables() and hypothesis() now use,
    # is a spelling of one coefficient too, so it resolves silently
    # a natural-scale name such as sigma is a transform of its
    # coefficient, not a spelling of it, so it does not resolve here
    tab <- brms_coef_table(fit)
    bn <- match(parm, ifelse(tab$natural, NA_character_, tab$brms))
    took <- which(is.na(idx) & !is.na(bn))
    if (length(took)) {
      idx[took] <- match_par_name(estimated_coef_names(fit)[bn[took]], nm)
    }
  }
  if (anyNA(idx)) {
    alias <- par_alias_index(fit)
    hit <- match(parm, names(alias))
    took <- which(is.na(idx) & !is.na(hit))
    idx[took] <- alias[hit[took]]
    if (length(took)) {
      frm_message(what, "(): ",
                  paste0("'", parm[took], "' is ", nm[idx[took]],
                         collapse = ", "),
                  ". The result is on that parameter's internal ",
                  "(unconstrained) scale, not the natural one; ",
                  "confint_varcorr() and hypothesis() report the natural ",
                  "scale.")
    }
  }
  if (anyNA(idx)) {
    # a threshold of an ordinal family that holds it through a transform
    # (cumulative()'s log increments, a sum-to-zero vector) is brms's
    # name for a quantity that is no single internal parameter here
    thr <- unlist(lapply(tryCatch(brms_extra_fixef(fit),
                                  error = function(e) list()), `[[`,
                         "names"))
    tb <- parm[is.na(idx) & sub("^b_", "", parm) %in% thr]
    if (length(tb)) {
      frm_stop("'", tb[1L], "' is a threshold, and this ordinal fit holds ",
               "it through a transform of its internal parameters (the ",
               "rows of confint() say which), so it has no row of its ",
               "own. fixef() reports every threshold with its standard ",
               "error, and hypothesis(fit, \"", sub("^b_", "", tb[1L]),
               " = 0\") gives its delta-method interval (method = ",
               "\"boot\" a bootstrap one)", call. = FALSE)
    }
    bad <- parm[is.na(idx)]
    known <- variables(fit)
    if (any(bad %in% known)) {
      b <- bad[bad %in% known][1L]
      frm_stop("'", b, "' is a natural-scale summary rather than a fitted ",
               "parameter, and it does not stand for a single internal one ",
               "here (a correlation of a wider us() block mixes several, ",
               "and a response-scale summary such as sigma is a transform ",
               "of one). Use hypothesis(fit, \"", b, " = 0\", class = ",
               "NULL) for its delta-method interval on the natural scale ",
               "(method = \"boot\" for a bootstrap one; a profile needs a ",
               "linear combination, which this is not), read ",
               "confint_varcorr() for natural-scale variance components, ",
               "or name the internal parameter: confint(fit) lists them",
               call. = FALSE)
    }
    frm_stop("Unknown parameter(s) in ", what, "(parm =): ",
             paste(bad, collapse = ", "), ". Available: ",
             paste(outer_par_labels(fit), collapse = ", "),
             ". Parentheses may be dropped, intercept-only nonlinear ",
             "parameters may be named bare, and the one-to-one natural-scale ",
             "names of variables() (sd_<group>__<term>, and a correlation ",
             "with a single internal parameter) are accepted as aliases",
             call. = FALSE)
  }
  idx
}

#' Confidence intervals for frmtmb fits
#'
#' Covariance parameters (`theta_*`) are reported on their internal
#' (unconstrained) scale. So are the residual correlations of
#' `set_rescor(TRUE)` (`thetar_*`) and the correlations of a
#' [logistic_normal()] response (`lncor_raw_*`), which are coordinates of
#' a row-normalized Cholesky factor, not correlations. Their
#' natural-scale values and intervals are in [summary()] (`lncor(b,c)`)
#' and [hypothesis()] (`lncor__b__c`).
#'
#' An ordinal fit's thresholds and `cs()` coefficients are internal
#' parameters too, and each row is named by what it is. Where the
#' internal parameter is a threshold or brms's `delta`, the row has
#' that name, as [fixef()] and brms spell it (`Intercept[1]`,
#' `Intercept[a,2]`, `delta`); `b_Intercept[1]` and the template name
#' `tau_raw_1` address it too. Where it is a transform, the name says
#' which: `cumulative()` holds its later thresholds as log increments,
#' `log(Intercept[2] - Intercept[1])`, and its equidistant distance as
#' `log(delta)`, which `parm = "delta"` addresses with a message.
#'
#' @param object A `frmtmb_fit`.
#' @param parm Parameter names (see `rownames` of the Wald result) or
#'   indices. Required for `"profile"` and `"uniroot"`; defaults to all
#'   parameters for `"wald"` and `"boot"`. Three spellings address the
#'   same parameter: the internal name (`tarsus_(Intercept)`,
#'   `theta_1`), that name without its parentheses
#'   (`tarsus_Intercept`, the spelling [hypothesis()] and [variables()]
#'   use), and a natural-scale name that stands for exactly one
#'   internal parameter, `sd_<group>__<term>` and a correlation whose
#'   block has a single internal correlation parameter. The bare name of
#'   an intercept-only nonlinear parameter (`la` for `la_(Intercept)`)
#'   is a fourth spelling of the same internal parameter, so it resolves
#'   silently; a nonlinear parameter with several coefficients is
#'   refused rather than resolved to one of them. An alias is
#'   reported and the row keeps the internal name, because the interval
#'   is on the internal scale: see [confint_varcorr()] and
#'   [hypothesis()] for natural-scale intervals. A natural-scale
#'   summary that is a function of several internal parameters (the
#'   correlations of a wider `us` block, an ICC) has no single
#'   parameter to work on and is refused, naming
#'   `hypothesis(method = "profile")`.
#' @param level Confidence level.
#' @param method `"wald"` (fast, from the sdreport covariance),
#'   `"profile"` (likelihood profile via [TMB::tmbprofile()]),
#'   `"uniroot"` (likelihood-root search via [TMB::tmbroot()]), or
#'   `"boot"` (bootstrap percentile intervals through
#'   [frm_bootstrap()], the `lme4::confint(method = "boot")` analog;
#'   like the other methods it works on the internal parameter scale).
#'   `"Wald"` is accepted as an alias for `"wald"`.
#' @param nsim,seed Bootstrap draws and seed for `method = "boot"`.
#' @param vcov `method = "wald"` only: a covariance matrix over the
#'   whole outer parameter vector to use in place of the model-based
#'   one - [vcov_cluster()] with `full = TRUE`, or a function of the
#'   fit returning such a matrix. A matrix that carries reference
#'   degrees of freedom (as `vcov_cluster()`'s does, `G - 1`) switches
#'   the interval from a normal to a `t` quantile.
#' @param ... Passed to the TMB profiling functions, or to
#'   [frm_bootstrap()] for `method = "boot"` (`re_formula`, or
#'   `type = "rows"` to resample the rows).
#' @return A matrix with columns `lwr`, `upr`, `est`.
#'
#' @srrstats {RE4.3} Confidence intervals on the model coefficients are
#'   returned by `confint()`, by four methods: Wald from the sdreport
#'   covariance, likelihood profile, likelihood-root search, and
#'   parametric bootstrap. `confint_varcorr()` gives natural-scale
#'   intervals for standard deviations and correlations. Row names match
#'   those of `vcov(full = TRUE)`, which the test suite asserts.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # Wald intervals for every parameter, covariance ones included
#' confint(fit)
#'
#' # the likelihood profile does not assume a quadratic log-likelihood,
#' # so it is the one to trust for a variance component
#' confint(fit, parm = "theta_1", method = "profile")
#'
#' # confint_varcorr() puts the same information on the SD scale
#' confint_varcorr(fit)
#' \donttest{
#' # a parametric bootstrap, the lme4 confint(method = "boot") analog
#' confint(fit, parm = "x", method = "boot", nsim = 50, seed = 1)
#' }
#' @export
confint.frmtmb_fit <- function(object, parm = NULL, level = 0.95,
                               method = c("wald", "Wald", "profile",
                                          "uniroot", "boot"),
                               nsim = 500, seed = NULL, vcov = NULL,
                               ...) {
  method <- frm_match_arg(method)
  if (method == "Wald") method <- "wald"
  mo_check_fit(object)
  # The dots are forwarded on three of the four methods and swallowed on
  # the fourth, so they are checked against whatever THIS method really
  # passes them to. Before this, confint(method = "wald", re_formula =)
  # changed nothing and said nothing.
  frm_check_dots(..., .allow = switch(method,
    boot = names(formals(frm_bootstrap)),
    profile = names(formals(TMB::tmbprofile)),
    uniroot = names(formals(TMB::tmbroot)),
    NULL))
  # A length-2 level makes a length-2 quantile, which then RECYCLES
  # against the parameter vector: rows 1 and 3 of one table came back at
  # 90% and rows 2 and 4 at 95%, with nothing in the output recording
  # it. A level outside (0, 1) produced a table of NaN or of Inf.
  check_probability(level, "level")
  check_count(nsim, "nsim", min = 1L)
  if (!is.null(parm) && !is.character(parm)) {
    frm_stop("`parm` must be a character vector of parameter names, or NULL ",
             "for all of them, not ", arg_desc(parm), call. = FALSE)
  }
  if (!is.null(vcov) && method != "wald") {
    frm_stop("confint(vcov = ) applies to method = 'wald' only: ",
             "method = '", method, "' does not go through a covariance ",
             "matrix", call. = FALSE)
  }
  nm <- outer_par_labels(object)
  est <- object$opt$par
  a <- (1 - level) / 2

  idx <- if (is.null(parm)) {
    seq_along(nm)
  } else {
    resolve_par_index(object, parm, "confint")
  }
  # a saved fit whose sigma had another meaning still has the right
  # interval for every other parameter: neither the estimate nor the
  # inverse-Hessian block of a parameter moves when sigma alone is
  # reparameterized. A bootstrap simulates, which reads sigma
  if (method == "boot" || any(autocor_outer_sigma(object)[idx])) {
    autocor_check_fit(object)
  }

  if (method == "wald") {
    q <- stats::qnorm(a)
    if (is.null(vcov)) {
      sdr <- sdr_of(object)
      se <- sqrt(diag(sdr$cov.fixed))
      # profiled betas are absent from BOTH opt$par and par.fixed in
      # current RTMB; the fallback stays as a defensive alignment only
      if (length(est) != length(se)) est <- sdr$par.fixed
    } else {
      rv <- resolve_vcov_arg(object, vcov, "confint")
      se <- sqrt(pmax(0, diag(rv$V)))
      if (!is.null(rv$df)) q <- stats::qt(a, rv$df)
    }
    ci <- cbind(lwr = est + q * se,
                upr = est - q * se,
                est = est)
    rownames(ci) <- nm
    return(ci[idx, , drop = FALSE])
  }

  if (method == "boot") {
    # refits share the fit's control, so opt$par lines up with nm
    # (profile = TRUE excludes beta from both)
    bs <- frm_bootstrap(object, FUN = function(f) f$opt$par,
                        nsim = nsim, seed = seed, ...)
    ci <- cbind(lwr = ce_pctl(bs$t, a), upr = ce_pctl(bs$t, 1 - a),
                est = est)
    rownames(ci) <- nm
    return(ci[idx, , drop = FALSE])
  }

  if (isTRUE(object$control$profile)) {
    frm_stop("confint(method = '", method, "') needs a fit without ",
             "frmtmb_control(profile = TRUE)", call. = FALSE)
  }
  quad_nested_refuse_profile(object, paste0("confint(method = '",
                                            method, "')"))
  if (is.null(parm)) {
    frm_stop("`parm` is required for method = '", method, "'", call. = FALSE)
  }
  # asym_laplace()'s refused parameters (ald_se_lost()): a likelihood
  # interval reads the same working likelihood the refusal is about
  kink <- intersect(outer_par_names(object)[idx], names(ald_se_lost(object)))
  if (length(kink)) {
    frm_stop("confint(method = '", method, "') gives no interval for ",
             paste(kink, collapse = ", "), ": ",
             ald_se_why(object, length(kink) == 1L), call. = FALSE,
             class = cert_reason_class("ald_no_se"))
  }
  # the location of an asym_laplace() response on a fit the refusal by
  # name does not reach (a random effect): the same working likelihood,
  # whose kinks the profile's inner fits also stop on
  kn <- ald_kink_names(object)
  kink <- intersect(outer_par_names(object)[idx], names(kn))
  if (length(kink)) {
    frm_stop("confint(method = '", method, "') has no interval for the ",
             "location coefficients ",
             paste(kink, collapse = ", "), ": ",
             ald_profile_why(unique(kn[kink])), call. = FALSE,
             class = cert_reason_class("ald_no_se"))
  }
  ci <- matrix(NA_real_, length(idx), 3,
               dimnames = list(nm[idx], c("lwr", "upr", "est")))
  # An importance-corrected fit profiles its own tape, whose proposal is
  # anchored at the estimate; a bound far from there can come from
  # a region the proposal no longer covers, and the effective sample
  # sizes the fit reports describe the anchor only. Rebuilt once for
  # the whole call, then read at each bound.
  prop <- if (!is.null(object$importance)) imp_fit_proposal(object)
  # TMB's own warnings from a profile whose inner fits meet those kinks,
  # held and said once with their cause; a profile too broken to read an
  # interval from (approx() with fewer than two points, as under OpenBLAS
  # 0.3.26 on the 5159 data) gives NA ends, said the same way
  said <- new.env(parent = emptyenv())
  said$m <- character(0)
  kink_catch <- function(expr, p) {
    if (!length(kn)) return(expr)
    tryCatch(withCallingHandlers(expr, warning = function(w) {
      m <- conditionMessage(w)
      if (grepl("collapsing to unique 'x' values|NA/NaN function evaluation",
                m)) {
        said$m <- c(said$m, stats::setNames(m, p))
        invokeRestart("muffleWarning")
      }
    }), error = function(e) {
      m <- conditionMessage(e)
      if (!grepl("need at least two non-NA values to interpolate", m,
                 fixed = TRUE)) {
        frm_stop(e)
      }
      said$m <- c(said$m, stats::setNames(m, p))
      c(NA_real_, NA_real_)
    })
  }
  for (k in seq_along(idx)) {
    i <- idx[k]
    if (method == "profile") {
      ci[k, 1:2] <- kink_catch({
        pr <- profile_run(object, i, TMB::tmbprofile, trace = FALSE, ...)
        unname(stats::confint(pr, level = level))
      }, nm[i])
    } else {
      ci[k, 1:2] <- kink_catch(unname(profile_run(
        object, i, TMB::tmbroot,
        target = 0.5 * stats::qchisq(level, df = 1), ...)), nm[i])
    }
    ci[k, 3] <- est[i]
    if (!is.null(prop)) {
      imp_profile_ess_warn(object, prop, nm[i], i, ci[k, 1:2])
    }
  }
  if (length(said$m)) {
    frm_warning(ald_profile_kink_message(kn, said$m), call. = FALSE,
                class = "frmtmb_ald_profile")
  }
  ci
}

#' TMB::tmbprofile() or TMB::tmbroot() (`fun`) along outer parameter
#' `i`, or along the natural combination `lincomb`, in the coordinates
#' the fit's optimizer stepped in (opt_basis()).
#'
#' TMB holds the profiled direction and optimizes the others in the
#' coordinates it is handed. On a slope whose column is far from zero,
#' `x + 1e6`, a step of the slope with the intercept held moved the
#' predictor by 1e6 times the step: the objective overflowed, and every
#' profile interval of the slope was `NA, NA` with an unclassed
#' "NA/NaN function evaluation" warning.
#' In the fit's coordinates `q`, `p = M q`, the same profile is that of
#' `M' lincomb` over `q`, and the other directions are well conditioned.
#' A fit with no basis (or an importance fit, whose tape carries none)
#' is profiled as before, bit for bit.
#'
#' A one-block quadrature fit is profiled on a rule taped at each step
#' (profile_quad_obj()).
#'
#' The handed object exposes `fn`, `gr`, `par` and an environment with
#' the entries TMB saves and restores, holding the best point in `q`. The
#' fit's own objective is evaluated through it, so its state is put back
#' afterwards. tmbroot() reads its default range off a sdreport() of the
#' object, which needs a TMB object, so the range is formed here from
#' the fit's own standard error, `sd.range` times it, as TMB forms it.
#'
#' @noRd
profile_run <- function(object, i, fun, ..., lincomb = NULL) {
  obj <- object$obj
  np <- length(obj$par)
  B <- if (is.environment(obj$env)) obj$env$.frmtmb_opt_basis
  plain <- function() {
    if (is.null(lincomb)) fun(obj, name = i, ...) else
      fun(obj, lincomb = lincomb, ...)
  }
  l <- if (is.null(lincomb)) as.numeric(seq_len(np) == i) else lincomb
  at <- if (is.null(object$importance)) profile_quad_obj(object, l)
  if (!is.null(at)) {
    B <- list(M = diag(np), Mi = diag(np))
  } else if (is.null(B) || !identical(nrow(B$M), np) ||
               !is.null(object$importance) || isTRUE(object$quadrature)) {
    return(plain())
  }
  at <- at %||% function(p) obj
  args <- list(...)
  if (identical(fun, TMB::tmbroot) && is.null(args[["parm.range"]])) {
    V <- tryCatch(sdr_of(object)$cov.fixed, error = keep_missing(NULL))
    sd0 <- if (is.matrix(V) && all(dim(V) == np)) {
      sqrt(drop(crossprod(l, V %*% l)))
    } else NA_real_
    if (!is.finite(sd0)) return(plain())
    sr <- rep_len(args[["sd.range"]] %||% 7, 2L)
    args[["parm.range"]] <- c(-1, 1) * sd0 * sr
  }
  M <- B$M
  env <- obj$env
  pb <- env$last.par.best
  p0 <- if (is.null(pb)) obj$par else pb[env$lfixed()]
  e2 <- new.env(parent = emptyenv())
  e2$last.par.best <- drop(B$Mi %*% as.numeric(p0))
  e2$random <- NULL
  for (v in c("random.start", "value.best", "last.par", "inner.control",
              "tracemgc")) {
    assign(v, get0(v, envir = env, inherits = FALSE), envir = e2)
  }
  to_p <- function(q) drop(M %*% as.numeric(q))
  view <- list(par = e2$last.par.best,
               fn = function(q, ...) {
                 p <- to_p(q)
                 at(p)$fn(p)
               },
               gr = function(q, ...) {
                 p <- to_p(q)
                 matrix(crossprod(M, as.numeric(at(p)$gr(p))), nrow = 1L)
               },
               env = e2)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  nm <- if (!is.null(i)) names(obj$par)[i]
  do.call(fun, c(list(view), if (!is.null(nm)) list(name = nm),
                 list(lincomb = drop(crossprod(M, l))), args))
}

#' The objective a profile along `l` reads for a one-block quadrature
#' fit: a function of the outer point that returns an objective whose
#' rule was taped at the current value of the profiled combination, so
#' one tape a step. NULL for any other fit.
#'
#' The fit's own rule is frozen at the estimate and misreads a far point.
#' On a skew normal with a group sd of 0.078 it read 0.16 below the
#' likelihood's value at an sd of 0.002 and `Inf` at 5e-5, and the
#' profile of the log sd ended at -6.45 where the likelihood falls by
#' only 0.055 on the way to an sd of 0, so that there is no lower end.
#'
#' @noRd
profile_quad_obj <- function(fit, l) {
  tape <- attr(quad_reanchored_fn(fit), "obj_at")
  if (is.null(tape)) return(NULL)
  now <- new.env(parent = emptyenv())
  function(p) {
    v <- sum(l * p)
    if (is.null(now$v) || abs(now$v - v) > 1e-8 * abs(v)) {
      o <- tryCatch(se_quiet(tape(p)), error = keep_missing(NULL))
      ok <- !is.null(o) && isTRUE(is.finite(se_quiet(o$fn(p))))
      now$obj <- if (ok) o
      now$v <- v
    }
    # TMB records an error as a missing point of the curve. A NaN it hands
    # to nlminb(), which returns Inf, and the interval interpolates to it
    if (is.null(now$obj)) {
      frm_stop("No quadrature rule can be taped at this step of the ",
               "profile", call. = FALSE)
    }
    now$obj
  }
}

#' Transformed-scale Wald rows for the covariance parameters of one fit:
#' one row per SD/range (log scale) and per correlation (Fisher-z
#' scale), with the delta-method se on that scale. These scales are
#' where a normal approximation is defensible, which makes the rows the
#' right currency both for confint_varcorr's intervals and for Rubin
#' pooling across imputations in frm_multiple.
#'
#' The correlation the Fisher-z transform is clamped at inside the
#' finite-difference jacobian. A correlation this close to +/-1 is on
#' the boundary of the parameter space: `atanh` runs away there and the
#' clamp flattens the jacobian row, so those rows report NA bounds
#' rather than a zero-width interval at the clamp value. One constant so
#' the clamp and the boundary test cannot drift apart.
#'
#' @noRd
varcorr_cor_clamp <- 0.9999

#' @noRd
varcorr_trans_rows <- function(fit) {
  sdr <- sdr_of(fit)
  Vfull <- sdr$cov.fixed
  # The NaN rows of a parameter without a standard error spread through
  # a product to every row of its block: a correlation at its limit took
  # the intervals of both sds with it (8 of 20 fits of y ~ x + (1 + x |
  # g)). So, as hyp_par_cov() does for VarCorr(),
  # the delta method below reads the covariance without the lost
  # directions, and a row that moves along one gets no interval
  # (jc_nonest()). The blocks read one diagonal entry each keep the
  # NaN, which is then their own.
  Vprop <- Vfull
  jc <- NULL
  np <- NROW(Vfull)
  if (!is.null(sdr$se_null) && !is.null(sdr$cov_fixed_prop) &&
        NROW(sdr$se_null) == np && all(dim(sdr$cov_fixed_prop) == np)) {
    Vprop <- sdr$cov_fixed_prop
    jc <- list(null = sdr$se_null, flat = sdr$se_null_flat,
               units = fit$par_units)
  }
  th_pos <- which(rownames(Vfull) == "theta")
  th <- fit$estimates[["theta"]]
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  add <- function(term, type, est_t, se_t, bk) {
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(
      block = bk[["term_label"]], term = term, type = type,
      est_t = est_t, se_t = se_t, lo = NA_real_, hi = NA_real_
    )
  }
  for (bk in fit$frame[["re_blocks"]]) {
    Vth <- Vfull[th_pos[bk[["theta_idx"]]], th_pos[bk[["theta_idx"]]],
                 drop = FALSE]
    t0 <- th[bk[["theta_idx"]]]
    # A field (a smooth, a gp(), a car() or spde() field) names its own
    # rows through its structure's natural slot, each a function of the
    # block's theta with an exact jacobian, so the delta method is one
    # linear map with no differencing
    nat <- cs_natural_rows(bk, t0)
    if (!is.null(nat)) {
      gone <- if (identical(bk[["covstruct"]], "latres")) {
        latres_block_limit(fit, bk, Vth)$na
      }
      for (i in seq_along(nat[["term"]])) {
        add(nat[["term"]][i], nat[["type"]][i], nat[["est"]][i],
            if (isTRUE(gone[i])) NA_real_ else {
              cs_natural_se(nat[["grad"]][i, ], Vth)
            }, bk)
      }
      next
    }
    if (bk[["covstruct"]] == "equalto") next   # nothing estimated
    # g(theta): log-sds then atanh-correlations, via the block's vcov.
    # The clamp keeps the CENTRAL DIFFERENCES finite; it must not reach
    # the reported estimate, which is why est0 below is computed
    # separately from the covariance itself. A block with no correlation
    # parameter (diag, brms's cor = FALSE) reports no correlation, as
    # brms reports none.
    has_cor <- block_has_cor(bk)
    gfun <- function(tt) {
      V <- cs_entry(bk[["covstruct"]])$vcov(tt, bk)
      sds <- sqrt(diag(V))
      out <- log(sds)
      if (has_cor) {
        C <- stats::cov2cor(V)
        out <- c(out, atanh(pmin(pmax(C[lower.tri(C)],
                                      -varcorr_cor_clamp),
                                 varcorr_cor_clamp)))
      }
      out
    }
    g0 <- gfun(t0)
    # numeric jacobian, central differences
    J <- vapply(seq_along(t0), function(i) {
      h <- 1e-5 * max(abs(t0[i]), 1)
      tp <- t0; tp[i] <- tp[i] + h
      tm <- t0; tm[i] <- tm[i] - h
      (gfun(tp) - gfun(tm)) / (2 * h)
    }, numeric(length(g0)))
    J <- matrix(J, nrow = length(g0))
    # A row a structure fixes (xcs()'s correlation in
    # test-covstruct-seam.R) is not estimated, so its interval has no
    # width. Its delta-method se is a rounding residue, exactly 0 on
    # the ubuntu runners and 5.8e-13 on Windows, which the zero-se rule
    # below would read as a lost estimate (varcorr_fixed_rows())
    fixed <- varcorr_fixed_rows(bk, t0)
    if (length(fixed) != length(g0)) fixed <- logical(length(g0))
    pos <- th_pos[bk[["theta_idx"]]]
    # A parameter whose variance is not shown (sdr_nan_nonpos(): a NaN
    # row and column, reason "nocurv") spreads its NaN through the
    # product as a lost direction does. A row that does not move along
    # it keeps its interval; a row that does gets none. The jacobian is
    # a central difference, so a row moved by a few ulps of its value
    # (rounding: the log sd of a us block against the parameter of its
    # correlation) has not moved
    Vb <- Vprop[pos, pos, drop = FALSE]
    nb <- which(!is.finite(diag(Vb)))
    kb <- setdiff(seq_along(pos), nb)
    Jk <- J[, kb, drop = FALSE]
    se_g <- sqrt(pmax(diag(Jk %*% Vb[kb, kb, drop = FALSE] %*% t(Jk)), 0))
    # before the lost-direction rules, so that their NA always stands
    se_g[fixed] <- 0
    if (length(nb)) {
      hb <- 2e-5 * pmax(abs(t0[nb]), 1)
      tol <- 16 * .Machine$double.eps * pmax(abs(g0), 1)
      moves <- abs(sweep(J[, nb, drop = FALSE], 2, hb, `*`)) > tol
      se_g[rowSums(moves) > 0] <- NA_real_
    }
    if (!is.null(jc)) {
      G <- matrix(0, nrow(J), np)
      G[, pos] <- J
      se_g[jc_nonest(jc, G, seq_len(np))] <- NA_real_
    }

    d <- bk[["dim"]]
    # Transformed-scale estimates read off the covariance without the
    # clamp. A component ON the boundary of its parameter space - a
    # standard deviation collapsed to zero, a correlation at +/-1 - maps
    # to +/-Inf here, which is the honest answer: the estimate
    # back-transforms to 0 or to +/-1, and the Wald interval around an
    # infinite point does not exist. Without this the clamp inside gfun
    # flattened the jacobian row to zero and the block reported
    # lwr == est == upr == 0.9999, a zero-width interval AT the clamp.
    V0 <- cs_entry(bk[["covstruct"]])$vcov(t0, bk)
    sds0 <- sqrt(diag(V0))
    est0 <- log(sds0)
    bd <- sds0 <= 0
    if (has_cor) {
      C0 <- stats::cov2cor(V0)
      r0 <- C0[lower.tri(C0)]
      est0 <- c(est0, atanh(r0))
      # the same threshold the clamp uses, on purpose: a correlation the
      # clamp touches has a zero jacobian row and would otherwise report
      # a zero-width interval AT the clamp
      bd <- c(bd, abs(r0) >= varcorr_cor_clamp)
      # the same boundary in a wider block: a row whose variable is a
      # combination of those before it to within the clamp, with no one
      # correlation at +/-1 (varcorr_us_row_edge())
      if (identical(bk[["covstruct"]], "us") && isTRUE(d >= 3L)) {
        bd[-seq_len(length(sds0))] <- bd[-seq_len(length(sds0))] |
          varcorr_us_row_edge(t0, d)
      }
    }
    # A non-finite se (an inverted Hessian that did not invert) is no
    # more usable than a boundary estimate; both become NA bounds. Nor is
    # a zero one, which no estimated component has: the delta method gave
    # it where the jacobian row is flat or the quadratic form rounded to
    # zero or below, and on 0.72.0 seed 7 of a three-dimensional
    # us() design reported cor(x,z) as [-0.122416, -0.122416] that way
    se_g[bd | !is.finite(est0) | !is.finite(se_g) |
           !(se_g > 0 | fixed)] <- NA_real_

    n_sd <- length(g0) - if (has_cor) d * (d - 1) / 2 else 0
    for (i in seq_len(n_sd)) {
      add(bk[["cnms"]][min(i,
                           length(bk[["cnms"]]))], "sd", est0[i], se_g[i], bk)
    }
    if (has_cor) {
      pairs <- which(lower.tri(diag(d)), arr.ind = TRUE)
      for (k in seq_len(nrow(pairs))) {
        add(paste0("cor(", bk[["cnms"]][pairs[k, 2]], ",",
                   bk[["cnms"]][pairs[k, 1]], ")"),
            "cor", est0[n_sd + k], se_g[n_sd + k], bk)
      }
    }
  }
  rows <- acc$rows
  acr <- autocor_trans_rows(fit)
  if (!length(rows) && is.null(acr)) return(NULL)
  out <- if (length(rows)) do.call(rbind, rows) else NULL
  out <- if (is.null(out)) acr else if (is.null(acr)) out else {
    rbind(out, acr)
  }
  rownames(out) <- NULL
  out
}

#' For a `us()` block of dimension `d` at theta `t` (log sds, then the
#' unit-diagonal Cholesky factor's lower triangle column by column), one
#' logical per correlation in `lower.tri()` order: does the correlation
#' sit in a row whose variable is, to within the clamp, a combination of
#' the variables before it? Row `i` of the factor is
#' `(L[i, 1], ..., L[i, i - 1], 1)`, and the multiple correlation of
#' variable `i` with the earlier ones is `sqrt(S / (1 + S))`, `S` the
#' squared length of the row's off-diagonal part, so the test
#' `S >= c^2 / (1 - c^2)` is the multiple correlation at or past
#' `varcorr_cor_clamp`, which in dimension 2 is the one correlation's own
#' test. The block's correlation matrix is singular there, on the boundary
#' of its space, though no single correlation is near +/-1, and a Wald
#' interval for those correlations has no meaning: on a code-1 stop with
#' the row at (1771, -2271) cor(z,(Intercept)) had a Fisher-z standard
#' error of 9.2e-4.
#'
#' @noRd
varcorr_us_row_edge <- function(t, d) {
  off <- t[-seq_len(d)]
  np <- d * (d - 1L) / 2L
  if (length(off) != np) return(logical(np))
  lt <- matrix(0L, d, d)
  lt[lower.tri(lt)] <- seq_len(np)
  tc2 <- varcorr_cor_clamp^2 / (1 - varcorr_cor_clamp^2)
  edge <- vapply(seq_len(d), function(i) {
    i > 1L && sum(off[lt[i, seq_len(i - 1L)]]^2) >= tc2
  }, NA)
  edge[which(lower.tri(diag(d)), arr.ind = TRUE)[, 1L]]
}

#' For block `bk` at theta `t0`, one logical per `varcorr_trans_rows()`
#' row (log sds, then the correlations in `lower.tri()` order): does the
#' structure fix the row, so that no theta moves it? Such a row takes
#' one value everywhere, so it is read at points far apart: the
#' structure's own start and `t0` moved by -1 and +1 in each
#' coordinate. A row is fixed when every one of them gives the value at
#' `t0` to `1e-10` of the larger of the two, with no absolute floor.
#'
#' Not a derivative test: an estimated row can be flat at the estimate
#' and still move at these points. An `ou()` correlation of 2.6e-17
#' (or one that has underflowed to 0) is `exp(-rate * D)` of an
#' estimated rate, and `homcs()` stopped near -1/(d-1) at a logistic
#' parameter of -28 moves 7 ulps over a difference step and 0.5 at its
#' start; a test against rounding at `1e-5` called both fixed. A fixed
#' row and an
#' estimated one are about 10 orders of magnitude apart on these points.
#' A point where the structure
#' errors or the row is not finite counts as a move, and a correlation
#' at exactly 0 at `t0` is never fixed: one that underflows reads 0 at
#' every point, and so would one a structure fixes at 0, which then
#' keeps the zero-se rule's NA. A fixed correlation past
#' `varcorr_cor_clamp` keeps the boundary rule's NA too. A structure
#' whose vcov loses the fixed value to rounding (a read-back through two
#' inverses) may fall back to the delta method on some rows.
#'
#' @noRd
varcorr_fixed_rows <- function(bk, t0) {
  e <- cs_entry(bk[["covstruct"]])
  has_cor <- block_has_cor(bk)
  # unclamped: the clamp would make two points past it read equal
  rows <- function(tt) {
    tryCatch(suppressWarnings({
      V <- e$vcov(tt, bk)
      r <- log(sqrt(diag(V)))
      if (has_cor) {
        C <- stats::cov2cor(V)
        r <- c(r, atanh(C[lower.tri(C)]))
      }
      structure(as.numeric(r), n_sd = NROW(V))
    }), error = function(err) NULL)
  }
  g0 <- rows(t0)
  if (is.null(g0)) return(NULL)
  is_cor <- seq_along(g0) > attr(g0, "n_sd")
  g0 <- as.numeric(g0)
  st <- tryCatch(e$start(bk), error = function(err) NULL)
  pts <- if (length(st) == length(t0)) list(st) else list()
  for (i in seq_along(t0)) {
    for (s in c(-1, 1)) {
      tt <- t0
      tt[i] <- tt[i] + s
      pts[[length(pts) + 1L]] <- tt
    }
  }
  # A correlation at exactly 0 is never called fixed: an ou() correlation
  # at a lag of 960 or more underflows to 0 at every point read here,
  # though its rate is estimated. Its jacobian row is exactly 0, so it
  # keeps 0.82.0's NA bounds and warning, and not by rounding's choice.
  # (A log sd of 0 is an sd of 1, which nothing underflows to)
  fixed <- is.finite(g0) & !(is_cor & g0 == 0)
  for (p in pts) {
    gp <- as.numeric(rows(p))
    if (length(gp) != length(g0)) return(logical(length(g0)))
    same <- is.finite(gp) &
      abs(gp - g0) <= 1e-10 * pmax(abs(g0), abs(gp))
    fixed <- fixed & (same %in% TRUE)
  }
  fixed
}

#' Back-transform to the natural scale (elementwise over types): log for
#' scales, Fisher-z for correlations, logit for the CAR mixing
#' proportions (which live on (0, 1), as they do in brms), and the
#' identity for the "raw" components - the AR/MA coefficients of a
#' higher-order residual process, which are bounded by stationarity as a
#' SET but not one at a time. A registered residual term's bounded
#' parameter ("clamped") is on its own scale and held inside its interval
#' `(lo, hi)`, the columns `autocor_trans_rows()` gives.
#'
#' @noRd
varcorr_untrans <- function(type, v, lo = NA_real_, hi = NA_real_) {
  ifelse(type == "raw", v,
         ifelse(type == "cor", tanh(v),
                ifelse(type == "prop", 1 / (1 + exp(-v)),
                       ifelse(type == "clamped", pmin(pmax(v, lo), hi),
                              exp(v)))))
}

#' Natural-scale confidence intervals for covariance parameters
#'
#' Wald intervals for random-effect standard deviations (on the log
#' scale, back-transformed) and correlations (on the Fisher-z scale,
#' back-transformed), delta-method-propagated from the internal `theta`
#' covariance. One row per SD and per correlation of every block.
#'
#' A component sitting on the boundary of its parameter space - a
#' standard deviation collapsed to zero, or a correlation at `+/-1` -
#' has no interval on these scales, because the transform is infinite
#' there. Those rows report the estimate with `NA` bounds and warn,
#' rather than a zero-width interval at an arbitrary clamp. In an
#' unstructured block of three or more terms the same holds for the
#' correlations of a term that is, to within that clamp, a linear
#' combination of the terms before it (a singular correlation matrix),
#' and a component whose standard error comes out as zero gets `NA`
#' bounds too. A component that the covariance structure fixes, such as
#' a correlation that a registered structure holds at one value, is not
#' estimated: its interval is that value, with no width. For a
#' correlation this holds when the value is not 0 and lies inside
#' +/-0.9999; a fixed correlation at or past +/-0.9999 is on the
#' boundary and gets `NA` bounds with the warning, as above. A
#' bootstrap ([hypothesis()] with `method = "boot"`) or a likelihood
#' profile of the underlying `theta` is the alternative.
#'
#' @param fit A `frmtmb_fit`.
#' @param level Confidence level.
#' @return A data frame with columns `block`, `term`, `type`,
#'   `estimate`, `lwr`, `upr`. Boundary components carry `NA` bounds.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
#' u <- cbind(rnorm(20, 0, 0.8), rnorm(20, 0, 0.4))
#' dd$y <- rnorm(200, 1 + 0.5 * dd$x + u[dd$g, 1] + u[dd$g, 2] * dd$x, 1)
#' fit <- frm(bf(y ~ x + (x | g)) + gaussian(), data = dd)
#'
#' # one row per SD and per correlation, on the scale they are read on
#' confint_varcorr(fit)
#'
#' # confint() reports the same parameters on their internal scale, so
#' # the bounds there are log-SDs and Fisher-z correlations
#' confint(fit)[grep("^theta", rownames(confint(fit))), ]
#'
#' # a fit with no random effects has no covariance parameters
#' confint_varcorr(frm(bf(y ~ x) + gaussian(), data = dd))
#' @export
confint_varcorr <- function(fit, level = 0.95) {
  require_structure_packages(fit)
  tr <- varcorr_trans_rows(fit)
  if (is.null(tr)) return(NULL)
  z <- stats::qnorm(1 - (1 - level) / 2)
  # the block as written: a `||` term's label is the correlated
  # `1 + f | g`, the term it is not (block_display_label())
  shown <- block_display_label(fit, tr$block)
  out <- data.frame(
    block = shown, term = tr$term, type = tr$type,
    estimate = varcorr_untrans(tr$type, tr$est_t, tr$lo, tr$hi),
    lwr = varcorr_untrans(tr$type, tr$est_t - z * tr$se_t, tr$lo, tr$hi),
    upr = varcorr_untrans(tr$type, tr$est_t + z * tr$se_t, tr$lo, tr$hi)
  )
  label <- function(i) paste0(shown[i], " ", tr$term[i])
  bad <- which(is.na(tr$se_t))
  # a block the fit's boundary message already named (se_boundary_act())
  # gets its NA bounds without a second warning
  bad <- bad[!tr$block[bad] %in% se_boundary_blocks(fit)]
  if (length(bad)) {
    frm_warning("No interval for ", length(bad), " component",
                if (length(bad) > 1L) "s" else "",
                " on the boundary of the parameter space (a standard ",
                "deviation at zero, a correlation at +/-1, or a singular ",
                "correlation matrix) or with a standard error of zero. ",
                "The interval ",
                "is a Wald interval on the log / Fisher-z scale, which is ",
                "infinite there, so it is reported as NA rather than as a ",
                "zero-width interval at an arbitrary clamp. The estimates ",
                "stand; for an interval use hypothesis(method = \"boot\") ",
                "or confint(method = \"profile\") on the theta parameter. ",
                "Affected: ",
                paste(vapply(bad, label, ""), collapse = "; "), call. = FALSE)
  }
  # An se above 10 on the LOG scale spans more than 17 orders of
  # magnitude each way: the component is not identified by the data, and
  # the numbers are noise dressed as an interval. Reporting them is
  # still better than dropping them (the point estimate is usually
  # fine), but saying nothing is not. The bounded types are exempt: a
  # correlation and a mixing proportion back-transform into (-1, 1) and
  # (0, 1), so a huge se there widens the interval to the whole
  # parameter space and stops, which reads as the non-identification it
  # is.
  wide <- which(!is.na(tr$se_t) & tr$type %in% c("sd", "range") &
                  tr$se_t > 10)
  if (length(wide)) {
    frm_warning("Uninformative interval for ", length(wide), " component",
                if (length(wide) > 1L) "s" else "",
                ": the standard error on the log scale exceeds 10, so the ",
                "reported bounds span many orders of magnitude and the ",
                "data do not identify the component. diagnose() reports ",
                "the boundary and curvature checks. Affected: ",
                paste(vapply(wide, label, ""), collapse = "; "),
                call. = FALSE)
  }
  out
}

#' The label a table shows for each block label in `labels`: a `||` or
#' `gr(cor = FALSE)` term as it was written, `1 + f || g`, and any other
#' block by its `term_label`. The `term_label` stays the matching key
#' every reader inside the package uses; only the shown column changes.
#'
#' @noRd
block_display_label <- function(fit, labels) {
  map <- character(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    wt <- unique(unlist(lapply(bk[["components"]] %||% list(), function(cp) {
      cp[["written_text"]]
    })))
    if (!length(wt)) next
    wt <- sub("^[(](.*)[)]$", "\\1", wt)
    map[bk[["term_label"]]] <- paste(wt, collapse = " + ")
  }
  out <- labels
  hit <- labels %in% names(map)
  out[hit] <- unname(map[labels[hit]])
  out
}

#' Effective degrees of freedom of the penalized part of each smooth:
#' `edf = k - tr(V_b) / prior variance`, with `V_b` the covariance of the
#' smooth's weights given the standard deviations and the other
#' dispersion parameters. This is the trace mgcv reports.
#'
#' The covariance `sdreport()` gives also holds the uncertainty of the
#' standard deviations. Divided by the prior variance, that part is
#' subtracted from the edf: it made 0.28 of mgcv's 0.90 at 40 rows, and
#' -40 at a standard deviation near 0. So the block is taken from the
#' joint precision, whose rows of the coefficients and weights alone are
#' their precision given the rest.
#'
#' @noRd
smooth_edf <- function(fit) {
  blocks <- Filter(function(bk) bk[["covstruct"]] == "smooth",
                   fit$frame[["re_blocks"]])
  if (!length(blocks)) return(NULL)
  Q <- tryCatch(joint_precision(fit), error = keep_missing(NULL))
  if (is.null(Q)) return(NULL)
  nm <- rownames(Q)
  # the coefficients of a dispersion parameter without a formula are a
  # scale, which the edf holds as it does the standard deviations
  modeled <- unlist(lapply(fit$frame[["linpreds"]], function(lp) {
    if (identical(lp[["par"]], "betad") &&
          (NCOL(lp[["X"]]) > 1L || !is.null(lp[["Z"]]))) lp[["idx"]]
  }))
  loc <- sort(c(which(nm %in% c("beta", "b") | startsWith(nm, "tau_raw")),
                which(nm == "betad")[modeled]))
  H <- Matrix::forceSymmetric(Q[loc, loc, drop = FALSE])
  pos <- lapply(blocks, function(bk) {
    match(which(nm == "b")[bk[["b_idx"]]], loc)
  })
  all <- unlist(pos)
  V <- tryCatch({
    E <- Matrix::sparseMatrix(i = all, j = seq_along(all), x = 1,
                              dims = c(length(loc), length(all)))
    # scaled to a unit diagonal: a weight's precision grows without
    # bound as its standard deviation falls to 0
    s <- 1 / sqrt(Matrix::diag(H))
    S <- Matrix::Diagonal(x = s)
    W <- Matrix::solve(Matrix::forceSymmetric(S %*% H %*% S), E)
    Matrix::colSums(E * W) * s[all]^2
  }, error = keep_missing(NULL))
  if (is.null(V) || !all(is.finite(V))) return(NULL)
  th <- fit$estimates[["theta"]]
  out <- vapply(seq_along(blocks), function(i) {
    bk <- blocks[[i]]
    prior_var <- exp(th[bk[["theta_idx"]]])^2
    # the unpenalized columns of the smooth are coefficients in beta
    bk[["dim"]] - sum(V[match(pos[[i]], all)]) / prior_var
  }, numeric(1))
  stats::setNames(out, vapply(blocks, `[[`, "", "term_label"))
}

# Families whose linear predictor lives on a bounded probability scale,
# so an unbounded coefficient is evidence of separated data rather than
# of a large effect.
separation_families <- c("binomial", "bernoulli", "beta_binomial",
                         "zero_inflated_binomial",
                         "zero_inflated_beta_binomial")

#' Complete (or quasi-complete) separation: the maximum likelihood sits
#' at infinity, so the optimizer stops wherever its tolerances bite and
#' reports a huge coefficient with a standard error to match. lme4 and
#' glmmTMB both flag the pair rather than either half, because a
#' genuinely large effect on a well-populated cell keeps a small se.
#' `[glmmTMB diagnose()]`
#'
#' @noRd
diagnose_separation <- function(fit, ps) {
  rows <- list()
  for (lp in fit$frame[["linpreds"]]) {
    fam <- fit$spec$responses[[lp[["resp"]]]]$family
    if (!fam[["family"]] %in% separation_families) next
    if (!lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu")) next
    if (is.null(lp[["X"]]) || !ncol(lp[["X"]])) next
    est <- ps$est[[lp[["par"]]]][lp[["idx"]]]
    se <- ps$se[[lp[["par"]]]][lp[["idx"]]]
    hit <- which(abs(est) > 10 & (!is.finite(se) | se > 10))
    for (i in hit) {
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = paste0(coef_block_key(fit, lp), ": ",
                           colnames(lp[["X"]])[i]),
        estimate = est[i], std.error = se[i]
      )
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' A DISTRIBUTIONAL parameter whose maximum likelihood sits outside its
#' own range.
#'
#' Same evidence as `diagnose_separation()` and a different cause. An
#' estimate far out on the link with a standard error bigger than
#' itself means the likelihood was still rising when the optimizer's
#' tolerances bit, so what is reported is where it stopped rather than
#' an estimate. `student()`'s `nu` does it on any data with no heavy
#' tails: the student-t reaches the gaussian only in the limit
#' `nu -> Inf`, so the maximum is never attained and `nu` comes back at
#' whatever the last step reached.
#'
#' Measured over 84 student fits (seven error laws, `n` of 60 and 200,
#' six replicates each): `se` of `log(nu - 1)` ran from 4878 to 1.2e4
#' on the 35 fits whose `nu` ran off, and from 0.35 to 22 on the 49
#' where it did not. `|log(nu - 1)|` stayed below 5.1 on every one of
#' those, so both conditions together fired on none of them.
#'
#' The condition reads `abs(est)` and not `est`, because the same
#' parameter runs off both ways. On Cauchy errors `nu` goes to its
#' floor instead: 8 of 12 fits at `n` of 60 and 200 returned
#' `log(nu - 1)` near -19 with a standard error of 4000 to 8500, which
#' is the same defect and the same evidence. The message names both
#' directions, because `gaussian()` is the right answer to only one.
#'
#' `negbinomial()`'s `shape` does it too, on data with no
#' overdispersion: 4 of 4 Poisson-generated fits returned a log shape
#' near 18 with a non-finite standard error, and the check named them.
#'
#' Primary dpars are left to `diagnose_separation()`. A runaway `mu` is
#' separation in a binomial and collinearity elsewhere, and this
#' message describes neither.
#'
#' @noRd
diagnose_unbounded_dpar <- function(fit, ps) {
  rows <- list()
  for (lp in fit$frame[["linpreds"]]) {
    fam <- fit$spec$responses[[lp[["resp"]]]]$family
    if (lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu")) next
    if (is.null(lp[["X"]]) || !ncol(lp[["X"]])) next
    est <- ps$est[[lp[["par"]]]][lp[["idx"]]]
    se <- ps$se[[lp[["par"]]]][lp[["idx"]]]
    # the pair, not either half: a dpar legitimately far out on its
    # link (a log sd of a column scaled by 1e6) keeps a small se
    hit <- which(abs(est) > 10 & (!is.finite(se) | se > abs(est)))
    lk <- fam[["links"]][[lp[["dpar"]]]]
    for (i in hit) {
      rows[[length(rows) + 1L]] <- data.frame(
        parameter = paste0(coef_block_key(fit, lp), ": ",
                           colnames(lp[["X"]])[i]),
        estimate = est[i], std.error = se[i],
        # the natural scale is what makes the message readable: a nu
        # of 2e9 says "gaussian" where a log(nu - 1) of 21.5 does not
        value = tryCatch(as.numeric(lk$linkinv(est[i])),
                         error = function(e) NA_real_)
      )
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Predictor columns whose spread is many orders of magnitude away from
#' one: the objective's curvature then spans the same range, and the
#' optimizer's convergence tolerances are absolute. `autoscale = TRUE`
#' fixes it without touching the model. `[glmmTMB diagnose()]`
#'
#' @noRd
diagnose_predictor_scale <- function(fit, tol = 3) {
  rows <- list()
  for (lp in fit$frame[["linpreds"]]) {
    if (is.null(lp[["X"]]) || !ncol(lp[["X"]])) next
    X <- as.matrix(lp[["X"]])
    for (j in seq_len(ncol(X))) {
      if (identical(colnames(X)[j], "(Intercept)")) next
      s <- stats::sd(X[, j])
      if (!is.finite(s) || s <= 0) next
      if (abs(log10(s)) <= tol) next
      rows[[length(rows) + 1L]] <- data.frame(
        column = paste0(coef_block_key(fit, lp), ": ", colnames(X)[j]),
        sd = s
      )
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Outer parameters the likelihood does not depend on at all: zero
#' gradient AND an empty Hessian row.
#'
#' A singular Hessian has two very different causes and the same
#' symptom. Two parameters that trade off against each other are
#' over-parameterization, which is what the standard-error warning has
#' always said. A parameter the likelihood is FLAT in is something else:
#' a nonlinear term that has left its own support, where the remedy is a
#' starting value, not a smaller model. A Gaussian peak
#' `exp(lamp) * exp(-0.5 * ((w - pk) / exp(lsig))^2)` with `pk` at the
#' default 0 and `w` running from 1 to 45 underflows to zero everywhere,
#' and `lamp`, `pk`, `lsig` and `pk`'s group standard deviation then
#' have no gradient at all. The old report named every parameter as
#' having a bad standard error, which names none of them.
#'
#' Measured, not assumed. `fit$obj$he()` is unavailable on a model with
#' random effects ("Hessian not yet implemented"), so the row is read
#' from the gradient: perturb one parameter and see whether the WHOLE
#' gradient vector moves. A direction the likelihood is flat in moves it
#' by nothing. On the peak fit above that separates the four flat
#' parameters from the five identified ones by ten orders of magnitude
#' (row norms 3e-30 to 3e-10 against 20 to 700) in 0.08 s for nine
#' gradient evaluations.
#'
#' Only parameters with a vanishing gradient are candidates, so a
#' healthy fit pays for nothing, and the caller gates the whole check on
#' a covariance that already failed.
#'
#' @noRd
diagnose_flat <- function(fit, gr = NULL, tol = 1e-8, gtol = 1e-6) {
  p <- fit$opt$par
  if (!length(p)) return(character(0))
  if (is.null(gr)) {
    gr <- tryCatch(fit_outer_gr(fit, p), error = function(e) NULL)
  }
  if (is.null(gr) || length(gr) != length(p) || anyNA(gr)) {
    return(character(0))
  }
  cand <- which(abs(gr) <= gtol)
  if (!length(cand)) return(character(0))
  flat <- logical(length(cand))
  for (k in seq_along(cand)) {
    j <- cand[k]
    # a step scaled to the parameter, so a coefficient at 1e4 is
    # perturbed meaningfully and one at zero is perturbed at all
    h <- max(1e-4, 1e-4 * abs(p[j]))
    pj <- p
    pj[j] <- pj[j] + h
    g1 <- tryCatch(drop(fit$obj$gr(pj)), error = function(e) NULL)
    if (is.null(g1) || length(g1) != length(gr) || anyNA(g1)) next
    flat[k] <- max(abs(g1 - gr)) / h <= tol
  }
  if (!any(flat)) return(character(0))
  outer_par_names(fit)[cand[flat]]
}

#' `diagnose_flat()` once per fit. vcov(), summary(), confint() and
#' diagnose() all reach the same verdict on the same degenerate object.
#'
#' @noRd
flat_pars <- function(fit) {
  cache <- fit$cache
  if (is.environment(cache) && !is.null(cache$flat_pars)) {
    return(cache$flat_pars)
  }
  out <- tryCatch(diagnose_flat(fit), error = function(e) character(0))
  if (is.environment(cache)) cache$flat_pars <- out
  out
}

#' Does this fit carry nonlinear parameters at all?
#'
#' `diagnose_flat()` measures flatness and nothing else, so it finds
#' flat directions in models that have no nonlinear term: a `mo()`
#' simplex is one when a category no row is in splits two steps that
#' the likelihood reads only as their sum (moving its `zeta` leaves the
#' objective unchanged to the last bit). The
#' nonlinear EXPLANATION must therefore be gated on the model the
#' explanation is about, or the report asserts a cause it never
#' measured - which is the defect the flat-direction check was added to
#' remove, relocated to another model class.
#'
#' @noRd
fit_has_nlpars <- function(fit) {
  resp <- fit$frame[["spec"]]$responses %||% fit$spec$responses %||% list()
  any(vapply(resp, function(r) length(r$nlpars %||% character(0)) > 0L, TRUE))
}

#' A flat parameter's name, with the block its standard deviation
#' belongs to when the name is a bare `theta_k`.
#'
#' `theta_3` in a flat set is the standard deviation OF a flat
#' parameter's random effect, and a bare index leaves the reader to work
#' that out. `log_sd_theta_index()` already carries the labels.
#'
#' @noRd
flat_par_display <- function(fit, nms) {
  nms <- latres_par_text(fit, nms)
  sd_i <- tryCatch(log_sd_theta_index(fit), error = keep_missing(integer(0)))
  if (!length(sd_i)) return(nms)
  key <- paste0("theta_", as.integer(sd_i))
  vapply(nms, function(n) {
    j <- match(n, key)
    if (is.na(j)) n else paste0(n, " (sd of ", names(sd_i)[j], ")")
  }, "", USE.NAMES = FALSE)
}

#' The sentence that names the flat directions, or "" when there are
#' none. Appended to whichever warning reports the failed covariance.
#'
#' @noRd
flat_par_note <- function(fit) {
  fl <- flat_pars(fit)
  if (!length(fl)) return("")
  one <- length(fl) == 1L
  paste0(". The likelihood is FLAT in ", length(fl),
         if (one) " direction: " else " directions: ",
         paste(flat_par_display(fit, fl), collapse = ", "),
         " - zero gradient and an empty Hessian row, so ",
         if (one) "that parameter is" else "those parameters are",
         " not identified AT THIS POINT rather than over-parameterized",
         if (fit_has_nlpars(fit)) {
           paste0(". A nonlinear term that has left its own support does ",
                  "this; give it a starting value that puts it back (see ",
                  "par_template())")
         } else {
           paste0(": moving ", if (one) "it" else "them",
                  " does not change the likelihood at all")
         })
}

#' lme4's isSingular: a variance component sitting on the boundary of its
#' parameter space - a standard deviation at zero, or a correlation at
#' +/-1. The verdict is read off the estimates alone, so it stands even
#' when the Hessian is positive definite and every gradient is tiny (a
#' collapsed component is a well-behaved optimum of a model the data
#' cannot support). `[lme4 test-isSingular.R, #660]`
#'
#' @noRd
diagnose_singular <- function(fit, tol = 1e-4) {
  if (!length(fit$frame[["re_blocks"]])) return(NULL)
  lat <- latres_singular_rows(fit)
  vc <- tryCatch(as.data.frame(varcorr_matrices(fit)),
                 error = keep_missing(NULL))
  if (is.null(vc) || !nrow(vc)) return(lat)
  is_cor <- !is.na(vc$var2)
  bad <- ifelse(is_cor, abs(vc$sdcor) > 1 - tol, vc$sdcor < tol)
  bad[is.na(bad)] <- FALSE
  out <- data.frame(
    block = vc$grp[bad],
    term = ifelse(is_cor[bad],
                  paste0("cor(", vc$var1[bad], ",", vc$var2[bad], ")"),
                  paste0("sd(", vc$var1[bad], ")")),
    value = vc$sdcor[bad]
  )
  # a standard deviation the fit's boundary message named is at zero by
  # the likelihood, whatever its size in the response's units, and the
  # message sends the reader here (se_boundary_names())
  ex <- tryCatch(singular_from_se(fit), error = keep_missing(NULL))
  if (NROW(ex)) {
    out <- rbind(out, ex[!paste(ex$block, ex$term) %in%
                           paste(out$block, out$term), , drop = FALSE])
  }
  # a latent block's rows are lat's, under its own names
  if (NROW(lat)) out <- out[!out$block %in% lat$block, , drop = FALSE]
  out <- rbind(out, lat)
  if (!nrow(out)) return(NULL)
  rownames(out) <- NULL
  out
}

#' The standard deviations the standard-error check called a boundary
#' (`se_lost` "boundary"), as diagnose_singular() rows.
#'
#' @noRd
singular_from_se <- function(fit) {
  lost <- sdr_of(fit)$se_lost
  bn <- names(lost)[lost == "boundary"]
  if (!length(bn)) return(NULL)
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  th <- fit$estimates[["theta"]]
  sd_i <- log_sd_theta_index(fit)
  rows <- list()
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    for (k in intersect(bk[["theta_idx"]], sd_i)) {
      if (!thn[k] %in% bn) next
      nm <- names(sd_i)[match(k, sd_i)]
      pre <- paste0(bk[["term_label"]], " ")
      if (startsWith(nm, pre)) nm <- substring(nm, nchar(pre) + 1L)
      rows[[length(rows) + 1L]] <- data.frame(
        block = bk[["term_label"]],
        term = paste0("sd(", nm, ")"), value = exp(th[k]))
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

#' The theta components that are LOG STANDARD DEVIATIONS, named the way
#' confint_varcorr() names their rows.
#'
#' The `|theta| > 8` near-singularity heuristic only reads as a boundary
#' fit on a log sd: `e^-8` is a variance no data supports. The other
#' components live on their own scales, where the same magnitude is
#' ordinary - a CAR/BYM2 mixing proportion and an AR(1) phi are logit-
#' and arctan-like, so a rho legitimately at the boundary sits at
#' `|theta| >> 8`, and the SPDE's (log tau, log kappa) are a precision
#' and an inverse range, neither of which is a standard deviation.
#' Reading those as singular fits is a false alarm on a converged model.
#' Structures whose registry declares no sd (rr, equalto, spde)
#' contribute nothing.
#'
#' @noRd
log_sd_theta_index <- function(fit) {
  idx <- integer(0)
  nms <- character(0)
  th_all <- fit$estimates[["theta"]] %||%
    fit$frame[["par_template"]][["theta"]]
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    # a field names its rows itself (cs_natural_rows()): an sd row that
    # reads one theta entry as it stands is a log sd; a row that combines
    # entries (the SPDE's sd) is not one theta position at all
    nat <- cs_natural_rows(bk, th_all[bk[["theta_idx"]]])
    if (!is.null(nat)) {
      for (i in which(nat[["type"]] == "sd")) {
        g <- nat[["grad"]][i, ]
        k <- which(g != 0)
        if (length(k) != 1L || g[k] != 1) next
        idx <- c(idx, bk[["theta_idx"]][k])
        nms <- c(nms, paste0(bk[["term_label"]], " ", nat[["term"]][i]))
      }
      next
    }
    if (identical(bk[["covstruct"]], "equalto")) next
    reg <- cs_entry(bk[["covstruct"]])
    si <- if (is.null(reg)) integer(0) else {
      tryCatch(as.integer(reg$sd_idx(bk)),
               error = function(e) integer(0))
    }
    for (i in seq_along(si)) {
      idx <- c(idx, bk[["theta_idx"]][si[i]])
      # the generic confint() path labels sd rows by column name, and
      # falls back to the first when one sd is shared across columns
      nms <- c(nms, paste0(bk[["term_label"]], " ",
                           bk[["cnms"]][min(i, length(bk[["cnms"]]))]))
    }
  }
  th_n <- length(fit$estimates[["theta"]] %||% numeric(0))
  keep <- !is.na(idx) & idx >= 1L & idx <= th_n
  stats::setNames(idx[keep], nms[keep])
}

#' Convergence diagnostics for a frmtmb fit
#'
#' Reports the optimizer's own verdict plus six checks that a converged
#' fit can still fail: non-finite standard errors, flat directions,
#' complete separation in a binomial-type fit, a distributional
#' parameter whose maximum likelihood is outside its own range,
#' predictor columns scaled far from one, and variance components on
#' the boundary of their parameter space (lme4's `isSingular()`, read
#' off the estimates rather than the Hessian).
#'
#' NON-FINITE TRIALS are points where the optimizer found the objective
#' undefined and stepped back, for example a line search that crosses
#' below zero on the `1/mu^2` link. They do not make a fit wrong, so they
#' are reported as a count and do not count against the fit. A large
#' count on a model with no restricted link can point to a density that is
#' undefined where it should not be.
#'
#' A DISTRIBUTIONAL PARAMETER AT THE END OF ITS LINK is one whose
#' estimate is far out on the link scale AND whose standard error is
#' missing or larger than the estimate itself. The likelihood was rising
#' where the optimizer stopped, so the number reported is the stopping
#' point and not an estimate. `student()`'s `nu` does this on any data
#' with no heavy tails, because a student-t reaches the gaussian only
#' as `nu` goes to infinity: the maximum is never attained, and two
#' runs of the same model can report degrees of freedom orders of
#' magnitude apart while agreeing on every coefficient. Refit with
#' `gaussian()`, or hold `nu` somewhere finite with [set_prior()].
#' The same parameter runs the other way, down to one, on data whose
#' tails are heavier than any identified `nu` can hold. The check
#' names that too, with a large NEGATIVE estimate and a natural-scale
#' value of one, and there `gaussian()` is the wrong answer: the data
#' is the message, and a prior is the way to hold `nu` finite.
#'
#' THE GRADIENT is reported four ways, because the largest component on
#' its own is not a convergence verdict. `max_grad` and `worst_grad` are
#' that largest component and its parameter. `grad_bound_held` names the
#' parameters a bound holds in place, whose gradient points out of the
#' feasible set and is the KKT condition rather than a failure, and
#' `grad_proj` and `grad_proj_par` are the largest component over the rest
#' and the parameter it belongs to. On a bounded fit `worst_grad` and
#' `grad_proj_par` are DIFFERENT parameters, and `grad_proj_par` is the one
#' the verdict is about. `grad_headroom` is the log likelihood one exact
#' Newton step over those parameters would still buy, which is what the
#' fit warns on; it is `NA` when `grad_proj` stayed under
#' `frmtmb_control(grad_tol =)`, so nothing had to be measured, and also
#' when the curvature there is unusable.
#'
#' TWO SCALES, on an autoscaled fit. `max_grad` and `worst_grad` are read
#' off the RAW gradient, because that is what they have always been and
#' what extension test suites compare to a log likelihood. `grad_proj`,
#' `grad_proj_par` and the warning are in the per-parameter units
#' `frmtmb_control(autoscale = )` judges the fit in, which is where a
#' badly scaled column's coefficient is not swamped by its own scale. So
#' on a fit that was standardized internally the two are not comparable:
#' 1001 against 1.685 on one measured example. The printed block says so
#' when it applies. `grad_headroom` is invariant to that scaling, because
#' a Newton decrement is invariant under any reparameterization. A random
#' slope whose correlation is at its limit once autoscale centers the
#' column is judged in the centered coordinates; there `max_grad` is the
#' largest gradient in those coordinates, `worst_grad` is `NA`, and the
#' printed line says so.
#'
#' `grad_headroom` costs a Hessian, and it is measured only when
#' `grad_proj` exceeds `grad_tol`. A fit that already warned carries the
#' answer on it, so `diagnose()` is free there; a fit whose cache was
#' replaced, which is what perturbing the estimates does, pays between
#' 0.13 and 0.45 s on the large latent-variable designs this package was
#' timed on.
#'
#' NOT ON AN IMPORTANCE-CORRECTED FIT. `frm(importance = )` optimizes a
#' Monte Carlo estimate, whose gradient carries an O(N^-1/2) error, so no
#' gradient criterion applies to it at all. `grad_proj`, `grad_proj_par`
#' and `grad_headroom` are `NA` there and the printed block says why. That
#' fit's accuracy report is its effective sample sizes and its
#' round-to-round move, and its gradient is in `fit$importance$grad`.
#'
#' THE LAST LINES are the certificate of the fit (see
#' [`frmtmb-certificate`]). A fit that [refit()] or [frm_allfit()] made has
#' no certificate. For such a fit, `diagnose()` prints "No convergence
#' problems detected" when the checks above find nothing.
#'
#' A FLAT DIRECTION is an outer parameter the likelihood does not depend
#' on: zero gradient and an empty Hessian row. It separates the two
#' causes of `NaN` standard errors. Parameters that trade off against
#' each other are over-parameterization, and the model is too big.
#' Parameters the likelihood is flat in are unidentified AT THIS POINT,
#' and the remedy is a starting value: a nonlinear term evaluated
#' outside its own support (a bump whose centre starts far from the
#' data) is flat in several of its parameters at once. `bad_se` names
#' the parameters without a standard error; the others keep theirs (see
#' `check_se` in [frmtmb_control()]), and `flat` names the cause. The
#' check is measured by perturbing each candidate and seeing whether the
#' gradient moves, and runs only when the covariance has already failed.
#'
#' `pdHess` says whether the outer Hessian that the standard errors read
#' is positive definite. Where the finite differences did not resolve the
#' curvature of a row and the standard-error check measured that row again
#' by the objective, `remeasured` names those rows and `pdHess` is of the
#' Hessian with them.
#'
#' @param fit A `frmtmb_fit`.
#' @param quiet If `TRUE`, return the diagnostics without printing.
#' @return Invisibly, a list of diagnostics.
#'
#' @srrstats {RE2.4b} Perfect collinearity between the predictors and the
#'   response is reported as complete separation: a binomial-type fit
#'   whose coefficients diverge because a predictor perfectly predicts
#'   the response is flagged by name, with the offending estimate, when
#'   [diagnose()] is called on the fit. The test suite checks both that a
#'   separating design is flagged and that a well-behaved binomial fit is
#'   not. For a continuous response an exact linear relationship is not a
#'   degenerate fit but a zero-residual one, so it is left to the
#'   dispersion estimate rather than reported as collinearity.
#' @srrstats {RE4.7} Convergence statistics are available from the model
#'   object. `fit$opt$convergence` and `fit$opt$message` carry the
#'   optimizer's verdict, and `diagnose()` returns the maximum absolute
#'   gradient, the worst-offending parameter, the parameters a bound
#'   holds in place, the largest gradient over the rest with the parameter
#'   it belongs to, the log
#'   likelihood one Newton step would still buy, the positive-definiteness
#'   of the Hessian, non-finite standard errors, the smallest eigenvalue
#'   of the covariance, the flat directions, boundary (singular)
#'   variance components, separation, distributional parameters at the
#'   end of their link, and predictor scaling. `frm_allfit()` refits across
#'   optimizers as a further convergence check, and `check_laplace()`
#'   audits the approximation itself.
#'
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' diagnose(fit)
#'
#' # a random effect the data cannot support collapses to the boundary,
#' # which is a valid fit but a warning about the model
#' dd$h <- factor(rep(1:10, each = 10))
#' fit_s <- frm(bf(y ~ x + (1 | g) + (1 | h)) + gaussian(), data = dd)
#' d <- diagnose(fit_s, quiet = TRUE)
#' d$singular
#'
#' # a predictor scaled far from one slows the optimizer down; the
#' # remedy is frmtmb_control(autoscale = TRUE)
#' dd$xbig <- dd$x * 1e5
#' diagnose(frm(bf(xbig ~ 1) + gaussian(), data = dd), quiet = TRUE)$scale
#' @export
diagnose <- function(fit, quiet = FALSE) {
  if (!inherits(fit, "frmtmb_fit")) {
    frm_stop("diagnose() needs a model fitted by frm(), not ",
             arg_desc(fit), call. = FALSE)
  }
  check_flag(quiet, "quiet")
  nm <- outer_par_names(fit)
  # a degenerate fit (no free outer parameters) has no gradient, no
  # covariance and no theta to report on
  degenerate <- !length(fit$opt$par)
  gr <- if (degenerate) numeric(0) else fit_outer_gr(fit)
  # The same verdict the fit warned with, so the report and the warning
  # cannot disagree; cached on the fit, so a Hessian it already built is
  # not built again.
  #
  # NOT on an importance-corrected fit. check_convergence() refuses to
  # judge that gradient at all, because a Monte Carlo objective's gradient
  # carries an O(N^-1/2) error, so a headroom differenced from it is a
  # number the package's own reasoning calls inapplicable. Measured on a
  # 60-group poisson GLMM with importance = 500L: 0.002337, 0.06561 and
  # 0.2312 at three optimizer tolerances, on a fit that warns on neither
  # build. The gradient
  # stays visible in fit$importance$grad.
  gv <- if (degenerate || !is.null(fit$importance)) {
    NULL
  } else {
    grad_verdict(fit, gr)
  }
  V <- sdr_of(fit)$cov.fixed
  # on the pathological fits diagnose() exists for, cov.fixed can carry
  # negative diagonal entries; the resulting NaN SEs are the finding
  # (reported through bad_se), not a warning to relay
  se <- if (!length(V)) numeric(0) else suppressWarnings(sqrt(diag(V)))
  # sdreport()'s own inverse where sdr_rescue() replaced it: the
  # replacement has NaN rows for the lost parameters and no eigenvalues
  Vraw <- sdr_of(fit)$cov_fixed_raw %||% V
  ev <- if (!length(Vraw)) NULL else {
    tryCatch(eigen(Vraw, symmetric = TRUE, only.values = TRUE)$values,
             error = keep_missing(NULL))
  }
  # theta is absent from fits with no random effects; abs(NULL) is an
  # error, not an empty result
  th <- fit$estimates[["theta"]] %||% numeric(0)
  # only the log-sd components; see log_sd_theta_index()
  sd_i <- log_sd_theta_index(fit)
  ps <- tryCatch(suppressWarnings(par_est_se(fit)),
                 error = keep_missing(NULL))
  out <- list(
    convergence = fit$opt$convergence,
    message = fit$opt$message,
    # a restart from the converged point that ended at a nonzero code
    # without moving (restart_result()): the code above is the run's
    restart = fit$opt$restart,
    # NULL for an optimizer that does not count them (optim, a custom one)
    nonfinite_trials = fit$opt$nonfinite_trials,
    # a fit reported at a pre-fit's boundary stop was judged on the
    # pre-fit's gradient in its centered coordinates (check_convergence());
    # in the user's the boundary direction runs off, and the largest
    # component there read 0.076, 76 times grad_tol
    max_grad = if (isTRUE(fit$opt$prefit_point$boundary)) {
      fit$opt$prefit_point$grad
    } else if (length(gr)) max(abs(gr)) else NA_real_,
    worst_grad = if (isTRUE(fit$opt$prefit_point$boundary)) {
      NA_character_
    } else if (length(gr)) nm[which.max(abs(gr))] else NA_character_,
    # `max_grad` stays the raw largest component, which extensions read
    # as a ratio to the log likelihood. The three fields below are the
    # criterion the fit is JUDGED by: the largest component no bound
    # holds, the parameters a bound does hold, and the log likelihood one
    # Newton step from here would still buy (NA when the check did not
    # need to measure it, or could not).
    grad_proj = if (is.null(gv)) NA_real_ else gv$proj,
    grad_proj_par = if (is.null(gv)) NA_character_ else gv$proj_par,
    grad_bound_held = if (is.null(gv)) character(0) else gv$bound_held,
    grad_headroom = if (is.null(gv)) NA_real_ else gv$headroom,
    # of the Hessian the standard errors read: where the check measured
    # rows again by the objective (se_axis_remeasure()), sdreport()'s
    # verdict is of the differences it replaced, and read FALSE beside
    # finite standard errors
    pdHess = if (!is.null(sdr_of(fit)$se_axis)) {
      isTRUE(sdr_of(fit)$se_axis$pd)
    } else isTRUE(sdr_of(fit)$pdHess),
    remeasured = sdr_of(fit)$se_axis$rows,
    bad_se = nm[!is.finite(se)],
    # gated on a covariance that already failed: on a healthy fit every
    # parameter would be a candidate (a converged gradient is tiny
    # everywhere) and the check would cost one gradient evaluation per
    # parameter for a finding that cannot arise
    flat = if (!isTRUE(sdr_of(fit)$pdHess) || any(!is.finite(se))) {
      flat_pars(fit)
    } else character(0),
    min_cov_eigenvalue = if (!is.null(ev) && length(ev)) min(ev),
    extreme_theta = sd_i[abs(th[sd_i]) > 8],
    separation = if (!is.null(ps)) diagnose_separation(fit, ps),
    unbounded_dpar = if (!is.null(ps)) diagnose_unbounded_dpar(fit, ps),
    predictor_scale = diagnose_predictor_scale(fit),
    singular = diagnose_singular(fit)
  )
  # after the standard errors above, so that a check that waited for them
  # has said its verdict
  out$cert <- fit_cert(fit)
  if (!quiet) {
    cat("Optimizer convergence code:", out$convergence,
        if (!is.null(out$message)) paste0("(", out$message, ")"), "\n")
    if (!is.null(out$restart)) {
      cat("  The restart from that point stopped at code ",
          out$restart$convergence, " (", out$restart$message, ") ",
          "without moving, so the run's code stands\n", sep = "")
    }
    if (degenerate) {
      cat("No free parameters: the model is degenerate and the ",
          "likelihood was evaluated once\n", sep = "")
    } else if (isTRUE(fit$opt$prefit_point$boundary)) {
      cat("Max |gradient|:", format(out$max_grad, digits = 4), "in the",
          "centered coordinates the fit was judged in, at a boundary\n")
    } else {
      cat("Max |gradient|:", format(out$max_grad, digits = 4),
          "at", latres_par_text(fit, out$worst_grad), "\n")
      # the fit's own proof (ald_polish()), which the gradient at a kink
      # cannot give
      if (isTRUE(fit$opt$ald_cert$ok)) {
        cat("  The stop is the exact quantile regression solution at the ",
            "fitted scale and quantile, ",
            if (isTRUE(fit$opt$ald_cert$global)) {
              paste0("the highest maximum of the likelihood",
                     if (isTRUE(fit$opt$ald_cert$bound)) {
                       " inside the bounds"
                     })
            } else "a local maximum of the likelihood",
            "; the gradient there is a one-sided derivative at the kinks ",
            "of the asymmetric Laplace, not a distance from the maximum\n",
            sep = "")
      }
      if (is.null(gv)) {
        cat("  The importance correction makes this a Monte Carlo ",
            "gradient, which no convergence criterion applies to; read ",
            "the effective sample sizes and the round-to-round move ",
            "instead\n", sep = "")
      }
      if (length(out$grad_bound_held)) {
        # the constrained optimum sits ON the bound, where a nonzero
        # gradient is the KKT condition and not a failure
        one <- length(out$grad_bound_held) == 1L
        cat("  ", length(out$grad_bound_held),
            if (one) " parameter is" else " parameters are",
            " held by a bound (",
            paste(out$grad_bound_held, collapse = ", "),
            "); the largest gradient no bound holds is ",
            format(out$grad_proj, digits = 4),
            if (!is.na(out$grad_proj_par)) {
              paste0(" at ", out$grad_proj_par)
            }, "\n", sep = "")
      }
      if (is.finite(out$grad_headroom)) {
        cat("  One Newton step over the parameters no bound holds would ",
            "still gain ", format(out$grad_headroom, digits = 4),
            " in log-likelihood (frmtmb_control(grad_tol) is ",
            format(fit$control$grad_tol, digits = 3), ")\n", sep = "")
      }
      # `max_grad` is the RAW largest component and `grad_proj` is in the
      # per-parameter units the optimizer and the warning use, so under
      # autoscale the two lines above are on different scales. Say so
      # rather than let a reader subtract them: measured 1001 against
      # 1.685 on an autoscaled fit with a bound (seed 9202).
      if (!is.null(fit$par_units) && !all(fit$par_units == 1)) {
        cat("  This fit was judged in per-parameter units (",
            if (isTRUE(fit$autoscaled)) "standardized internally" else
              "a smooth's null-space columns at unit spread",
            "), so 'Max |gradient|' is on the raw scale and every number ",
            "below it is in those units\n", sep = "")
      }
    }
    cat("Hessian positive definite:", out$pdHess, "\n")
    if (length(out$remeasured)) {
      cat("  with the ", if (length(out$remeasured) == 1L) "row" else
        "rows", " of ", paste(out$remeasured, collapse = ", "),
        " measured again by the objective, where the finite differences ",
        "did not resolve the curvature\n", sep = "")
    }
    # the optimizer no longer warns for these (see nlminb_trial_fn()),
    # so this line is where a user reading diagnostics sees them
    if (isTRUE(out$nonfinite_trials > 0L)) {
      one <- out$nonfinite_trials == 1L
      cat("Non-finite objective at ", out$nonfinite_trials, " trial ",
          if (one) "point" else "points",
          "; the optimizer stepped back from ", if (one) "it" else "them",
          "\n", sep = "")
    }
    if (length(out$bad_se)) {
      cat("Non-finite standard errors:",
          paste(out$bad_se, collapse = ", "), "\n")
      kink <- names(ald_se_lost(fit))
      if (any(out$bad_se %in% kink)) {
        cat(paste0("  ", strwrap(paste0(
          paste(intersect(out$bad_se, kink), collapse = ", "), ": ",
          ald_se_why(fit, sum(out$bad_se %in% kink) == 1L)),
          width = max(40L, getOption("width", 80L)) - 4L, exdent = 2L)),
          sep = "\n")
      }
    }
    if (length(out$flat)) {
      # named BEFORE the covariance verdict is read as
      # over-parameterization: these are the parameters the likelihood
      # does not depend on
      one <- length(out$flat) == 1L
      # the others inherit their NaN only where the Hessian was inverted
      # whole; the standard-error check loses the flat ones alone
      all_lost <- any(!nm %in% out$flat) &&
        !any(is.finite(c(se, unlist(ps$se))))
      cat("Flat directions (zero gradient, empty Hessian row): ",
          paste(flat_par_display(fit, out$flat), collapse = ", "),
          "\n  The likelihood does not depend on ",
          if (one) "this parameter" else "these parameters",
          " at this point, so the model is UNIDENTIFIED HERE rather ",
          "than overparameterized",
          if (all_lost) {
            paste0(", and every other standard error is NaN because the ",
                   "Hessian cannot be inverted")
          }, ". ",
          # the CAUSE is gated on the model: the check measures flatness
          # and nothing else, and finds it in models with no nonlinear
          # term at all (a saturated mo() simplex, say). Asserting a bump
          # there is a false lead, and a false lead is worse than the
          # vague message this block replaced.
          if (fit_has_nlpars(fit)) {
            paste0("A nonlinear term evaluated outside its own support ",
                   "does this - a bump whose centre starts far from the ",
                   "data is flat in its centre, amplitude and width at ",
                   "once. Give those parameters a starting value that ",
                   "puts the term back on the data: par_template() names ",
                   "them, and start = takes the names straight back.\n")
          } else {
            paste0("Moving ", if (one) "it" else "them", " does not ",
                   "change the likelihood at all, so no amount of ",
                   "optimization will pin ", if (one) "it" else "them",
                   " down: what the fit reports for ",
                   if (one) "that parameter" else "those parameters",
                   " is wherever the optimizer stopped. par_template() ",
                   if (one) "names it." else "names them.", "\n")
          }, sep = "")
    }
    if (length(out$extreme_theta)) {
      cat("Extreme covariance parameters (|log sd| > 8): ",
          paste(paste0(names(out$extreme_theta), " (log sd ",
                       format(th[out$extreme_theta], digits = 3), ")"),
                collapse = "; "),
          "\n  The fit is near-singular; consider simplifying the ",
          "random effects (e.g. diag() instead of a correlated term)\n",
          sep = "")
    }
    if (!is.null(out$singular)) {
      cat("Singular fit: ",
          paste(paste0(out$singular$block, " ", out$singular$term,
                       " = ", format(out$singular$value, digits = 3)),
                collapse = "; "),
          if (length(frame_latres(fit$frame))) {
            paste0("\n  A variance component or a latent residual's ",
                   "coefficient is at the limit of its range. The data ",
                   "support less than the model has: drop the collapsed term, ",
                   "or read ar -> 1 with sderr -> 0 as cosy() or (1 | group).",
                   "\n")
          } else {
            paste0("\n  A variance component is on the boundary of its ",
                   "parameter space. The fit is valid but the random-effect ",
                   "structure is more complex than the data support; drop the ",
                   "collapsed term or use diag() instead of a correlated ",
                   "block.\n")
          }, sep = "")
    }
    if (!is.null(out$separation)) {
      cat("Likely complete separation: ",
          paste(paste0(out$separation$parameter, " = ",
                       format(out$separation$estimate, digits = 3),
                       " (se ", format(out$separation$std.error,
                                       digits = 3), ")"),
                collapse = "; "),
          "\n  Coefficients this large on the link scale with ",
          if (all(is.finite(out$separation$std.error))) {
            "standard errors to match"
          } else "no usable standard error",
          " mean the maximum likelihood is at infinity: ",
          "some combination of the predictors separates the outcome ",
          "perfectly. Drop or pool the offending predictor, or add a ",
          "prior (see set_prior()).\n", sep = "")
    }
    if (!is.null(out$unbounded_dpar)) {
      cat("Distributional parameter at the end of its link: ",
          paste(paste0(out$unbounded_dpar$parameter, " = ",
                       format(out$unbounded_dpar$estimate, digits = 3),
                       " (se ", format(out$unbounded_dpar$std.error,
                                       digits = 3),
                       ", natural scale ",
                       format(out$unbounded_dpar$value, digits = 3), ")"),
                collapse = "; "),
          "\n  The likelihood was still rising when the optimizer ",
          "stopped, so this is where it stopped and not an estimate; ",
          if (all(is.finite(out$unbounded_dpar$std.error))) {
            "its standard error is larger than the estimate itself"
          } else if (!any(is.finite(out$unbounded_dpar$std.error))) {
            "it has no standard error"
          } else {
            "its standard error is missing or larger than the estimate itself"
          }, ". Read ",
          "the natural-scale value as the end of a range and not as a ",
          "number. student()'s nu runs UP on data with no heavy tails, ",
          "and the fit is then the gaussian one, so refit with ",
          "gaussian() to say so; it runs DOWN to one on tails heavier ",
          "than any identified nu can hold, and there the data is the ",
          "message. Either way a prior holds the parameter somewhere ",
          "finite (see set_prior()).\n", sep = "")
    }
    if (!is.null(out$predictor_scale)) {
      cat("Badly scaled predictors: ",
          paste(paste0(out$predictor_scale$column, " (sd ",
                       format(out$predictor_scale$sd, digits = 3), ")"),
                collapse = "; "),
          if (isTRUE(fit$autoscaled)) {
            # this fit already ran the standardized pre-fit, by default
            # or on request, so "refit with autoscale = TRUE" repeats it.
            # Not par_units: a smooth's null-space units set it too, and
            # every smooth fit then lost the advice
            paste0("\n  The fit was already standardized internally ",
                   "(frmtmb_control(autoscale = )); rescaling the column ",
                   "is still the cleaner model.\n")
          } else {
            paste0("\n  Rescale the column, or refit with ",
                   "frmtmb_control(autoscale = TRUE).\n")
          }, sep = "")
    }
    clean <- out$convergence == 0 && out$pdHess && !length(out$bad_se) &&
      is.null(out$singular) && is.null(out$separation) &&
      is.null(out$unbounded_dpar) && is.null(out$predictor_scale) &&
      !length(out$extreme_theta) &&
      # The fit's own gradient verdict, not a second threshold: the
      # hardcoded 1e-3 here ignored frmtmb_control(grad_tol =) and read
      # the raw gradient, so a fit with an active bound could not print a
      # clean line however well it had converged.
      #
      # NO VERDICT MEANS THE OLD GATE DECIDES. An importance-corrected fit
      # has none (see `gv`), and both ways of reading that absence are
      # wrong: calling it clean would claim convergence on a fit whose
      # gradient is large, and calling it a complaint withholds the line
      # from every such fit however well it converged. The first spelling
      # of this guard did the second, and it was a REGRESSION against
      # 0.64.0, which gated the line on the raw gradient alone: a 20-group
      # poisson GLMM with `importance = 2000L` converges at max|grad|
      # 0.00094754 with a positive definite Hessian and every other check
      # clean, and base printed the line where this withheld it.
      # So the fallback is
      # that same gate with `grad_tol` honoured instead of hardcoded.
      (degenerate ||
         if (is.null(gv)) {
           isTRUE(out$max_grad < (fit$control$grad_tol %||% 1e-3))
         } else {
           !isTRUE(gv$warn)
         })
    # the certificate is the fit's verdict, with every check's number; a
    # fit frm() did not make (an internal refit) has none
    if (!is.null(out$cert)) {
      print(out$cert)
    } else if (clean) {
      cat("No convergence problems detected\n")
    }
  }
  invisible(out)
}

#' Largest absolute entry of a matrix, and 0 for an empty one.
#'
#' @noRd
maxabs <- function(M) if (!length(M)) 0 else max(abs(M))

#' Residual of B after projecting onto the column space of A.
#'
#' @noRd
proj_resid <- function(A, B) if (!ncol(A)) B else qr.resid(qr(A), B)

#' Test whether two design matrices span the same column space, up to a
#' relative tolerance. Used to decide when two REML likelihoods are
#' comparable.
#'
#' @noRd
same_column_space <- function(A, B, tol = 1e-8) {
  if (nrow(A) != nrow(B)) return(FALSE)
  if (!ncol(A) && !ncol(B)) return(TRUE)
  s <- max(1, maxabs(A), maxabs(B))
  if (!ncol(A) || !ncol(B)) return(FALSE)
  maxabs(proj_resid(A, B)) <= tol * s &&
    maxabs(proj_resid(B, A)) <= tol * s
}

#' Designs REML integrates out: the primary-dpar linear predictors, whose
#' coefficients live in the `beta` template component (dpar formulas keep
#' their coefficients in `betad` and stay outer).
#'
#' @noRd
reml_designs <- function(fit) {
  parts <- list()
  for (lp in fit$frame[["linpreds"]]) {
    if (!identical(lp[["par"]], "beta")) next
    X <- if (is.null(lp[["X"]])) {
      matrix(numeric(0), fit$frame[["n_obs"]], 0L)
    } else {
      as.matrix(lp[["X"]])
    }
    parts[[linpred_key(lp[["resp"]], lp[["dpar"]])]] <- X
  }
  parts[order(names(parts))]
}

#' A REML likelihood carries a `-1/2 log|X' V^-1 X|` term, so it is a
#' likelihood for a DIFFERENT quantity - the error contrasts - once X
#' changes, and differencing two of them is meaningless. It is perfectly
#' meaningful when the error contrasts are the same, which is exactly
#' when the fixed-effect designs span the same column space; that is the
#' usual REML comparison of variance-component structures. Refusing every
#' REML fit (the old behavior) refused that case too. `[glmmTMB#776]`
#'
#' @noRd
reml_comparable <- function(fits) {
  d1 <- reml_designs(fits[[1]])
  for (f in fits[-1]) {
    d2 <- reml_designs(f)
    if (!identical(names(d1), names(d2))) return(FALSE)
    for (k in names(d1)) {
      if (!same_column_space(d1[[k]], d2[[k]])) return(FALSE)
    }
  }
  TRUE
}

#' Every fixed-effect design of a fit, keyed by response and dpar.
#' `reml_designs()` keeps only the ones REML integrates out; nesting is
#' a question about all of them, a dpar's own predictor included.
#'
#' @noRd
fixef_designs <- function(fit) {
  parts <- list()
  for (lp in fit$frame[["linpreds"]]) {
    X <- if (is.null(lp[["X"]])) {
      matrix(numeric(0), fit$frame[["n_obs"]], 0L)
    } else {
      as.matrix(lp[["X"]])
    }
    parts[[linpred_key(lp[["resp"]], lp[["dpar"]])]] <- X
  }
  parts[order(names(parts))]
}

#' Every coefficient a fit estimates for its FIXED effects, by name.
#' The `beta` and `betad` components together, because a dpar's
#' predictor is a fixed effect too and dropping a term from it is
#' exactly the comparison this has to see.
#'
#' @noRd
fixef_coef_names <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  c(names(tpl[["beta"]]), names(tpl[["betad"]]))
}

#' Warn when two models being compared by likelihood ratio have
#' fixed-effect column sets neither of which contains the other.
#'
#' The LRT's null distribution needs the smaller model to be a
#' restriction of the larger. Deciding that in general is not possible
#' here - a nonlinear reparameterization is nesting that no comparison
#' of names or column spaces can see, and equality constraints across
#' dpars are not in the design at all - so this makes the cheap check
#' and says only what it checked. Names first, because renaming is what
#' a genuinely different term does; column space second, so that a
#' change of basis for the same span (`poly(x, 2)` against an
#' orthogonalized pair of columns) is not reported as a different
#' model.
#'
#' @noRd
warn_non_nested <- function(fits) {
  for (i in seq_len(length(fits) - 1L)) {
    a <- fixef_coef_names(fits[[i]])
    b <- fixef_coef_names(fits[[i + 1L]])
    if (all(a %in% b) || all(b %in% a)) next
    da <- fixef_designs(fits[[i]])
    db <- fixef_designs(fits[[i + 1L]])
    if (identical(names(da), names(db)) &&
        all(vapply(names(da),
                   function(k) column_space_within(da[[k]], db[[k]]) ||
                     column_space_within(db[[k]], da[[k]]),
                   TRUE))) {
      next
    }
    frm_warning("anova(): the fixed effects of ", model_label(fits[[i]]),
                " and ", model_label(fits[[i + 1L]]),
                " are not nested - neither model's coefficients are a ",
                "subset of the other's, and neither design sits inside the ",
                "other's column space. A likelihood-ratio test between ",
                "models that are not nested has no chi-square null ",
                "distribution; compare them by AIC instead",
                call. = FALSE)
  }
  invisible(NULL)
}

#' Whether every column of `A` lies in the span of `B`. One half of
#' `same_column_space()`, which is what nesting needs: containment, not
#' equality.
#'
#' @noRd
column_space_within <- function(A, B, tol = 1e-8) {
  if (nrow(A) != nrow(B)) return(FALSE)
  if (!ncol(A)) return(TRUE)
  if (!ncol(B)) return(FALSE)
  s <- max(1, maxabs(A), maxabs(B))
  maxabs(proj_resid(A, B)) <= tol * s
}

#' Refuse fits with the same count of observations whose likelihoods are
#' of other data: other response values, other `cens()`, `weights()` or
#' observed registered-term values, or other `me()` terms. `where` names
#' the imputation for the pooled comparison, which runs this on each.
#'
#' @noRd
anova_same_data <- function(fits, where = "") {
  lead <- paste0("anova() needs fits of the same data", where, ": model ")
  # the same count can be different rows: 1 to 72 against 9 to 80, or
  # rows that different predictors' missing values left
  keys <- lapply(fits, loglik_rows_key)
  same <- vapply(keys[-1L], loglik_rows_same, NA, keys[[1L]])
  if (!all(same)) {
    frm_stop(lead,
             which(!same)[1L] + 1L, "'s likelihood reads other response ",
             "values than model 1's, over the same number of observations ",
             "(other rows, or the rows of another data set). Fit the ",
             "models to the same rows", call. = FALSE)
  }
  # the same y under other cens() codes, weights() or dec() is other data
  akeys <- lapply(fits, loglik_aterms_key)
  for (k in seq_along(akeys)[-1L]) {
    at <- loglik_aterms_diff(akeys[[1L]], akeys[[k]])
    if (is.null(at)) next
    ab <- attr(at, "absent")
    at <- as.vector(at)
    frm_stop(lead, k, "'s likelihood reads ",
             switch(ab %||% "",
                    a = paste0(at, "() values where model 1's reads none, "),
                    b = paste0("no ", at, "() values where model 1's ",
                               "reads them, "),
                    paste0("other ", at, "() values than model 1's ")),
             "on the same response values. ",
             if (at == "cens") {
               paste0("A censored row contributes a probability where an ",
                      "exact one contributes a density, so the ",
                      "likelihoods are of other data. ")
             } else if (at == "weights") {
               paste0("A weight counts its row that many times, so the ",
                      "likelihoods are of other data. ")
             } else {
               paste0("The term is part of the observation the density ",
                      "scores, so the likelihoods are of other data. ")
             },
             "Fit the models with the same ", at, "() values",
             call. = FALSE)
  }
  # A me() term adds its noisy variable's measurements to the
  # likelihood, so two fits with different me() calls are likelihoods of
  # different data even over the same rows
  me_keys <- vapply(fits, function(f) {
    paste(sort(vapply(f$frame[["me"]]$terms %||% list(), `[[`, "", "key")),
          collapse = "\r")
  }, "")
  if (length(unique(me_keys)) > 1L) {
    frm_stop("anova() needs fits with the same me() terms", where,
             ": a me() term ",
             "puts the measurements of its noisy variable into the ",
             "likelihood, so fits that differ in their me() calls are ",
             "likelihoods of different data. Compare models that keep ",
             "the same me() calls; test a me() coefficient with its Wald ",
             "test in summary() or with confint(method = \"profile\")",
             call. = FALSE)
  }
  invisible(NULL)
}

#' The cheapest correct REML -> ML conversion: reuse the assembled
#' design (no formula parsing, no frame assembly) and warm-start the
#' optimizer at the REML estimates. The parameter template is the same
#' list either way; REML only decides whether `beta` is integrated out,
#' so the REML estimates are a valid ML start.
#'
#' @noRd
anova_refit_ml <- function(fit) {
  ctl <- fit$control %||% frmtmb_control()
  # one anova() call can trigger several refits; a verbose original fit
  # must not make each of them narrate itself
  ctl$verbose <- FALSE
  fit_assembled(fit$spec, fit$frame, fit$bform, fit$call,
                REML = FALSE, start = NULL, control = ctl, se = FALSE,
                lower = fit$lower, upper = fit$upper,
                prior = fit$prior,
                quadrature = isTRUE(fit$quadrature),
                importance = fit$importance$draws %||% 0L,
                template = fit$estimates,
                data2 = fit$data2 %||% list())
}

#' Chi-square tail probability for a likelihood-ratio statistic, with a
#' zero degree-of-freedom difference reported as NA.
#'
#' `pchisq(0, df = 0, lower.tail = FALSE)` is 0, so two models of the
#' same dimension - a reparameterization, or the same model passed
#' twice - used to print "< 2.2e-16 ***" for a test that was never run.
#' A chi-square with no degrees of freedom is a point mass at zero and
#' has no p-value; NA says so, and drops the significance stars with it.
#'
#' @noRd
lrt_pvalue <- function(chisq, ddf) {
  p <- stats::pchisq(chisq, ddf, lower.tail = FALSE)
  p[!is.na(ddf) & ddf <= 0] <- NA_real_
  p
}

#' Likelihood-ratio tests between nested frmtmb fits
#'
#' ML fits compare freely. REML fits compare only with each other, and
#' only when their fixed-effect designs span the same column space: a
#' REML likelihood is a likelihood for the error contrasts of that
#' design, so two of them are on a common scale exactly when the design
#' is the same. That covers the usual REML use - testing
#' variance-component structures with the fixed effects held fixed - and
#' refuses the rest with the reason (glmmTMB#776).
#'
#' `refit = TRUE` is the lme4 convenience for the refused case: every
#' REML fit in the comparison is refit with `REML = FALSE` and the ML
#' fits are compared instead. lme4 does this silently by default; here
#' it is opt-in and the message names the models that were refit.
#'
#' When the smaller model removes a variance component, the null value
#' sits on the boundary of the parameter space and the usual chi-square
#' reference is wrong: the asymptotic null is a mixture (for one
#' component, half a point mass at zero and half a chi-square with one
#' df), so the reported p-value is conservative - up to a factor of two
#' for a single component. lme4 and glmmTMB report the same naive
#' p-value; halve it for the one-component case, or use
#' [frm_bootstrap()] for a simulation-based reference.
#'
#' A fit whose prior adds a log density to the objective (a MAP fit,
#' `frm(prior = )`) is refused, and so is `drop1()` on one. Its
#' estimates maximize the log-likelihood plus the log prior, so its
#' [logLik()][logLik_penalized] is the log-likelihood at a point that
#' does not maximize it, and a difference of two is not a likelihood
#' ratio. It can be negative. A prior that only sets
#' bounds adds no density and is not refused. Refit without the prior
#' for a likelihood-ratio test. To compare models under the prior, use
#' `loo()` or `bayes_factor()` of frmtmb.sample.
#'
#' @section Nesting is assumed, not verified:
#' A likelihood-ratio statistic has a chi-square null distribution only
#' when the smaller model is a restriction of the larger. `anova()`
#' cannot verify that in general: nesting through a nonlinear
#' reparameterization, or through a constraint that ties parameters
#' across distributional parameters, is invisible to anything the
#' fitted objects carry. What it does check is cheap and stated: if
#' neither model's fixed-effect coefficient names are a subset of the
#' other's, and neither fixed-effect design sits inside the other's
#' column space, it warns. A comparison that passes that check is not
#' thereby verified to be nested. Two models that are genuinely not
#' nested are compared by AIC, not by this table.
#'
#' @param object A `frmtmb_fit`.
#' @param ... Further `frmtmb_fit` objects, nested with `object`.
#' @param refit If `TRUE`, refit every REML fit in the comparison with
#'   ML and compare those, with a message naming what was refit. The
#'   refits reuse the assembled design and warm-start at the REML
#'   estimates. `FALSE` (the default) keeps the REML fits and refuses
#'   the comparisons a restricted likelihood cannot support.
#' @return An `anova` table.
#'
#' @srrstats {RE4.11} Goodness-of-fit statistics are available for the
#'   fitted model. `logLik()` reports the log-likelihood with its degrees
#'   of freedom and `nobs`, so `AIC()` and `BIC()` work through the
#'   `stats` defaults; `extractAIC()` and `deviance()` are implemented;
#'   `anova()` gives likelihood-ratio tests between nested fits and
#'   `drop1()` single-term deletions. Effect sizes with the coefficients
#'   come from `summary()` (estimate, standard error, z, p) and
#'   `confint()`. The boundary problem for variance-component tests is
#'   documented above rather than left implicit.
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' dd <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep(1:20, 10)))
#' u <- cbind(rnorm(20, 0, 0.8), rnorm(20, 0, 0.5))
#' dd$y <- rnorm(n, 1 + 0.5 * dd$x + u[dd$g, 1] + u[dd$g, 2] * dd$x, 1)
#'
#' m0 <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' m1 <- frm(bf(y ~ x + z + (1 | g)) + gaussian(), data = dd)
#' anova(m0, m1)
#'
#' # dropping a variance component puts the null on the boundary, so
#' # this p-value is conservative by up to a factor of two
#' m2 <- frm(bf(y ~ x) + gaussian(), data = dd)
#' anova(m2, m0)
#'
#' # REML fits compare only when the fixed-effect designs agree, which
#' # is the case for a variance-component test
#' r0 <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd, REML = TRUE)
#' r1 <- frm(bf(y ~ x + (x | g)) + gaussian(), data = dd, REML = TRUE)
#' anova(r0, r1)
#' # differing designs are refused; refit = TRUE compares ML fits instead
#' rz <- frm(bf(y ~ x + z + (1 | g)) + gaussian(), data = dd, REML = TRUE)
#' try(anova(r0, rz))
#' anova(r0, rz, refit = TRUE)
#' @export
anova.frmtmb_fit <- function(object, ..., refit = FALSE) {
  fits <- c(list(object), Filter(function(x) inherits(x, "frmtmb_fit"),
                                 list(...)))
  if (length(fits) < 2) {
    frm_stop("anova() needs at least two frmtmb fits to compare", call. = FALSE)
  }
  for (f in fits) require_fit_packages(f)
  dens <- which(vapply(fits, fit_prior_density, NA))
  if (length(dens)) {
    prior_lrt_refusal("anova()", paste0("model ", dens[1L], " has"))
  }
  reml <- vapply(fits, `[[`, TRUE, "REML")
  if (any(reml) && isTRUE(refit)) {
    labs <- vapply(fits[reml], model_label, "")
    frm_message("anova(): refitting ", length(labs), " REML model",
                if (length(labs) != 1L) "s" else "", " with ML: ",
                paste(labs, collapse = "; "))
    fits[reml] <- lapply(fits[reml], anova_refit_ml)
    reml[] <- FALSE
  }
  if (any(reml)) {
    if (!all(reml)) {
      frm_stop("anova() cannot mix REML and ML fits: their likelihoods are ",
               "for different quantities. Refit them all with the same ",
               "REML setting, or pass refit = TRUE to compare them as ML ",
               "fits", call. = FALSE)
    }
    if (!reml_comparable(fits)) {
      frm_stop("REML likelihoods are comparable only between fits whose ",
               "fixed-effect designs span the same column space; these do ",
               "not. Pass refit = TRUE (or refit with REML = FALSE) to ",
               "compare fixed effects, or hold the fixed effects fixed to ",
               "compare random-effect structures", call. = FALSE)
    }
  }
  # Likelihoods computed on different data are not on a common scale, so
  # the LRT would be meaningless (and can come out negative). lme4 keys
  # its equivalent check off the `data` argument in the call, which both
  # false-positives on identical frames and misses NA-dropped rows;
  # comparing the response actually used catches the real cases.
  # [lme4#622]
  # The rows that keep a density, as BIC() counts them: a multivariate
  # subset() fit on 72 of 80 rows has n_obs 80, and through 0.81.0 it
  # was compared with an 80-row fit.
  nobs_all <- vapply(fits, function(f) as.integer(loglik_nobs(f$frame)), 0L)
  if (length(unique(nobs_all)) > 1L) {
    frm_stop("anova() needs fits with the same number of observations (got ",
             paste(unique(nobs_all), collapse = ", "),
             "); models fit to different data or with different NA rows ",
             "dropped are not comparable", call. = FALSE)
  }
  anova_same_data(fits)
  ll <- vapply(fits, function(f) as.numeric(logLik(f)), 0)
  df <- vapply(fits, function(f) as.vector(loglik_df(f)), 0L)
  na_df <- which(is.na(df))
  if (length(na_df)) {
    frm_stop("anova(): model ", na_df[1L], " has no degrees of freedom ",
             "to compare: ", attr(loglik_df(fits[[na_df[1L]]]), "df_why"),
             call. = FALSE)
  }
  ord <- order(df)
  fits <- fits[ord]; ll <- ll[ord]; df <- df[ord]
  warn_non_nested(fits)
  chisq <- c(NA, 2 * diff(ll))
  ddf <- c(NA, diff(df))
  p <- lrt_pvalue(chisq, ddf)
  tab <- data.frame(
    Df = df, logLik = ll, AIC = -2 * ll + 2 * df,
    Chisq = chisq, `Chi Df` = ddf, `Pr(>Chisq)` = p,
    check.names = FALSE
  )
  rownames(tab) <- make.unique(vapply(fits, model_label, ""))
  structure(tab, class = c("anova", "data.frame"),
            heading = paste0("Likelihood-ratio tests\n",
                             "Each test assumes the smaller model is ",
                             "nested in the larger; see ",
                             "?anova.frmtmb_fit\n"))
}

#' Single-term deletions
#'
#' Drops each term of the primary (`mu`) formula in turn, refits, and
#' tabulates AIC (and likelihood-ratio tests with `test = "Chisq"`),
#' following [stats::drop1()] and lme4's `drop1.merMod`. The scope holds
#' every term of the formula except the random-effect and
#' autocorrelation terms, so a `mo()`, `me()`, `cs()`, `gp()` or smooth
#' term is dropped as a whole, as a plain covariate is. Dropping a
#' smooth drops its penalized part and its unpenalized part together.
#'
#' A row whose refit leaves out a `me()` call has `NA` statistics, and a
#' message names it: a `me()` term puts the measurements of its noisy
#' variable into the likelihood, so that refit is a likelihood of other
#' data, which [anova.frmtmb_fit()] refuses too. A `me()` term that
#' another term still uses (`me(x, sdx) + me(x, sdx):z`, dropping the
#' interaction) keeps its measurements and gets its statistics. The
#' same holds for [stats::add1()]: a row that adds a `me()` call is
#' `NA`. `add1()` reads the fit's whole formula for the terms it has, so
#' a `mo()`, `me()` or smooth term of the fit is not offered again, and
#' an interaction with one is offered when marginality allows it. A
#' random-effect term it adds is written in parentheses, `(1 | g)`, in
#' the row name and in the refit.
#'
#' A family without a `mu` gives the main formula to every location
#' predictor that has no formula of its own: each category of
#' [categorical()], [multinomial()], [dirichlet()] and
#' [logistic_normal()], and each component of a [mixture()]. A dropped
#' term leaves all of them at once, as [nnet::multinom()]'s `drop1()`
#' drops it from every logit.
#'
#' Each refit reads the data the fit holds (see [update.frmtmb_fit()]),
#' on the rows the fit used, so a term such as `log(x)`, `scale(x)` or
#' `splines::ns(x, 3)` is evaluated again from `x`, and the table does
#' not depend on the data object in the workspace. The terms a refit
#' keeps keep the fit's bases: `scale(x)` keeps the center and scale,
#' and `ns()` and `poly()` the knots and coefficients, that the fit
#' computed from every row of the data before `na.action`. So each
#' submodel is nested in the fit, and on a linear or generalized linear
#' model the statistics are those of [stats::drop1()]. A fit whose prior
#' adds a log density to the objective is refused, as in
#' [anova.frmtmb_fit()].
#'
#' @param object A `frmtmb_fit` from an ML fit (`REML = FALSE`) of a
#'   univariate model.
#' @param scope Terms to drop: a character vector or a right-hand-side
#'   formula. Defaults to all terms in the scope above that marginality
#'   allows ([stats::drop.scope()]). For `add1()`, the terms to add, as
#'   in [stats::add1()].
#' @param test `"Chisq"` adds likelihood-ratio tests.
#' @param k AIC penalty per parameter.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return An `anova` table with one row per dropped term.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), z = rnorm(100),
#'                  g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x * z + (1 | g)) + gaussian(), data = dd)
#'
#' # marginality keeps the main effects out of scope while x:z is in it
#' drop1(fit)
#' drop1(fit, test = "Chisq")
#'
#' # name the terms to override the default scope
#' drop1(fit, scope = ~ x + z, test = "Chisq")
#' @export
drop1.frmtmb_fit <- function(object, scope, test = c("none", "Chisq"),
                             k = 2, ...) {
  require_fit_packages(object)
  # `scale` and `trace` are not named here: they are in
  # `s3_contract_args`, with every other name R's own machinery passes
  # through a generic. step() reaches this one after nobs().
  frm_check_dots(...)
  test <- frm_match_arg(test)
  if (object$REML) {
    frm_stop("drop1() compares fixed effects; refit with REML = FALSE",
             call. = FALSE)
  }
  if (length(object$spec$responses) > 1) {
    frm_stop("drop1() is not supported for multivariate fits", call. = FALSE)
  }
  if (fit_prior_density(object)) {
    prior_lrt_refusal("drop1()", "this fit has")
  }
  # the refits below edit the main formula, which a family without a mu
  # (categorical, multinomial, the simplex families, a mixture) gives to
  # every location predictor that has no formula of its own; the scope
  # is read off the first of those
  rs <- object$spec$responses[[1L]]
  dp_main <- "mu"
  if (!"mu" %in% names(rs$dpars)) {
    own <- names(object$bform[["pforms"]] %||% list())
    loc <- setdiff(rs$family[["primary_dpars"]] %||% rs$primary_dpars, own)
    if (!length(loc)) {
      frm_stop("drop1() drops a term from the main formula, and every ",
               "location predictor of this '", rs$family[["family"]],
               "' fit has a formula of its own (",
               paste(own, collapse = ", "), "), so none reads it. Compare ",
               "the refits you mean with anova()", call. = FALSE)
    }
    dp_main <- loc[1L]
  }
  tt <- drop1_terms(object, dp_main)
  labs <- attr(tt, "term.labels")
  if (missing(scope)) {
    scope <- stats::drop.scope(tt)
  } else if (!is.character(scope)) {
    scope <- attr(stats::terms(stats::update.formula(
      stats::formula(tt), scope)), "term.labels")
  }
  bad <- setdiff(scope, labs)
  if (length(bad)) {
    frm_stop("scope is not a subset of the term labels: ",
             paste(bad, collapse = ", "), call. = FALSE)
  }

  ll0 <- logLik(object)
  df0 <- as.vector(loglik_df(object))
  if (is.na(df0)) {
    frm_stop("drop1(): ", attr(loglik_df(object), "df_why"), call. = FALSE)
  }
  aic0 <- -2 * as.numeric(ll0) + k * df0
  n_sc <- length(scope)
  ddf <- aic <- lrt <- rep(NA_real_, n_sc)
  # the data the fit holds, not the data the call names: the model
  # frame has `log(x2)` and no `x2` to evaluate it again, and the
  # workspace object may be gone or changed. These are the fit's own
  # rows, so every refit is on the sample the fit's likelihood is on
  # The kept terms keep the fit's bases (the channel's predvar_map), as
  # stats::drop1() keeps the fit's design columns, and their names
  rd <- fit_refit_data(object)
  held <- !is.null(rd)
  if (!held) rd <- object$frame[["data_frame"]]
  # Everything else the refit needs goes in by value too, from the fit:
  # the call's own arguments were evaluated in the formula's
  # environment, so `family = fam` from a function's frame was not
  # found. The family travels on the bf() object. The stored prior is
  # marked as update() marks it, so a bounds-only specification on the
  # dropped term's coefficient is dropped from that refit
  ctl <- object$control %||% frmtmb_control()
  ctl$verbose <- FALSE
  pri <- object$prior
  if (inherits(pri, "frmtmb_priorlist")) {
    pri <- structure(pri, allow_invalid_prior = TRUE, drop_who = "drop1()")
  }
  args <- list(data = rd, REML = FALSE, control = ctl, prior = pri,
               data2 = object$data2 %||% list(),
               quadrature = isTRUE(object$quadrature),
               importance = object$importance$draws %||% 0L,
               drop_unused_levels =
                 object$frame[["drop_unused_levels"]] %||% TRUE)
  me0 <- fit_me_keys(object)
  me_gone <- character(0)
  for (i in seq_len(n_sc)) {
    nb <- object$bform
    nf <- stats::update.formula(nb$formula,
                                paste(". ~ . -", scope[i]))
    environment(nf) <- environment(nb$formula)
    nb$formula <- nf
    if (held) args$data <- refit_channel(rd, formula = nb, fit = object)
    fit_i <- do.call(frm, c(list(formula = nb), args), quote = TRUE)
    # a refit without a me() call has lost that variable's measurements
    # from its likelihood, which is then of other data
    if (!identical(fit_me_keys(fit_i), me0)) {
      me_gone <- c(me_gone, scope[i])
      next
    }
    ll_i <- logLik(fit_i)
    df_i <- loglik_df(fit_i)
    if (is.na(df_i)) {
      # a refit whose degrees of freedom are unknown gives no test, and
      # the row would otherwise be NA without a reason
      frm_stop("drop1(): the refit without ", scope[i], " has no degrees ",
               "of freedom to compare: ",
               attr(df_i, "df_why") %||% "logLik() gives none",
               call. = FALSE)
    }
    ddf[i] <- df0 - as.vector(df_i)
    aic[i] <- -2 * as.numeric(ll_i) + k * as.vector(df_i)
    lrt[i] <- 2 * (as.numeric(ll0) - as.numeric(ll_i))
  }
  if (length(me_gone)) me_rows_message("drop1()", me_gone, "leaves out")
  tab <- data.frame(Df = c(NA, ddf), AIC = c(aic0, aic),
                    row.names = c("<none>", scope), check.names = FALSE)
  if (test == "Chisq") {
    tab$LRT <- c(NA, lrt)
    tab$`Pr(>Chi)` <- c(NA, lrt_pvalue(lrt, ddf))
  }
  structure(tab, class = c("anova", "data.frame"),
            heading = c("Single term deletions\n",
                        paste("Model:", model_label(object)), ""))
}

#' The terms drop1() deletes: every term of the main formula but the
#' random-effect and autocorrelation terms. `terms(fit)` is the terms of
#' the fixed design only, which the parser builds after it has taken
#' `mo()`, `me()`, `cs()`, `gp()` and the smooths out, so through 0.81.0
#' `y ~ mo(k) + z` listed only `z` and said nothing. A nonlinear formula,
#' or one terms() cannot read alone, keeps the fixed design's terms.
#'
#' @noRd
drop1_terms <- function(object, dpar) {
  fixed <- function() terms(object, dpar = dpar)
  f <- object$bform[["formula"]]
  if (!inherits(f, "formula") || isTRUE(object$bform[["nl"]]) ||
        length(object$bform[["nlforms"]])) {
    return(fixed())
  }
  tt <- tryCatch(stats::terms(reformulas::nobars(f)),
                 error = function(e) NULL)
  if (is.null(tt)) return(fixed())
  labs <- attr(tt, "term.labels")
  ac <- vapply(labs, function(l) {
    length(called_functions(str2lang(l), autocor_term_names())) > 0L
  }, NA)
  if (!any(ac)) return(tt)
  if (all(ac)) {
    return(stats::terms(stats::update.formula(stats::formula(tt), . ~ 1)))
  }
  stats::drop.terms(tt, which(ac), keep.response = TRUE)
}

#' The `me()` calls a fit's likelihood holds measurements for, as
#' anova() compares them.
#'
#' @noRd
fit_me_keys <- function(fit) {
  sort(vapply(fit$frame[["me"]]$terms %||% list(), `[[`, "", "key"))
}

#' The `me()` calls written in one term label.
#'
#' @noRd
me_keys_in <- function(e) {
  if (is_me_call(e)) return(deparse1(e))
  if (!is.call(e)) return(character(0))
  out <- character(0)
  for (i in seq_along(e)[-1L]) {
    if (identical(e[[i]], quote(expr = ))) next
    out <- c(out, me_keys_in(e[[i]]))
  }
  out
}

#' Say which rows of a drop1() or add1() table are NA because their
#' refit changes the me() calls, and so the data, of the likelihood.
#'
#' @noRd
me_rows_message <- function(what, rows, verb) {
  frm_message(what, ": no statistics for ",
              paste0("`", rows, "`", collapse = ", "), ". The refit ",
              verb, " a me() call, and a me() term puts the measurements ",
              "of its noisy variable into the likelihood, so that refit ",
              "is a likelihood of other data, as anova() says. Test a ",
              "me() coefficient with its Wald test in summary() or with ",
              "confint(method = \"profile\")")
}

#' @rdname drop1.frmtmb_fit
#' @export
add1.frmtmb_fit <- function(object, scope, ...) {
  # stats::add.scope() reads terms(object), the fixed design's terms, so
  # a mo(), me() or smooth term the fit has looked absent: through 0.81.0
  # `~ . + me(x, sdx):z` on y ~ me(x, sdx) + z offered me(x, sdx) again,
  # with Df 0, and never the interaction. The fit's whole formula, its
  # random-effect terms included, is what a term is added to.
  f <- object$bform[["formula"]]
  if (!missing(scope) && !is.null(scope) && !is.character(scope) &&
        inherits(f, "formula") && !isTRUE(object$bform[["nl"]]) &&
        !length(object$bform[["nlforms"]])) {
    tt <- tryCatch(stats::terms(f), error = function(e) NULL)
    if (!is.null(tt)) {
      scope <- stats::add.scope(tt, stats::update.formula(f, scope))
    }
  }
  # a nonlinear fit keeps stats' own reading, made here so that its
  # labels pass through the bar-term repair below too
  if (!missing(scope) && !is.null(scope) && !is.character(scope)) {
    scope <- stats::add.scope(object, stats::update.formula(object, scope))
  }
  # add1.default() refits update(fit, ~ . + <label>), and the label of a
  # bar term has no parentheses: `~ . + 1 | g` parses as `(. + 1) | g`,
  # so through 0.81.0 the refit was y ~ (x + 1 | g), a random slope in
  # place of the fixed one (LRT 128.62 on Df 2, where y ~ x + (1 | g)
  # gives 133.54 on Df 1). step() passes the labels as characters.
  if (!missing(scope) && is.character(scope)) {
    bar <- grepl("|", scope, fixed = TRUE) &
      !vapply(scope, function(l) {
        e <- tryCatch(str2lang(l), error = function(err) NULL)
        is.call(e) && identical(e[[1L]], as.name("("))
      }, NA)
    scope[bar] <- paste0("(", scope[bar], ")")
  }
  tab <- utils::getS3method("add1", "default")(object, scope, ...)
  me0 <- fit_me_keys(object)
  new_me <- vapply(rownames(tab), function(l) {
    if (identical(l, "<none>")) return(FALSE)
    e <- tryCatch(str2lang(l), error = function(err) NULL)
    !is.null(e) && length(setdiff(me_keys_in(e), me0)) > 0L
  }, NA)
  if (any(new_me)) {
    cols <- intersect(names(tab), c("Df", "AIC", "LRT", "Pr(>Chi)"))
    tab[new_me, cols] <- NA
    me_rows_message("add1()", rownames(tab)[new_me], "adds")
  }
  tab
}

#' Does a formula carry a `.` term, which is what makes it a delta
#' against an existing formula rather than a complete one? Both
#' [stats::update()] spellings have one: the one-sided `~ . + z` and
#' the dotted-LHS `. ~ . + z`.
#'
#' @noRd
formula_has_dot <- function(f) {
  has <- function(e) {
    if (is.name(e)) return(identical(as.character(e), "."))
    if (!is.call(e)) return(FALSE)
    parts <- as.list(e)[-1L]
    for (p in parts) {
      if (identical(p, quote(expr = ))) next
      if (has(p)) return(TRUE)
    }
    FALSE
  }
  has(f)
}

#' Apply an update formula (`~ . + z` or `. ~ . + z`, the
#' [stats::update.formula] and brms spellings) to the stored model
#' formula. The whole `bf()` goes back into the call, so dpar formulas,
#' fixed dpar values and the family survive the update.
#'
#' @noRd
update_delta_formula <- function(object, f) {
  bform <- object$bform
  if (inherits(bform, "frmtmb_mvformula")) {
    frm_stop("An update formula written as a delta does not say which ",
             "response it changes. Pass the complete mvbf() as `formula`",
             call. = FALSE)
  }
  # nlf() on mu makes the response formula's right-hand side a body too,
  # whether or not nl = TRUE was written
  nl_mu <- isTRUE(bform$nl) ||
    length(intersect(all.vars(reformulas::RHSForm(bform$formula)),
                     names(bform$nlforms %||% list()))) > 0L
  if (nl_mu) {
    frm_stop("An update formula written as a delta cannot be applied to a ",
             "nonlinear formula, whose right-hand side is an expression ",
             "and not a sum of terms. Pass the complete ",
             "bf(..., nl = TRUE) as `formula`", call. = FALSE)
  }
  new <- stats::update.formula(bform$formula, f)
  environment(new) <- environment(bform$formula)
  bform$formula <- new
  bform
}

#' Apply a [bf()] whose location formula is a delta (`bf(~ .)`,
#' `bf(. ~ . + z, sigma ~ x)`) to the stored model formula, as
#' `brms:::update.brmsformula()` does: the location formula is updated
#' with [stats::update.formula()], or kept as it is when the delta is
#' only `.` and the model is nonlinear; the parameter formulas,
#' constants and equations of both are pooled, a later one replacing an
#' earlier one of the same name; and the family of the delta wins over
#' the stored one.
#'
#' @noRd
update_delta_bform <- function(object, new) {
  old <- object$bform
  if (inherits(old, "frmtmb_mvformula")) {
    # brms refuses this too: "Updating formulas of multivariate models
    # is not yet possible"
    frm_stop("A bf() written as a delta cannot update a multivariate ",
             "model, because it names no response. Pass the complete ",
             "mvbf() as `formula`", call. = FALSE)
  }
  f <- new$formula
  only_dot <- !length(setdiff(all.vars(reformulas::RHSForm(f)), ".")) &&
    (length(f) == 2L || identical(all.vars(f[[2L]]), "."))
  out <- if (only_dot) {
    old
  } else {
    update_delta_formula(object, f)
  }
  out <- update_pool_pars(out, old, new)
  if (!is.null(new$family)) out$family <- new$family
  if (!is.null(new$nl)) out$nl <- isTRUE(out$nl) || isTRUE(new$nl)
  for (nm in c("center", "cmc")) {
    if (!is.null(new[[nm]])) out[[nm]] <- new[[nm]]
  }
  out
}

#' A complete formula or [bf()] on a univariate model, read as
#' `brms:::update.brmsfit()` reads it: it replaces the location formula,
#' and the stored parameter formulas, constants and equations are
#' pooled with its own, a later one replacing an earlier one of the same
#' name. A plain formula takes the stored model's `nl`. `NULL` when the
#' stored model has nothing to pool, so that the call keeps the formula
#' as the user wrote it.
#'
#' @noRd
update_complete_bform <- function(object, new) {
  old <- object$bform
  if (!inherits(old, "frmtmb_formula") ||
        inherits(old, "frmtmb_mvformula") ||
        inherits(new, "frmtmb_mvformula")) {
    return(NULL)
  }
  if (!length(c(old$pforms, old$pfix, old$nlforms))) return(NULL)
  if (!inherits(new, "frmtmb_formula")) new <- bf(new, nl = isTRUE(old$nl))
  if (isTRUE(old$nl)) {
    frm_message("Argument 'formula.' will completely replace the original ",
                "formula in non-linear models.")
  }
  nlf <- c(old$nlforms, new$nlforms)
  new$nlforms <- nlf[!duplicated(names(nlf), fromLast = TRUE)]
  update_pool_pars(new, old, new)
}

#' A pooled `bf()` object written back as the `frmtmb::bf()` call that
#' builds it, for the stored call of an updated fit. `NULL` where the
#' object holds something a plain `bf()` call cannot say (an `nlf()`
#' formula), and the caller then stores the object.
#'
#' @noRd
bform_call <- function(b) {
  if (length(b$nlforms)) return(NULL)
  cl <- as.call(c(list(quote(frmtmb::bf), b$formula), unname(b$pforms),
                  b$pfix))
  if (isTRUE(b$nl)) cl$nl <- TRUE
  for (nm in c("center", "cmc", "autocor")) {
    if (!is.null(b[[nm]])) cl[[nm]] <- b[[nm]]
  }
  if (!is.null(b$family)) cl$family <- family_call_of(b$family)
  cl
}

#' The formula an updated fit's call records for a delta that
#' `update()` resolved to a [bf()] object: the plain formula when that is
#' all the object holds besides a family the call states elsewhere (its
#' `family` argument, or the default gaussian), and otherwise the `bf()`
#' call that builds it (`bform_call()`). The object itself where no call
#' can say it (an `nlf()` formula).
#'
#' @noRd
update_shown_formula <- function(b, family_arg) {
  if (length(b$nlforms)) return(b)
  default_fam <- identical(unclass(b$family), unclass(default_family()),
                           ignore.environment = TRUE,
                           ignore.bytecode = TRUE, ignore.srcref = TRUE)
  if (family_arg || default_fam) b$family <- NULL
  extra <- c(b$pforms, b$pfix, b$nlforms,
             b[c("center", "cmc", "autocor")])
  if (is.null(b$family) && !isTRUE(b$nl) &&
        !length(Filter(Negate(is.null), extra))) {
    return(b$formula)
  }
  bform_call(b)
}

#' The constructor call of a family, as `frmtmb::student(link_sigma =
#' "identity")`, when the call can say everything the family holds;
#' otherwise the family object itself. It can only when every formal of
#' the constructor is a link, since an option such as `huber(k = 3)`,
#' `whittle(tapers = 4)` or frmtmb.survival's `cox(df = 6)` lives in the
#' family's closures and not in any field a comparison could read, and
#' when the evaluated call is `identical()` to the family on everything
#' but environments.
#'
#' @noRd
family_call_of <- function(fam) {
  lk <- function(f) {
    vapply(f[["links"]], function(l) {
      if (is.list(l)) l[["name"]] %||% NA_character_ else as.character(l)
    }, "")
  }
  nm <- fam[["family"]]
  pkg <- if (exists(nm, envir = asNamespace("frmtmb"), inherits = FALSE)) {
    "frmtmb"
  } else if (exists(nm, envir = asNamespace("stats"), inherits = FALSE)) {
    "stats"
  }
  if (is.null(pkg) || !is.character(nm) || length(nm) != 1L) return(fam)
  ctor <- get(nm, envir = asNamespace(pkg))
  if (!is.function(ctor)) return(fam)
  fmls <- names(formals(ctor))
  # a pooled update() wrote huber(k = 3) as huber() and refitted at the
  # default k without a word; only a constructor of links alone is safe
  if (!all(fmls == "link" | startsWith(fmls, "link_"))) return(fam)
  links <- lk(fam)
  cl <- as.call(list(call("::", as.name(pkg), as.name(nm))))
  for (dp in names(links)) {
    a <- if (dp == "mu") "link" else paste0("link_", dp)
    if (a %in% names(formals(ctor))) cl[[a]] <- links[[dp]]
  }
  back <- tryCatch(as_frmtmb_family(eval(cl, baseenv())),
                   error = function(e) NULL)
  if (is.null(back) || !identical(back[["family"]], nm) ||
        !identical(lk(back), links) ||
        !identical(unclass(back), unclass(fam), ignore.environment = TRUE,
                   ignore.bytecode = TRUE, ignore.srcref = TRUE)) {
    return(fam)
  }
  cl
}

#' The parameter formulas, constants and equations of a stored model and
#' of an update pooled into `out`, a later one replacing an earlier one
#' of the same name with brms's message, as `update.brmsformula()` pools
#' them.
#'
#' @noRd
update_pool_pars <- function(out, old, new) {
  pars <- c(old$pforms, old$pfix, new$pforms, new$pfix)
  dup <- duplicated(names(pars), fromLast = TRUE)
  if (any(dup)) {
    frm_message("Replacing initial definitions of parameters ",
                paste(unique(names(pars)[dup]), collapse = ", "))
    pars <- pars[!dup]
  }
  is_form <- vapply(pars, inherits, NA, "formula")
  out$pforms <- pars[is_form]
  out$pfix <- pars[!is_form]
  check_dpar_equations(out$pfix,
                       c(names(out$pforms), names(out$nlforms)))
  out
}

#' Update and refit a model
#'
#' Re-evaluates the stored [frm()] call with the given arguments
#' replaced. Any `frm()` argument can be updated by name.
#'
#' The formula argument is `formula.`, as in [stats::update()] and in
#' brms; `formula = ` reaches it by partial matching. A formula
#' carrying a `.` is a delta applied to the stored `mu` formula with
#' [stats::update.formula] semantics - one-sided `~ . + z`, dotted
#' `. ~ . + z`, or a changed response `z ~ . + x` - and keeps the dpar
#' formulas, the fixed dpar values and the family. A formula or [bf()]
#' with no `.` replaces the stored location formula and, as in brms,
#' keeps the stored parameter formulas, constants and equations, pooled
#' with its own. On a nonlinear model that keeps the nonlinear
#' parameters' formulas, so `update(fit, bf(y ~ a + b, nl = TRUE))`
#' gives the new body the old `a` and `b`, and a plain formula stays
#' nonlinear. brms's `newdata` is accepted as a synonym for `data`.
#'
#' A [bf()] whose location formula is such a delta is read as brms
#' reads it: `update(fit, bf(~ ., family = acat()))` keeps the formula
#' and changes the family, and `bf(. ~ . + z, sigma ~ z)` updates the
#' location formula and adds the parameter formula. The parameter
#' formulas, constants and equations of the stored model and of the
#' delta are pooled, and one of the delta replaces one of the same
#' name, with a message. The family of the delta wins over the `family`
#' argument. On a nonlinear model the delta can only be `~ .`, which
#' keeps the body.
#'
#' The prior of the original fit is carried over. As in brms, a
#' specification in it that matches no parameter of the updated model,
#' such as a class `"cor"` prior after the update removes the last
#' correlation, is dropped. brms drops it silently; frmtmb says which
#' it dropped, in a message. A `prior` given to `update()` is merged
#' with the stored one, as brms merges them: each of its specifications
#' replaces the stored one for the same slot (class, `coef`, `group`,
#' `resp`, `dpar` and `nlpar`), and the stored specifications for every
#' other slot stay. This holds for every spelling [frm()] takes: a
#' [set_prior()] specification, a `brmsprior` from brms's `prior()`, and
#' a table from [default_prior()] or brms's `get_prior()`. As in brms,
#' every row of a table takes its slot, a row with an empty prior too:
#' that slot goes back to its default (flat), so a table from
#' [default_prior()] with one row edited resets every other slot it
#' lists. To keep the stored rows, give only the rows you change.
#' `prior = NULL`, or a prior with no rows, keeps the stored prior, as
#' in brms.
#' The specifications given to `update()` are checked as [frm()] checks
#' a prior, so one that matches no parameter is an error; brms drops it
#' with no message.
#'
#' Without `data` (or `newdata`), the refit reads the data the fit
#' holds, as brms's `update()` does: the model frame and the variables
#' the formula reads through a transform, on the rows the fit used,
#' after `na.action`. A data-dependent basis (`splines::ns()`, `poly()`,
#' `scale()`) keeps the knots, coefficients or center that the fit
#' computed, so `update(fit)` with nothing changed gives the fit. The
#' result does not change when the data object is changed or removed,
#' or after [saveRDS()] and [readRDS()] in a new session.
#'
#' Rows that `na.action` removed from the fit stay out of the refit.
#' This is also true when the update drops the variable that held the
#' missing value. Under `na.action = na.exclude`, the refit pads its
#' residuals and fitted values to the same rows as the fit.
#'
#' A formula that reads a variable the fit does not hold, as
#' `update(fit, ~ . + z)` with a new `z`, reads the `data` of the stored
#' call again, as [stats::update()] does. That is done only when those
#' data still hold the fit's rows and values. Otherwise the update is
#' refused with brms's advice to give the data as `newdata`.
#'
#' The formula, the family, the control, the start, the flags and the
#' `na.action`, `se` and `verbose` of the stored call that `update()`
#' does not replace come from the fit, as in brms. So a fit made inside
#' a function updates where the function's arguments are gone, and an
#' object of the same name in the workspace does not become the model.
#' The new fit's call names them as the
#' stored call did. `evaluate = FALSE` returns the call that `update()`
#' evaluates. It holds those values and the data, so it gives the same
#' refit wherever it is evaluated, as in [stats::step()] and
#' [stats::add1()].
#' The data are in the call by value, so printing the call prints
#' them. The call names the model it was made for: if it is edited
#' before it is evaluated, for example with a new formula, the fit
#' records its own call and does not take the old fit's bases or
#' missing rows.
#'
#' @param object A `frmtmb_fit`.
#' @param formula. A complete formula or [bf()], or a delta such as
#'   `~ . + z` or `. ~ . + z`.
#' @param ... Arguments of [frm()] to replace, e.g. `data`, `family`,
#'   `REML`. `newdata` is accepted for `data`.
#' @param evaluate If `FALSE`, return the updated call instead of the
#'   refitted model.
#' @return A `frmtmb_fit`, or the updated call when
#'   `evaluate = FALSE`.
#' @examples
#' set.seed(3)
#' dd <- data.frame(x = rnorm(60), z = rnorm(60))
#' dd$y <- rnorm(60, 1 + 0.5 * dd$x, 1)
#' fit <- frm(bf(y ~ x), family = gaussian(), data = dd)
#'
#' # a delta on the stored formula, in either spelling
#' fit2 <- update(fit, ~ . + z)
#' formula(fit2)
#' formula(update(fit, . ~ . + z))
#' fit3 <- update(fit, formula. = ~ . - x, newdata = dd[1:40, ])
#' nobs(fit3)
#' @export
update.frmtmb_fit <- function(object, formula., ..., evaluate = TRUE) {
  require_structure_packages(object)
  cl <- object$call
  extras <- match.call(expand.dots = FALSE)$...
  # brms spells the data argument of update() `newdata`
  if ("newdata" %in% names(extras)) {
    if ("data" %in% names(extras)) {
      frm_stop("Give the updated data once: as `data`, or as brms's ",
               "`newdata`, but not both", call. = FALSE)
    }
    names(extras)[names(extras) == "newdata"] <- "data"
  }
  # NULL is the default of brms's newdata: the data of the fit
  new_data <- NULL
  if ("data" %in% names(extras)) {
    new_data <- eval(extras[["data"]], parent.frame())
    if (is.null(new_data)) extras[["data"]] <- NULL
  }
  given <- names(extras)
  for (nm in given) {
    # `start = NULL` removes the argument; assigning NULL to a name the
    # call does not have is an out-of-bounds error, not a no-op
    if (!is.null(extras[[nm]])) {
      cl[[nm]] <- extras[[nm]]
    } else if (nm %in% names(cl)) {
      cl[[nm]] <- NULL
    }
  }
  # stats::step() passes the delta as text, "~ . - x", which
  # stats::update.formula() reads as a formula
  if (!missing(formula.) && is.character(formula.)) {
    formula. <- stats::as.formula(formula.)
  }
  # The variables the updated formula reads that the fit does not hold.
  # A parameter formula's name (`sigma`, a nonlinear `a`) is not one
  new_vars <- character(0)
  if (!missing(formula.)) {
    own <- if (inherits(formula., "frmtmb_formula")) {
      c(names(formula.$pforms), names(formula.$nlforms),
        names(formula.$pfix))
    }
    new_vars <- setdiff(formula_vars(formula.),
                        c(formula_vars(object$bform), own, "."))
  }
  data_given <- "data" %in% given
  stored <- !is.null(fit_refit_data(object))
  # On the fit's own rows the family resolved from the data is the
  # fit's; on other data, a family that reads its categories from the
  # data (categorical()) reads them again
  if (data_given || length(new_vars) || !stored) {
    object$bform <- attr(object$bform, "frmtmb_written") %||% object$bform
  }
  fam_by_formula <- FALSE
  if (!missing(formula.)) {
    # a complete formula goes in unevaluated, so the stored call stays
    # readable; a delta has to be resolved against the stored one
    cl$formula <- if (inherits(formula., "formula") &&
                      (length(formula.) == 2L ||
                         formula_has_dot(formula.))) {
      update_delta_formula(object, formula.)
    } else if (inherits(formula., "frmtmb_formula") &&
                 (length(formula.$formula) == 2L ||
                    formula_has_dot(formula.$formula))) {
      # brms's reading of a bf() delta: the family it carries wins
      # over the family argument (brms:::update.brmsfit())
      if (!is.null(formula.$family)) {
        cl$family <- NULL
        fam_by_formula <- TRUE
      }
      update_delta_bform(object, formula.)
    } else {
      if (inherits(object$bform, "frmtmb_mvformula") ||
            inherits(formula., "frmtmb_mvformula")) {
        # brms's refusal: a complete formula would drop the stored
        # parameter formulas of every response without a word
        frm_stop("Updating formulas of multivariate models is not yet ",
                 "possible. Refit with frm() and the complete mvbf()",
                 call. = FALSE)
      }
      pooled <- if (inherits(formula., c("formula", "frmtmb_formula"))) {
        update_complete_bform(object, formula.)
      }
      if (!is.null(pooled)) {
        # brms's order: the family of formula., then the family
        # argument, then the stored one
        fam <- NULL
        if (!is.null(pooled$family)) {
          cl$family <- NULL
          fam_by_formula <- TRUE
          fam <- pooled$family
        } else if (!("family" %in% given)) {
          fam <- object$bform$family
        }
        pooled$family <- fam
        # the call holds the formula as a bf() call a reader can read,
        # not the evaluated object and the family's closures
        pooled <- bform_call(pooled) %||% pooled
      }
      if (inherits(formula., "frmtmb_formula") && !is.null(formula.$family)) {
        if ("family" %in% names(cl)) cl$family <- NULL
        fam_by_formula <- TRUE
      }
      pooled %||% substitute(formula.)
    }
  }
  # the call the new fit records: the stored call with this update's
  # arguments, which names the data, the family and the control as the
  # user wrote them
  shown <- cl
  if (inherits(cl$formula, "frmtmb_formula")) {
    # a delta resolved to a bf() object, which deparses to thousands of
    # characters of closures; record the call that builds it
    shown$formula <- update_shown_formula(cl$formula,
                                          "family" %in% names(cl))
  }
  # Below, the call that is evaluated takes from the fit by value what
  # the user did not give, as brms's update() takes it from the object:
  # the formula, the family, the control, the start and the flags. A
  # symbol of the stored call names an object of the session the fit
  # was made in: a helper's argument is gone, and a global of the same
  # name would silently become the model
  if (missing(formula.)) {
    bfv <- object$bform
    if ("family" %in% given && inherits(bfv, "frmtmb_mvformula")) {
      # a family given to update() fills every response
      bfv$forms <- lapply(bfv$forms, function(f) {
        f$family <- NULL
        f
      })
    }
    cl$formula <- bfv
  }
  if (!("family" %in% given) && !fam_by_formula &&
        !inherits(object$bform, "frmtmb_mvformula")) {
    cl["family"] <- list(object$bform$family)
  }
  if (!("control" %in% given) && !is.null(object$control)) {
    ctl <- object$control
    # frm() filled the control's verbose from its own `verbose`; a
    # verbose given here wins over it again
    if ("verbose" %in% given) ctl$verbose <- NULL
    cl$control <- ctl
  }
  if (!("start" %in% given) && "start" %in% names(cl)) {
    cl["start"] <- list(object$start)
  }
  flags <- list(REML = isTRUE(object$REML),
                quadrature = isTRUE(object$quadrature),
                importance = object$importance$draws %||% 0L,
                drop_unused_levels =
                  object$frame[["drop_unused_levels"]] %||% TRUE)
  for (nm in names(flags)) {
    if (!(nm %in% given) && nm %in% names(cl)) cl[[nm]] <- flags[[nm]]
  }
  # the values frm() read for these, where the fit records them (a fit
  # saved before it did keeps the call's expressions)
  ra <- object[["refit_args"]]
  for (nm in intersect(names(ra), setdiff(names(cl), given))) {
    cl[nm] <- list(ra[[nm]])
  }
  # the stored structural objects go into the call by value, so an
  # update in a session where the original data2 names are gone still
  # assembles; an explicit data2 = in the update wins
  if (length(object$data2) && !("data2" %in% given)) {
    cl$data2 <- object$data2
  }
  # the stored prior goes in by value, marked as brms's update() marks
  # it, so frm() drops a specification the new formula leaves without a
  # parameter (prior_drop_unmatched()); a prior given to this call is
  # merged into it and checked like any other
  if ("prior" %in% given) {
    newp <- eval(extras[["prior"]], parent.frame())
    cl["prior"] <- list(update_merge_prior(object$prior, newp))
  } else if (inherits(object$prior, "frmtmb_priorlist")) {
    cl$prior <- structure(object$prior, allow_invalid_prior = TRUE)
  }
  cl[[1L]] <- quote(frmtmb::frm)
  # The data. brms's update() refits on the data the fit holds, so the
  # answer does not change when the workspace does, and survives
  # saveRDS(); the fit's bases and NA rows go with them, so a refit with
  # nothing changed is the fit. A variable the fit does not hold is read
  # from the call's data, as stats::update() reads it, but only from
  # data that still hold the fit's, so that add1() works and a changed
  # object cannot become the model; brms refuses every such case
  # the formula and family as values: the channel names the call it
  # was made for by them (refit_channel_for())
  if (is.language(cl$formula)) {
    fv <- eval(cl$formula, parent.frame())
    cl$formula <- if (inherits(fv, "formula")) bf(fv) else fv
  }
  if ("family" %in% given && is.language(cl[["family"]])) {
    cl["family"] <- list(eval(cl[["family"]], parent.frame()))
  }
  fv <- cl[["formula"]]
  famv <- cl[["family"]]
  if (!data_given && !missing(formula.)) refit_response_guard(object, fv)
  if (data_given) {
    cl$data <- refit_channel(new_data, fv, famv, call = shown)
  } else if (stored && !length(new_vars)) {
    cl$data <- refit_channel(fit_refit_data(object, "data"), fv, famv,
                             call = shown, fit = object)
  } else if (stored) {
    # where update() is called, then the formula's environment, where
    # stats::add1() evaluates the call update(evaluate = FALSE) returns
    fenv <- environment(object$bform$formula %||%
                          object$bform$forms[[1L]]$formula)
    cd <- NULL
    for (e in list(parent.frame(), fenv)) {
      if (!is.environment(e)) next
      cd <- tryCatch(eval(object$call[["data"]], e),
                     error = function(err) NULL)
      if (!is.null(cd)) break
    }
    # a refit()'s response is not its call's data's, and goes along
    if (!refit_data_matches(object, cd,
                            !is.null(refit_response(object)))) {
      frm_stop("New variables found: ",
               paste0("'", new_vars, "'", collapse = ", "),
               "\nPlease supply your data again via argument 'newdata'. ",
               "The fit holds its data without ",
               if (length(new_vars) == 1L) "this variable" else "these",
               ", and the data its call names (",
               data_label(object$call[["data"]]), ") ",
               if (is.null(cd)) "are gone" else
                 "no longer hold the data the model was fitted to",
               call. = FALSE)
    }
    cl$data <- refit_channel(cd, fv, famv, call = shown)
    attr(cl$data, "frmtmb_refit")$response <- refit_response(object)
  }
  if (!evaluate) return(cl)
  eval(cl, parent.frame())
}


#' The prior an `update(prior = )` refits with: brms's merge.
#'
#' brms's `update.brmsfit()` binds the new prior to the stored user
#' specifications and drops a stored one whose slot the new prior
#' fills, so a new specification wins its slot and the others stay; on
#' brms 2.23.0 a stored `normal(0, 0.05)` on `b_x` stays through
#' `update(fit, prior = prior(exponential(2), class = sigma))`.
#' Only the stored rows are marked as
#' droppable (`prior_drop_unmatched()`): brms also drops a NEW row that
#' matches nothing, silently, where frm() refuses the same row written
#' directly, and a row the user just wrote is checked as they wrote it.
#'
#' A row of a prior table (a `brmsprior` or a [default_prior()] table)
#' takes its slot even when its prior is empty: brms binds the new rows
#' ahead of the stored ones and drops the stored row of each slot a new
#' row names (update.R lines 150 to 155), so `""` returns the slot to
#' its default. On a stored `normal(0, 0.05)` on `b_x`, a one-row table
#' `b x` with prior `""` gives a flat `b_x` in brms 2.23.0.
#' A prior with no rows (`NULL`,
#' `empty_prior()`) keeps the stored prior.
#'
#' @noRd
update_merge_prior <- function(old, new) {
  # the slots of a table's rows are read before the translation, which
  # skips a row with no prior and would lose the slot it names
  row_slots <- if (inherits(new, c("brmsprior", "frmtmb_prior_rows"))) {
    prior_table_slots(new)
  } else {
    character(0)
  }
  # every spelling is read as frm() reads it: a brmsprior or a prior
  # table left untranslated here REPLACED the stored prior, while the
  # set_prior() spelling of the same rows merged
  old <- as_priorlist(old)
  new <- as_priorlist(new)
  stored <- inherits(old, "frmtmb_priorlist") && length(old) > 0L
  # brms reads a prior with no rows as "keep the stored one"
  if (is.null(new) && !length(row_slots)) {
    if (stored) return(structure(old, allow_invalid_prior = TRUE))
    return(old)
  }
  if (!length(old)) return(new)
  if (stored && (is.null(new) || inherits(new, "frmtmb_priorlist"))) {
    if (!is.null(new)) check_prior_slots(new)
    taken <- c(row_slots, vapply(unclass(new %||% list()),
                                 prior_spec_slot, ""))
    keep <- !vapply(unclass(old), prior_spec_slot, "") %in% taken
    if (!any(keep)) return(new)
    return(structure(c(unclass(new %||% list()), unclass(old)[keep]),
                     class = "frmtmb_priorlist",
                     allow_invalid_prior = TRUE,
                     update_strict = c(rep(TRUE, length(new)),
                                       rep(FALSE, sum(keep)))))
  }
  new
}

#' The slot of every row of a prior table, `prior_spec_slot()`'s key,
#' empty rows included. A row is read as written: its class and `dpar`
#' are the spelling `spec_spelling()` gives a specification, so `class
#' = "sigma"` is the slot `set_prior(class = "sigma")` fills.
#'
#' @noRd
prior_table_slots <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  cell <- function(nm, i) {
    v <- if (nm %in% names(x)) x[[nm]][[i]] else ""
    if (is.null(v) || is.na(v)) "" else as.character(v)
  }
  vapply(seq_len(nrow(x)), function(i) {
    cls <- cell("class", i)
    prior_spec_slot(list(class = if (nzchar(cls)) cls else "b",
                         coef = cell("coef", i),
                         group = cell("group", i), resp = cell("resp", i),
                         dpar = cell("dpar", i), nlpar = cell("nlpar", i)))
  }, "")
}

#' Likelihood profiles
#'
#' Wraps [TMB::tmbprofile()] per parameter. The returned objects have
#' `plot()` and `confint()` methods (from TMB).
#'
#' @param fitted A `frmtmb_fit`.
#' @param parm Parameter names or indices. Required; profiling is not
#'   free, so there is no all-parameters default. The names are the
#'   ones [confint()] takes, in any of its three spellings: internal
#'   (`theta_1`, `tarsus_(Intercept)`), parenthesis-free
#'   (`tarsus_Intercept`), or a one-to-one natural-scale alias
#'   (`sd_dam__Intercept`). The profile is of the internal parameter
#'   either way - a log standard deviation, not a standard deviation -
#'   and the returned element keeps the internal name. For a profile of
#'   a natural-scale quantity itself, including one that mixes several
#'   parameters, use `hypothesis(method = "profile")`.
#' @param ... Passed to [TMB::tmbprofile()].
#' @return A `tmbprofile` data frame, or a named list of them when
#'   `parm` has length above one.
#' @examples
#' set.seed(1)
#' dd <- data.frame(x = rnorm(100), g = factor(rep(1:10, 10)))
#' dd$y <- rnorm(100, 1 + 0.5 * dd$x + rnorm(10, 0, 0.8)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#'
#' # parameter names are the confint() row names, with or without the
#' # parentheses, or a one-to-one natural-scale alias
#' rownames(confint(fit))
#' pr <- profile(fit, "theta_1")
#' identical(profile(fit, "(Intercept)"), profile(fit, "Intercept"))
#' plot(pr)
#' # TMB's confint() reads the interval off the profile
#' confint(pr)
#'
#' # several parameters at once return a named list
#' prs <- profile(fit, c("x", "theta_1"))
#' names(prs)
#' @export
profile.frmtmb_fit <- function(fitted, parm, ...) {
  require_fit_packages(fitted)
  # before `parm` is read: a nested fit refuses every parameter, so a
  # missing one is not the error to report
  quad_nested_refuse_profile(fitted, "profile()")
  nm <- outer_par_names(fitted)
  idx <- resolve_par_index(fitted, parm, "profile")
  out <- lapply(idx, function(i) {
    profile_run(fitted, i, TMB::tmbprofile, trace = FALSE, ...)
  })
  names(out) <- nm[idx]
  if (length(out) == 1L) out[[1L]] else out
}

## hypothesis(): the expression environment and its parameter mapping.

#' Parameter values without any covariance machinery (usable on refits
#' inside a bootstrap without triggering sdreport).
#'
#' @noRd
hyp_vals_only <- function(fit) {
  est <- fit$estimates
  bd <- est[["betad"]]
  if (length(fx <- fit$frame[["betad_fixed_idx"]])) bd <- bd[-fx]
  vals <- c(est[["beta"]], bd,
            est[["theta"]], est[["thetaac"]], est[["thetar"]])
  comp <- c(rep("beta", length(est[["beta"]])), rep("betad", length(bd)),
            rep("theta", length(est[["theta"]])),
            rep("thetaac", length(est[["thetaac"]])),
            rep("thetar", length(est[["thetar"]])))
  # the ordinal thresholds and the category-specific coefficients: brms
  # reports both as parameters, and without them variables() listed 3 of
  # 9 names on an ordinal fit and hypothesis() could not reach a
  # threshold at all
  for (cp in ord_extra_comps(fit)) {
    v <- est[[cp]]
    vals <- c(vals, v)
    comp <- c(comp, rep(cp, length(v)))
  }
  # the me() hyperparameters, which brms reports as meanme_, sdme_ and
  # corme__ variables
  for (cp in me_comps(fit)) {
    v <- est[[cp]]
    vals <- c(vals, v)
    comp <- c(comp, rep(cp, length(v)))
  }
  # a logistic-normal fit's correlation chart, which brms reports as
  # lncor__b__c variables
  for (cp in simplex_extra_comps(fit)) {
    v <- est[[cp]]
    vals <- c(vals, v)
    comp <- c(comp, rep(cp, length(v)))
  }
  # the mo() simplexes, which brms reports as simo_ variables; without
  # them variables() of a fit had none and the draws had them all
  for (cp in mo_extra_comps(fit)) {
    v <- est[[cp]]
    vals <- c(vals, v)
    comp <- c(comp, rep(cp, length(v)))
  }
  list(vals = vals, comp = comp)
}

#' The parameter-template components that hold the coordinates of the
#' `mo()` simplexes (`zeta<j>`), in template order.
#'
#' @noRd
mo_extra_comps <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  z <- unlist(lapply(fit$frame[["linpreds"]], function(lp) {
    vapply(lp[["mo"]] %||% list(), function(mi) mi[["zeta"]] %||% "", "")
  }), use.names = FALSE)
  z <- intersect(unique(z[nzchar(z)]), names(tpl))
  z[lengths(tpl[z]) > 0L]
}

#' Put the `mo()` simplexes under brms's names, `simo_<label>1[k]`, for
#' `hyp_env_vals()`. A two-category term has one weight, fixed at 1, as
#' brms reports it.
#'
#' @noRd
mo_put_simplex <- function(fit, vals, comp, put) {
  for (lp in fit$frame[["linpreds"]]) {
    pre <- brms_lp_prefix(fit, lp)
    for (mi in lp[["mo"]] %||% list()) {
      if (!isTRUE(mi[["D"]] >= 1L)) next
      lab <- brms_rename(mi[["label"]])
      nm <- paste0("simo", if (nzchar(pre)) paste0("_", pre), "_", lab,
                   "1[", seq_len(mi[["D"]]), "]")
      z <- vals[comp == (mi[["zeta"]] %||% "")]
      w <- if (mi[["D"]] == 1L) 1 else mo_simplex(z, mi[["chart"]])
      if (length(w) != length(nm)) next
      for (k in seq_along(nm)) put(nm[k], w[k])
    }
  }
  invisible(NULL)
}

#' The parameter-template components that hold an ordinal fit's
#' thresholds and its `cs()` coefficients.
#'
#' They are `extra_names` components rather than coefficients, so the
#' coefficient machinery never saw them. They are parameters all the
#' same, and brms names them `b_Intercept[k]` and `bcs_<term>[k]`.
#'
#' @noRd
ord_extra_comps <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  out <- character(0)
  for (r in names(fit$spec$responses)) {
    # an ordinal mixture's components each hold a block, tau_raw<k>, or
    # share the one tau_raw
    mx <- fit$spec$responses[[r]]$family[["mix"]][["ord"]]
    for (nm0 in unique(mx$tau_names %||% "tau_raw")) {
      nm <- extra_tpl_name(fit$frame, r, nm0)
      if (length(tpl[[nm]])) out <- c(out, nm)
    }
  }
  for (lp in fit$frame[["linpreds"]]) {
    for (ct in lp[["cs"]] %||% list()) out <- c(out, ct[["par"]])
  }
  intersect(unique(out), names(tpl))
}

#' The thresholds themselves, from the internal vector, through the map
#' the family declares.
#'
#' @noRd
ord_threshold_values <- function(fam, raw) {
  f <- fam[["post"]][["ord_thresholds"]]
  if (is.null(f)) raw else f(raw)
}

#' Values plus joint covariance of (beta, estimated betad, theta,
#' thetaac, thetar). ML: straight from cov.fixed in opt$par order
#' (outer_pos maps back into the full outer vector for tmbroot
#' lincombs). REML: beta is integrated out, so the blocks come from the
#' joint precision.
#'
#' `V` is the covariance as vcov() shows it, NaN in the rows of a
#' parameter without a standard error. A product of it spreads that NaN
#' to every row, including ones the data determine (VarCorr() on a fit
#' with a group sd at 0 lost the other groups' and the residual sd's
#' errors). So a delta method reads `Vp`, the
#' covariance without the lost directions, through hyp_prop_var(),
#' which gives NaN exactly to the rows that move along them (`jc`, the
#' null basis of jc_nonest()). Without a lost parameter `Vp` is `V` and
#' `jc` is NULL.
#'
#' @noRd
hyp_par_cov <- function(fit, extra = character(0)) {
  # `extra`: further template components a caller needs the joint
  # covariance of (interop_vcov(): the mo() simplexes)
  comps <- c("beta", "betad", "theta", "thetaac", "thetar",
             ord_extra_comps(fit), me_comps(fit), simplex_extra_comps(fit),
             mo_extra_comps(fit), extra)
  if (!fit$REML && !isTRUE(fit$control$profile)) {
    sdr <- sdr_of(fit)
    V <- sdr$cov.fixed
    rn <- rownames(V)
    keep <- which(rn %in% comps)
    # par.fixed equals opt$par at the optimum (this branch is never
    # taken under control profile = TRUE)
    Vp <- if (!is.null(sdr$se_null) && !is.null(sdr$cov_fixed_prop)) {
      sdr$cov_fixed_prop[keep, keep, drop = FALSE]
    } else V[keep, keep, drop = FALSE]
    list(vals = unname(sdr$par.fixed[keep]), comp = rn[keep],
         V = V[keep, keep, drop = FALSE], outer_pos = keep,
         n_outer = length(fit$opt$par), Vp = Vp,
         # Vp = root root' where the fit holds a factor (se_reparam_cov())
         root = if (!is.null(sdr$cov_fixed_root)) {
           sdr$cov_fixed_root[keep, , drop = FALSE]
         },
         jc = if (!is.null(sdr$se_null)) {
           list(null = sdr$se_null, flat = sdr$se_null_flat,
                units = fit$par_units,
                boundary = se_null_boundary(fit, sdr))
         })
  } else {
    Q <- joint_precision(fit)
    # through the factor of a beta taped in the design's coordinates
    # (sdr_unwhiten())
    jw <- joint_cov_whole(fit, Q)
    Vall <- jw$V
    rn <- rownames(Q)
    keep <- which(rn %in% comps)
    vo <- hyp_vals_only(fit)
    vals <- numeric(length(keep))
    cnt <- stats::setNames(integer(length(comps)), comps)
    for (i in seq_along(keep)) {
      k <- rn[keep[i]]
      cnt[k] <- cnt[k] + 1L
      vals[i] <- vo$vals[vo$comp == k][cnt[k]]
    }
    V <- as.matrix(Vall[keep, keep, drop = FALSE])
    Vp <- V
    jc <- NULL
    sdr <- sdr_of(fit)
    if (!is.null(jw$jc) && length(sdr$se_lost)) {
      # the repaired covariance (joint_cov_whole()), shown and read as
      # the branch above reads cov.fixed and cov_fixed_prop
      jc <- jc_at(jw$jc, keep, V, se_null_boundary(fit, sdr))
      kb <- which(rn[keep] == "beta")
      j <- c(jc$lost_pos, kb[jc_coef_lost(jc, kb)])
      V[j, ] <- NaN
      V[, j] <- NaN
    }
    list(vals = vals, comp = rn[keep], V = V,
         outer_pos = NULL, jc_pos = if (!is.null(jc)) seq_along(keep),
         joint_pos = keep,
         n_outer = length(fit$opt$par), Vp = Vp, jc = jc,
         root = if (!is.null(jw$root)) {
           square_root_rows(jw$root[keep, , drop = FALSE])
         })
  }
}

#' Delta-method variances `diag(G Vp G')` over hyp_par_cov()'s
#' positions, NaN for a row of `G` that moves along a direction the
#' Hessian lost (jc_nonest()). Attribute `lost` marks those rows.
#' Attribute `warn` marks the ones a caller's one warning is about: a
#' row that moves only along variance components at their boundary was
#' named by the fit's boundary message (se_boundary_act()), and saying
#' it again on every VarCorr() would repeat it.
#'
#' @noRd
hyp_prop_var <- function(pc, G) {
  G <- as.matrix(G)
  # through the factor where there is one: G Vp G' formed from Vp loses
  # every digit of a hypothesis that is a fitted value of an
  # ill-conditioned design (jc_rowvar())
  v <- pmax(if (is.null(pc$root)) rowSums((G %*% pc$Vp) * G) else {
    rowSums((G %*% pc$root)^2)
  }, 0)
  pos <- pc$jc_pos %||% pc$outer_pos
  on <- !is.null(pc$jc) && !is.null(pos)
  bad <- if (on) {
    jc_nonest(pc$jc, G, pos)
  } else rep(FALSE, nrow(G))
  warn <- bad
  bcol <- pc$jc$boundary
  if (on && any(bad) && any(bcol)) {
    warn <- bad & jc_nonest(jc_drop_boundary(pc$jc), G, pos)
  }
  v[bad] <- NaN
  attr(v, "lost") <- bad
  attr(v, "warn") <- warn
  v
}

#' Does a limit direction move the hypothesis `f` (of hyp_par_cov()'s
#' values `pc$vals`) by more than `se_limit_move` of its standard error
#' `se` within the direction's level range? The test jc_limit_extrap()
#' makes of a prediction. A parameter at its limit is held at its
#' estimate (se_null_drop_held()), so a hypothesis that reads it kept a
#' standard error: `zi_Intercept + zi_x + zi_z` of a ZIP whose zi_x ran
#' to its end read 2.37 where the value goes to -Inf over that range.
#'
#' @noRd
hyp_limit_moves <- function(fit, pc, f, se) {
  if (!is.finite(se)) return(FALSE)
  sdr <- tryCatch(sdr_of(fit), error = keep_missing(NULL))
  if (!any(sdr$se_lost == "limit")) return(FALSE)
  # the ranges at the positions hyp_par_cov() reads: outer ones on an ML
  # fit, joint ones under REML
  lr <- if (!is.null(pc$joint_pos)) {
    tryCatch(get_joint_cov(fit)$limit_range, error = keep_missing(NULL))
  } else {
    se_limit_ranges_of(fit, sdr)
  }
  at <- pc$joint_pos %||% pc$outer_pos
  if (!length(lr) || is.null(at)) return(FALSE)
  v0 <- pc$vals
  f0 <- f(v0)
  for (e in lr) {
    j <- match(e$pos, at)
    w <- numeric(length(v0))
    w[j[!is.na(j)]] <- e$w[!is.na(j)]
    if (!any(w != 0)) next
    b <- numeric(length(v0))
    if (length(e$base)) b[j[!is.na(j)]] <- e$base[!is.na(j)]
    mv <- 0
    for (t in e$t) mv <- max(mv, abs(f(v0 + b + w * t) - f0), na.rm = TRUE)
    if (mv > se_limit_move * se) return(TRUE)
  }
  FALSE
}

#' Which columns of the null basis of `sdr` (sdr_rescue()) span only
#' variance components at their boundary. A flat subspace
#' (`sdr$se_null_flat`) keeps the small loadings of parameters that keep
#' their standard error, so it is judged by the parameters it names:
#' those whose projection onto it is above its threshold (se_tier3()).
#'
#' @noRd
se_null_boundary <- function(fit, sdr) {
  N <- sdr$se_null
  lost <- sdr$se_lost
  if (!NCOL(N) || !any(lost == "boundary")) return(logical(NCOL(N)))
  bpos <- match(names(lost)[lost == "boundary"], outer_par_names(fit))
  out <- apply(N != 0, 2L, function(nz) any(nz) && all(which(nz) %in% bpos))
  fl <- sdr$se_null_flat
  fc <- intersect(fl$cols %||% integer(0), seq_len(NCOL(N)))
  if (length(fc)) {
    sc <- fl$scale
    sc[!is.finite(sc)] <- 0
    pr <- sqrt(rowSums((N[, fc, drop = FALSE] * sc)^2))
    on <- which(pr > fl$tol)
    out[fc] <- length(on) > 0L && all(on %in% bpos)
  }
  out
}

#' Named list of every variable a hypothesis can name, under brms's
#' names, at one parameter vector:
#'
#' - the coefficients, `b_Intercept`, `b_sigma_Intercept`, `bs_sx_1`;
#' - a distributional parameter nobody wrote a formula for, on its
#'   natural scale, `sigma`, `shape`, `sigma_ya` (`brms_coef_table()`);
#' - the group-level standard deviations and correlations,
#'   `sd_<group>__<coef>` and `cor_<group>__<c1>__<c2>`;
#' - the residual autocorrelation parameters, `ar[1]`, `cosy`;
#' - the residual correlations of a multivariate model,
#'   `rescor__<resp1>__<resp2>`;
#' - the correlations of a logistic_normal() response,
#'   `lncor__<cat1>__<cat2>`;
#' - the hyperparameters of the `me()` terms, `meanme_<coef>`,
#'   `sdme_<coef>` and `corme__<coef1>__<coef2>`.
#'
#' Every name is brms's. brms refuses a model whose renaming gives two
#' coefficients one name, suffixes a clash across predictors with
#' `__1`, and refuses a duplicated group-level effect; the model frame
#' applies the same rules, so a name reaching here twice is a defect and
#' stops rather than keeping one of the two values.
#'
#' @noRd
hyp_env_vals <- function(fit, vals, comp) {
  acc <- new.env(parent = emptyenv())
  acc$vals <- list()
  put <- function(nm, val) {
    if (!is.null(acc$vals[[nm]])) {
      frm_stop("Internal error: two parameters of this model share the ",
               "name '", nm, "'. Please report it with the model formula",
               call. = FALSE)
    }
    acc$vals[[nm]] <- unname(val)
    invisible(NULL)
  }

  cf <- c(vals[comp == "beta"], vals[comp == "betad"])
  tab <- brms_coef_table(fit)
  inv <- attr(tab, "linkinv")
  for (i in which(!tab$natural)) put(tab$brms[i], cf[i])

  th <- vals[comp == "theta"]
  sds_nm <- brms_sds_names(fit)
  # every block's correlations follow every block's standard
  # deviations, where brms's variables() lists them
  cor_nm <- character(0)
  cor_val <- numeric(0)
  # and a smooth's sds_ follows them, brms's order sd, cor, sds, sdgp,
  # lscale (reorder_pars())
  sds_at <- integer(0)
  # in brms's id order, which is the order the dpar formulas were
  # written in and not the frame's (brms_block_order())
  for (bi in brms_block_order(fit)) {
    bk <- fit$frame[["re_blocks"]][[bi]]
    # a smooth's one parameter is brms's smoothing sd, sds_sx_1
    if (!is.na(sds_nm[bi])) {
      sds_at <- c(sds_at, bi)
      next
    }
    # Excluded: the structures whose theta segment is not a set of
    # standard deviations and correlations at all. `smooth` carries one
    # inverse smoothing parameter, `gp`/`hsgp` a marginal sd plus
    # lengthscales, `car` an sd plus a mixing proportion, `spde` a
    # precision and an inverse range. Their summaries live in
    # confint_varcorr() under their own names.
    #
    # Included: gr_cov, gr_prec and equalto, whose registry vcov() is the
    # WITHIN-level covariance brms names sd_<group>__<term>.
    if (cs_is_field(bk)) next
    V <- cs_entry(bk[["covstruct"]])$vcov(th[bk[["theta_idx"]]], bk)
    tn <- brms_re_rnames(fit, bk)
    g <- brms_group_name(bk)
    sds <- sqrt(diag(V))
    for (j in seq_along(sds)) put(paste0("sd_", g, "__", tn[j]), sds[j])
    # an uncorrelated block (diag, brms's cor = FALSE) has no cor_
    # parameter in brms, so it names none
    if (block_has_cor(bk)) {
      C <- stats::cov2cor(V)
      for (j in seq_len(nrow(V) - 1L)) {
        for (k in seq(j + 1L, nrow(V))) {
          cor_nm <- c(cor_nm, paste0("cor_", g, "__", tn[j], "__", tn[k]))
          cor_val <- c(cor_val, C[j, k])
        }
      }
    }
  }
  for (j in seq_along(cor_nm)) put(cor_nm[j], cor_val[j])
  # a smooth is no group id in brms: its sds_ follow the predictors'
  # own order, which is the frame's
  for (bi in sort(sds_at)) {
    put(sds_nm[bi],
        exp(th[fit$frame[["re_blocks"]][[bi]][["theta_idx"]][1L]]))
  }

  # a gp() term's sd and length scales, brms's sdgp_ and lscale_ on
  # brms's scales, which are not standard deviations of a group
  gpv <- gp_brms_values(fit, th)
  for (j in seq_along(gpv)) put(names(gpv)[j], gpv[[j]])

  # distributional parameters on their natural scale, after the group
  # summaries, where brms lists them
  smp <- attr(tab, "simplex")
  in_smp <- unlist(lapply(smp, `[[`, "pos"))
  # with an equated dpar, bf(sigma1 = "sigma2"), listed as brms lists
  # its transformed parameter, holding the target's value
  nr <- brms_natural_rows(fit, tab, setdiff(which(tab$natural), in_smp))
  for (j in seq_along(nr$name)) {
    i <- nr$row[j]
    put(nr$name[j], inv[[i]](cf[i]))
  }
  # a mixture's weights, brms's theta1 ... thetaK, from all K - 1 log
  # ratios at once
  for (s in smp) {
    p <- s$to_simplex(cf[s$pos])
    for (k in seq_along(s$names)) put(s$names[k], p[1L, k])
  }

  thac <- vals[comp == "thetaac"]
  for (ac in fit$frame[["autocor"]] %||% list()) {
    nat <- autocor_natural(thac[ac[["theta_idx"]]], ac)
    for (j in seq_along(nat)) put(names(nat)[j], nat[j])
  }
  for (bk in frame_latres(fit$frame)) {
    nat <- latres_variables(fit, bk, th[bk[["theta_idx"]]])
    for (j in seq_along(nat)) put(names(nat)[j], nat[j])
  }

  hyp_put_ordinal(fit, vals, comp, put)

  thr <- vals[comp == "thetar"]
  if (isTRUE(fit$spec$rescor) && length(thr)) {
    rs <- brms_stan_name(names(fit$spec$responses))
    C <- us_chol_cor(thr, length(rs))
    for (i in seq_along(rs)[-1L]) {
      for (j in seq_len(i - 1L)) {
        put(paste0("rescor__", rs[j], "__", rs[i]), C[i, j])
      }
    }
  }
  lncor_put(fit, vals, comp, put)
  me_put_hyper(fit, vals, comp, put)
  mo_put_simplex(fit, vals, comp, put)
  acc$vals
}

#' brms's names for an ordinal fit's thresholds and `cs()`
#' coefficients: `b_Intercept[k]` for the threshold and
#' `bcs_<term>[k]` for the category-specific coefficient, each prefixed
#' by the predictor the way every other coefficient name is.
#'
#' Each ordinal response of a multivariate model has its own threshold
#' component (`extra_tpl_name()`), so its thresholds are named with its
#' response, `b_o_Intercept[k]`. The `cs()` coefficients are per
#' predictor and are named whatever the model looks like.
#'
#' @noRd
hyp_put_ordinal <- function(fit, vals, comp, put) {
  # an ordinal mixture's component k names its own, b_mu<k>_Intercept[k]
  for (ob in ord_lp_blocks(fit$frame, fit$spec)) {
    lp <- ob$lp
    tnm <- ob$comp
    # an EMPTY block (sum-to-zero, one threshold per vector) still has
    # thresholds, all at 0, as brms reports them
    if (is.null(fit$frame[["par_template"]][[tnm]])) next
    raw <- vals[comp == tnm]
    fam <- ob$fam
    th <- ord_threshold_values(fam, raw)
    pre <- brms_lp_prefix(fit, lp)
    lab <- thres_labels(fam, length(th))
    for (k in seq_along(th)) {
      put(paste0("b_", brms_usc(pre, "Intercept"), "[", lab[k], "]"),
          th[k])
    }
  }
  for (d in ord_delta_info(fit)) {
    raw <- vals[comp == d$comp]
    if (length(raw) >= d$idx) put(d$name, d$value(raw[d$idx]))
  }
  for (lp in fit$frame[["linpreds"]]) {
    for (ct in lp[["cs"]] %||% list()) {
      v <- vals[comp == ct[["par"]]]
      if (!length(v)) next
      lab <- brms_rename(sub("^cs", "", ct[["label"]]))
      pre <- brms_lp_prefix(fit, lp)
      for (k in seq_along(v)) {
        put(paste0("bcs_", brms_usc(pre, lab), "[", k, "]"), v[k])
      }
    }
  }
  invisible(NULL)
}

#' The `delta` parameters of an ordinal fit with equidistant thresholds,
#' one per threshold vector, under brms's names: `delta`, `delta_<resp>`
#' in a multivariate model, and `delta_<k>` for the k-th level of
#' `thres(gr = )` (brms numbers the levels there rather than naming
#' them, `brms:::stan_thres()`). Each carries the template component
#' and index that hold it and the map from that internal value to
#' delta, which is `exp()` for the ordered families, whose delta brms
#' bounds below by 0.
#'
#' @noRd
ord_delta_info <- function(fit) {
  out <- list()
  # an ordinal mixture's component k has its own delta, delta_mu<k>,
  # the name brms's transformed parameters use (its parameters block
  # declares a bare `delta` per component, which stanc refuses)
  for (ob in ord_lp_blocks(fit$frame, fit$spec)) {
    lp <- ob$lp
    fam <- ob$fam
    th <- fam[["thres"]]
    if (!identical(th[["type"]], "equidistant")) next
    comp <- ob$comp
    lay <- thres_layout(th[["nthres"]], "equidistant")
    pre <- brms_lp_prefix(fit, lp)
    ordered <- fam[["family"]] %in% ord_ordered_families
    for (g in seq_len(lay$G)) {
      out[[length(out) + 1L]] <- list(
        name = paste0("delta", if (nzchar(pre)) paste0("_", pre),
                      if (isTRUE(th[["grouped"]])) paste0("_", g)),
        comp = comp, idx = lay$rstart[g] + 1L,
        value = if (ordered) exp else identity,
        link = if (ordered) log else identity)
    }
  }
  out
}

#' Split one hypothesis string the way `brms:::eval_hypothesis()` does:
#' whitespace removed, the two sides around the one sign, and the text
#' `(lhs)-(rhs)` with the right side dropped when it is `0`. Returns
#' that text and the alternative.
#'
#' A string with NO sign used to be read as the quantity tested against
#' zero, so `hypothesis(fit, "Age")` answered the row of `"Age = 0"`
#' with nothing said, where brms refuses: "Every hypothesis must be of
#' the form 'left (= OR < OR >) right'". `brms:::eval_hypothesis()`
#' requires exactly one sign and exactly two sides, and so does this now.
#'
#' @noRd
hyp_parse <- function(h) {
  h <- gsub("[ \t\r\n]", "", h)
  ops <- unlist(gregexpr("[<>]", h))
  ops <- ops[ops > 0L]
  if (length(ops)) {
    if (length(ops) > 1L) {
      frm_stop("A hypothesis has at most one '<' or '>': '", h, "'",
               call. = FALSE)
    }
    op <- substr(h, ops, ops)
    lhs <- substr(h, 1L, ops - 1L)
    # ">=" and "<=" read as ">" and "<": the boundary has probability
    # zero under every sampling distribution used here
    rhs <- sub("^=", "", substring(h, ops + 1L))
    if (grepl("=", lhs, fixed = TRUE) || grepl("=", rhs, fixed = TRUE)) {
      frm_stop("A hypothesis is directional ('<', '>') or an equality ",
               "('='), not both: '", h, "'", call. = FALSE)
    }
    return(list(text = hyp_two_sides(lhs, rhs, h),
                dir = if (op == ">") "greater" else "less"))
  }
  eq <- strsplit(h, "=", fixed = TRUE)[[1L]]
  if (length(eq) > 2L) {
    frm_stop("A hypothesis has at most one '=': '", h, "'", call. = FALSE)
  }
  if (length(eq) < 2L) {
    frm_stop("Every hypothesis must be of the form 'left (= OR < OR >) ",
             "right': '", h, "' states no relation. Write '", h, " = 0' ",
             "for the test against zero, which is what brms writes",
             call. = FALSE)
  }
  list(text = hyp_two_sides(eq[1L], eq[2L], h), dir = "two.sided")
}

#' brms's `(lhs)-(rhs)` text of a two-sided hypothesis.
#'
#' @noRd
hyp_two_sides <- function(lhs, rhs, h) {
  if (!nzchar(lhs) || !nzchar(rhs)) {
    frm_stop("Every hypothesis must be of the form 'left (= OR < OR >) ",
             "right': '", h, "'", call. = FALSE)
  }
  paste0("(", lhs, ")", if (rhs != "0") paste0("-(", rhs, ")"))
}

#' brms's `find_vars()`: the variable names of a hypothesis text. A name
#' may carry `:`, `.`, `_` and one bracketed index, `b_x:fe` and
#' `ar[1]`; a function name before `(` and the digits of a decimal
#' number are not variables.
#'
#' @noRd
hyp_find_vars <- function(x) {
  x <- gsub("[[:space:]]", "", x)
  lead <- "([^([:digit:]|[:punct:])]|\\.)"
  pos_all <- gregexpr(paste0(lead, "[[:alnum:]_\\:\\.]*",
                             "(\\[[^],]+(,[^],]+)*\\])?"), x)[[1L]]
  pos_fun <- gregexpr(paste0(lead, "[[:alnum:]_\\.]*\\("), x)[[1L]]
  pos_dec <- gregexpr("\\.[[:digit:]]+", x)[[1L]]
  keep <- !pos_all %in% c(pos_fun, pos_dec)
  pos <- pos_all[keep]
  attr(pos, "match.length") <- attr(pos_all, "match.length")[keep]
  if (!length(pos)) return(character(0))
  unique(unlist(regmatches(x, list(pos))))
}

#' brms's hypothesis renaming, which makes a parameter name a legal R
#' name inside the expression: `:` to `___`, `[` and `]` to `.`, `,` to
#' `..`. Without it `b_x:fe` parses as R's sequence operator.
#'
#' @noRd
hyp_rename <- function(x) {
  brms_rename(x, c(":", "[", "]", ","), c("___", ".", ".", ".."))
}

#' Parse every hypothesis string of one call: the shared front end of
#' the `frmtmb_fit`, `frmtmb_draws` and `frmtmb_multiple` methods, and
#' of `hypothesis(scope = )` on draws.
#'
#' As `brms:::eval_hypothesis()`: the variables of the text are found,
#' each is prefixed with `class` and `group`, a prefixed name that is
#' not in `known` is refused with brms's message, and the text is
#' renamed before it is parsed. Each expression carries a `"vars"`
#' attribute mapping the renamed name it contains to the full parameter
#' name, which is what `hyp_eval()` binds.
#'
#' @noRd
hyp_parse_all <- function(hypothesis, known, class = "b", group = "") {
  if (!is.character(hypothesis) || !length(hypothesis) ||
        anyNA(hypothesis)) {
    frm_stop("Argument 'hypothesis' must be a character vector.", call. = FALSE)
  }
  prefix <- hyp_class_prefix(class, group)
  ps <- lapply(hypothesis, hyp_parse)
  exprs <- lapply(ps, function(p) {
    vars <- hyp_find_vars(p$text)
    full <- paste0(prefix, vars)
    miss <- setdiff(full, known)
    if (length(miss)) {
      frm_stop("Some parameters cannot be found in the model: \n",
               paste0("'", miss, "'", collapse = ", "),
               "\nvariables() lists every name; brms's default class = \"b\" ",
               "puts b_ before each name, so a name such as sigma or ",
               "sd_<group>__<coef> needs class = NULL", call. = FALSE)
    }
    ex <- str2lang(hyp_rename(p$text))
    # a backticked name such as `(Intercept)` is one symbol to R but not
    # a variable to hyp_find_vars(), so it would reach eval() unbound
    # and fail there with base R's "object not found"
    extra <- setdiff(all.vars(ex), hyp_rename(vars))
    extra <- extra[!vapply(extra, exists, NA, envir = environment())]
    if (length(extra)) {
      frm_stop("Some parameters cannot be found in the model: \n",
               paste0("'", extra, "'", collapse = ", "),
               "\nvariables() lists every name; write a name without ",
               "backticks, as brms does", call. = FALSE)
    }
    attr(ex, "vars") <- stats::setNames(full, hyp_rename(vars))
    ex
  })
  list(exprs = exprs, dir = vapply(ps, function(p) p$dir, ""))
}

#' The full parameter names one parsed hypothesis reads.
#'
#' @noRd
hyp_expr_vars <- function(ex) unname(attr(ex, "vars") %||% character(0))

#' Evaluate one parsed hypothesis over a named list of values keyed by
#' full parameter name: a number at a parameter vector, or a vector of
#' draws.
#'
#' @noRd
hyp_eval_in <- function(ex, values) {
  map <- attr(ex, "vars") %||% character(0)
  env <- lapply(unname(map), function(f) values[[f]])
  names(env) <- names(map)
  miss <- map[vapply(env, is.null, TRUE)]
  if (length(miss)) {
    frm_stop("Some parameters cannot be found in the model: \n",
             paste0("'", miss, "'", collapse = ", "), call. = FALSE)
  }
  attr(ex, "vars") <- NULL
  eval(ex, env, parent.frame())
}

#' Evaluate a parsed hypothesis at one parameter vector.
#'
#' @noRd
hyp_eval <- function(fit, ex, vals, comp) {
  hyp_eval_in(ex, hyp_env_vals(fit, vals, comp))
}

#' The name prefix implied by brms's `class` and `group` shorthand,
#' computed as `brms:::hypothesis.brmsfit()` computes it: `NULL` and
#' `""` are no prefix, a group makes `<class>_<group>__`, and a class
#' alone makes `<class>_`. So brms's default `class = "b"` reads a bare
#' `x` as the coefficient `b_x`, and a natural-scale name such as
#' `sd_g__Intercept` needs `class = NULL`, exactly as in brms.
#'
#' @noRd
hyp_class_prefix <- function(class = "b", group = "") {
  if (!length(class)) class <- ""
  if (!is.character(class) || length(class) != 1L || is.na(class)) {
    frm_stop("`class` must be a single string, or NULL for no prefix",
             call. = FALSE)
  }
  if (!length(group)) group <- ""
  if (!is.character(group) || length(group) != 1L || is.na(group)) {
    frm_stop("`group` must be a single string", call. = FALSE)
  }
  if (nzchar(group)) return(paste0(class, "_", group, "__"))
  if (nzchar(class)) return(paste0(class, "_"))
  ""
}

#' The `class` element brms stores on a hypothesis result: the prefix
#' with its trailing underscores dropped (`"b"`, `"sd_g"`, `""`).
#'
#' @noRd
hyp_class_label <- function(prefix) sub("_+$", "", prefix)

#' One-sided quantile bookkeeping: the interval bound and the p-value a
#' given alternative asks for, from an estimate, a standard error and a
#' normal (or t) reference.
#'
#' @noRd
hyp_wald_row <- function(est, se, dir, alpha, qfun, pfun) {
  z <- est / se
  q <- qfun(1 - if (dir == "two.sided") alpha / 2 else alpha)
  list(
    lwr = if (dir == "less") -Inf else est - q * se,
    upr = if (dir == "greater") Inf else est + q * se,
    stat = z,
    p = switch(dir,
               two.sided = 2 * pfun(-abs(z)),
               greater = pfun(-z),
               less = pfun(z))
  )
}

#' Tail proportion of a draws vector against zero, in the direction the
#' hypothesis asks for, with the (1 + k) / (1 + n) correction that
#' keeps a p-value away from exactly zero.
#'
#' @noRd
hyp_tail_p <- function(t, dir) {
  n <- length(t)
  switch(dir,
         two.sided = min(1, 2 * min((1 + sum(t <= 0)) / (1 + n),
                                    (1 + sum(t >= 0)) / (1 + n))),
         greater = (1 + sum(t <= 0)) / (1 + n),
         less = (1 + sum(t >= 0)) / (1 + n))
}

#' Central-difference gradient of a scalar function of the parameter
#' vector. The delta method needs a gradient, and a hypothesis is an
#' arbitrary R expression with no derivative available.
#'
#' @noRd
hyp_fd_grad <- function(f, v) {
  vapply(seq_along(v), function(i) {
    step <- max(1e-5, 1e-5 * abs(v[i]))
    vp <- v; vp[i] <- vp[i] + step
    vm <- v; vm[i] <- vm[i] - step
    (f(vp) - f(vm)) / (2 * step)
  }, numeric(1))
}

#' The delta-method variance of `f` at `v` over hyp_par_cov()'s `pc`:
#' hyp_prop_var() of the gradient, or, where the covariance is held as a
#' factor (se_reparam_cov()), the sum of squares of `f` differenced
#' along each column of the factor. A gradient taken by coordinates
#' carries a relative error near the step's rounding, and on an
#' ill-conditioned design the product with the factor magnifies it: a
#' degree-8 raw polynomial's value at x = 1.5 came out 1.8e-4 away from
#' fitted()'s SE (tests/testthat/test-se-reparam.R).
#'
#' @noRd
hyp_delta_var <- function(pc, f, v, g = hyp_fd_grad(f, v)) {
  vg <- hyp_prop_var(pc, matrix(g, 1L))
  # a hypothesis along a lost direction stays NaN: the factor holds the
  # direction, and its sum gave x1 of a cumulative REML fit 3256 against
  # a marginal 134940
  if (is.null(pc$root) || any(attr(vg, "lost"))) return(vg)
  d <- vapply(seq_len(ncol(pc$root)), function(k) {
    s <- fd_root_step * pc$root[, k]
    (f(v + s) - f(v - s)) / (2 * fd_root_step)
  }, numeric(1))
  vg[] <- sum(d^2)
  vg
}

#' Hypothesis tests on parameter expressions
#'
#' The frequentist analog of brms's `hypothesis()`: evaluates
#' expressions of the model parameters at the estimates and tests them
#' against zero. A hypothesis is `"lhs = rhs"`, e.g. `"x1 - x2 = 0"` or
#' `"exp(Intercept) = 1"`, or brms's directional `"lhs > rhs"` /
#' `"lhs < rhs"`. Every hypothesis states a relation: a string with no
#' `=`, `<` or `>` is refused, as it is in brms, so write `"x1 = 0"`
#' rather than `"x1"`.
#'
#' @section The returned object:
#' brms's SHAPE under frmtmb's own class: a list of class
#' `"frmtmb_hypothesis"` with the elements brms has, in brms's order.
#' It does not carry brms's `brmshypothesis` class. frmtmb owns
#' `print()` and `plot()` for its own class and a frmtmb fit is not a
#' brms fit, so `is(x, "brmshypothesis")` in a ported script is a
#' rule-2 divergence like seventeen others in the brms port.
#'
#' - `hypothesis`: a data frame with brms's eight columns, one row per
#'   hypothesis. On a maximum-likelihood fit they mean:
#'   - `Hypothesis`: brms's label, `(lhs)-(rhs) > 0`, or the name given
#'     on the hypothesis vector.
#'   - `Estimate`: the expression at the estimates.
#'   - `Est.Error`: its delta-method standard error (`"wald"`,
#'     `"profile"`), the bootstrap standard deviation (`"boot"`), or the
#'     Rubin pooled standard error (a [frm_multiple()] result).
#'   - `CI.Lower`, `CI.Upper`: brms's interval, which is central at
#'     `1 - alpha` for `"="` and central at `1 - 2 * alpha` for a
#'     directional row, so that its relevant end is the one-sided bound.
#'     Wald, profile-likelihood or bootstrap percentile, per `method`.
#'   - `Evid.Ratio`, `Post.Prob`: `NA`. brms computes both from draws:
#'     for a directional row the ratio is the posterior odds of the
#'     claim, and for a point row it is the Savage-Dickey ratio, the
#'     kernel density of the posterior draws at the point over that of
#'     the prior draws. A fit has no draws. Under flat priors, which a
#'     maximum-likelihood fit has, the prior has no density, so a point
#'     ratio does not exist; brms gives `NA` there too. Under a prior
#'     with a density (`frm(prior = )`), the ratio needs the posterior
#'     density AT the point, and the only posterior density a fit has is
#'     the normal approximation at the mode. A tested point is usually in
#'     its tail, where the error of that approximation can be orders of
#'     magnitude (for a group standard deviation, 2560 times the ratio
#'     from draws in one measured case), so a fit does not report a
#'     Bayes factor from it, for any parameter.
#'     `frmtmb.sample::frm_sample(fit, sample_prior = "yes")`
#'     samples the fit with its priors and computes both columns as
#'     brms does. For a directional row on a fit, `attr(h, "test")`
#'     holds the one-sided p-value.
#'   - `Star`: `"*"` when a two-sided row's interval excludes 0, or when
#'     a directional row's one-sided test rejects at level `alpha`
#'     (brms stars a posterior probability above `1 - alpha` there).
#' - `samples`: brms's frame of draws, columns `H1`, `H2`, ...: the
#'   bootstrap replicates for `"boot"`, and no rows otherwise.
#' - `prior_samples`: the same columns, all `NA`.
#' - `class`: the name prefix `class` and `group` produced, without its
#'   trailing underscores, as brms stores it.
#' - `alpha`.
#'
#' What brms's frame has no column for rides on attributes, so the
#' frame keeps brms's shape: `attr(h, "test")` is the test statistic
#' and its p-value per row (`z`, or `t` with `df` for a pooled or
#' degrees-of-freedom-carrying covariance), `attr(h, "method")`, and the
#' method payload, `attr(h, "draws")` for the bootstrap matrix and
#' `attr(h, "profiles")` for the profile curves.
#'
#' @section Directional hypotheses:
#' `"lhs > rhs"` and `"lhs < rhs"` test the same difference
#' `(lhs) - (rhs)` against zero with a one-sided alternative, so the
#' reported `p` is the one-sided tail probability. `p` is `pnorm()` of
#' the signed z statistic for `"wald"` and, as in the two-sided case
#' where the standard error and the statistic stay Wald-based, for
#' `"profile"` too: the profile changes the INTERVAL and nothing else.
#' For `"boot"` `p` is the tail proportion of the replicates with the
#' `(1 + k) / (1 + n)` correction. Where brms reports the posterior
#' probability of the direction, this reports its frequentist
#' complement: small `p` is evidence for the stated direction.
#' `">="` and `"<="` read as `">"` and `"<"`.
#'
#' @section brms class and group shorthand:
#' The hypothesis is read as `brms:::eval_hypothesis()` reads it. Every
#' variable in the text gets the prefix `class` and `group` make, and a
#' prefixed name the model does not have is refused with brms's message,
#' "Some parameters cannot be found in the model". brms's default
#' `class = "b"` reads `"x1 - x2 = 0"` as `b_x1 - b_x2`, so it refuses
#' `"b_x1 = 0"`, which it reads as `b_b_x1`. `class = "sd", group =
#' "patient"` reads `"Intercept - age > 0"` as `sd_patient__Intercept -
#' sd_patient__age`. `class = NULL` (or `""`) takes every name as
#' written, which is what `sigma` or `sd_g__Intercept` needs, as in
#' brms.
#'
#' A name may carry what brms's names carry: `x:fe` is the interaction
#' coefficient `b_x:fe`, not R's `:` operator, and `ar[1]` is the
#' autocorrelation. brms's renaming (`:` to `___`, `[` and `]` to `.`,
#' `,` to `..`) is applied to the text before it is parsed, as in brms.
#'
#' Available names, which [variables()] lists, are brms's: the
#' coefficients (`b_Intercept`, `b_x`, `b_IxE2` for `I(x^2)`,
#' `b_sigma_Intercept` for a `sigma` formula, `bs_sx_1` for the
#' unpenalized part of `s(x)`); a distributional parameter nobody wrote
#' a formula for, on its natural scale (`sigma`, `shape`, `nu`, and
#' `sigma_ya` for response `y_a` of a multivariate model); the
#' group-level summaries `sd_<group>__<coef>` and
#' `cor_<group>__<coef1>__<coef2>`, where the coefficient of a
#' distributional or nonlinear parameter carries that parameter's name
#' (`sd_g__sigma_Intercept`); the autocorrelation parameters (`ar[1]`,
#' `cosy`); and the residual correlations `rescor__<resp1>__<resp2>`.
#' So an ICC is
#' `hypothesis(fit, "sd_g__Intercept^2 / (sd_g__Intercept^2 + sigma^2) = 0",
#' class = NULL)`. The traffic runs the other way too: `confint(parm = )`
#' and `profile(parm = )` take these names, whenever one of them stands
#' for a single internal parameter.
#'
#' @section Which random-effect blocks contribute names:
#' Every block whose covariance parameters ARE standard deviations and
#' correlations: the plain structures (`us`, `diag`, `homdiag`, `cs`,
#' `ar1`, `toep`, the spatial and reduced-rank ones) and the
#' known-structure blocks `gr(cov = )`, `gr(prec = )` and `equalto()`,
#' whose `sd_`/`cor_` names describe the WITHIN-level covariance that
#' multiplies the fixed relationship matrix. That is what makes
#' heritability-as-ICC writable directly:
#' `"sd_id__Intercept^2 / (sd_id__Intercept^2 + sigma^2) = 0"` with
#' `class = NULL` on an animal model fitted with
#' `(1 | gr(id, cov = A))`. An `equalto()` block estimates nothing, so
#' its names are constants with zero variance.
#'
#' An `|ID|`-merged block is ONE block, so it contributes one name per
#' merged coefficient, and the names carry the predictor they came from
#' in brms's spelling. A two-trait animal model written
#' `(1 | q | gr(id, cov = A))` in both formulas of an [mvbf()] gives
#' `sd_id__y1_Intercept`, `sd_id__y2_Intercept` and
#' `cor_id__y1_Intercept__y2_Intercept`, the last being the genetic
#' correlation between the traits. [variables()] prints them.
#'
#' Two terms that give one grouping factor the same coefficient, an
#' animal model's `(1 | gr(id, cov = A)) + (1 | id)`, are refused when
#' the model is built, with brms's message "Duplicated group-level
#' effects are not allowed". Give the second term a copy of the factor
#' under another name, `(1 | gr(id, cov = A)) + (1 | id_pe)`, and the
#' two are `sd_id__Intercept` and `sd_id_pe__Intercept`.
#'
#' Excluded: `s()`/`t2()` smooths, `car()` and `spde()`. Their theta
#' segments are not standard deviations: an inverse smoothing
#' parameter, a mixing proportion, a precision and an inverse range.
#' There is no `sd_<group>__<coef>` to name. Read those off
#' [confint_varcorr()], which reports each under its own label
#' (`sd(car)`, ...).
#'
#' A [gp()] term contributes brms's own names: `sdgp_<term>` for its
#' marginal standard deviation and `lscale_<term>` for its length scale,
#' on brms's scales, so the length scale is on the inputs `gp(scale =
#' TRUE)` divides by their largest distance. The term is brms's label,
#' `gpx` for `gp(x)`, with a response or distributional parameter
#' prefix as for every other name, the by-level after it for
#' `gp(x, by = f)` (`sdgp_gpxfa`), and the covariate after that for a
#' non-isotropic term's length scales (`lscale_gpxzx`).
#'
#' @section Names that would collide:
#' brms's renaming can give two parameters one name, and frmtmb does
#' what brms does with each case:
#'
#' - Within one predictor, a covariate whose renamed column repeats
#'   another's, `y ~ Intercept + x` (`(Intercept)` and `Intercept` are
#'   both `Intercept`), is refused with brms's "Internal renaming led to
#'   duplicated names".
#' - Across predictors, the later name takes brms's `__1` suffix:
#'   in `bf(y ~ sigma_z, sigma ~ z)` the covariate `sigma_z` of `mu` and
#'   the coefficient `z` of `sigma` are `b_sigma_z` and `b_sigma_z__1`.
#' - A group-level coefficient given twice on one group is refused, see
#'   above.
#' - Two responses brms spells alike, `y_a` and `ya`, are refused with
#'   brms's "Cannot use the same response variable twice".
#' - A group-level label given twice on draws, from levels `lvl 1` and
#'   `lvl.1`, takes brms's `__1` on the later level.
#' - An interaction group two of whose levels brms joins to one string
#'   (`1_2:3` and `1:2_3`) is refused: brms pools the two levels.
#'
#' A coefficient and a natural-scale name cannot meet: every coefficient
#' starts `b_`, `bs_` or `bsp_`, and `sigma` does not.
#'
#' A mixture's weights with no theta formula are brms's simplex,
#' `theta1 ... thetaK`, the mixing probabilities, computed together from
#' the `K - 1` estimated log ratios against the last component.
#'
#' @seealso [vcov.frmtmb_fit()] with `full = TRUE` for the same joint
#'   covariance (fixed effects plus covariance parameters, on their
#'   internal scale) as a matrix, which is what the `"wald"` method uses
#'   here.
#'
#' Methods:
#' - `"wald"` (default): delta-method z-test, finite-difference
#'   gradient against the joint parameter covariance (under REML, from
#'   the joint precision).
#' - `"profile"`: profile-likelihood interval via [TMB::tmbroot()] with
#'   a `lincomb` direction. Only for hypotheses that are linear in the
#'   parameters, and only for ML fits; the standard error and the test
#'   stay Wald-based, because the method changes the interval.
#' - `"boot"`: bootstrap through [frm_bootstrap()]
#'   (percentile interval; `p` is the two-sided percentile p-value,
#'   whose resolution is limited by `nsim`; `Est.Error` is the bootstrap
#'   SD). Handles any expression, including the variance-component
#'   names, whose sampling distributions Wald approximates poorly.
#'
#' For a [frm_multiple()] result the Wald estimate and delta-method
#' variance are computed per imputation and pooled by Rubin's rules
#' with Barnard-Rubin degrees of freedom; the test attribute carries
#' `t` and `df` in place of `z`, and only Wald inference is available.
#'
#' @param x A `frmtmb_fit`, or a `frmtmb_multiple` for pooled tests.
#' @param hypothesis Character vector of hypotheses. Names on it become
#'   the `Hypothesis` labels, as in brms.
#' @param class,group brms's name prefix; see *brms class and group
#'   shorthand*. The default `class = "b"` is brms's.
#' @param scope brms's `"standard"` is the only scope a fit supports:
#'   `"ranef"` and `"coef"` evaluate the hypothesis on each group
#'   level's draws, which a maximum-likelihood fit does not have, and
#'   are refused by name.
#' @param alpha Test level; the reported interval covers `1 - alpha`
#'   for a two-sided row and `1 - 2 * alpha` for a directional one, as
#'   in brms.
#' @param robust brms's median-and-MAD switch. It summarizes draws and
#'   a fit has none, so `TRUE` is refused by name.
#' @param seed Optional seed for `method = "boot"`.
#' @param method `"wald"`, `"profile"`, or `"boot"`.
#' @param nsim Bootstrap draws for `method = "boot"`; all hypotheses
#'   share one bootstrap run.
#' @param vcov `method = "wald"` only: a covariance matrix over the
#'   whole outer parameter vector to use in place of the model-based
#'   one - [vcov_cluster()] with `full = TRUE`, or a function of the
#'   fit returning such a matrix. The delta-method standard error is
#'   then the cluster-robust one, and a matrix carrying reference
#'   degrees of freedom switches the test to a `t` reference.
#' @param ... Backend controls: passed to [TMB::tmbprofile()] for
#'   `method = "profile"` (e.g. `ytol`, `ystep`, `maxit`,
#'   `parm.range`) and to [frm_bootstrap()] for `method = "boot"`
#'   (e.g. `re_formula = NULL` for a conditional bootstrap, or
#'   `type = "rows"` to resample the rows). Refused for
#'   `"wald"`.
#' @return A `frmtmb_hypothesis` list in brms's shape; see
#'   *The returned object*.
#'   `plot()` shows the bootstrap distribution, the profile curve, or
#'   the implied Wald normal density, one panel per hypothesis.
#' @examples
#' set.seed(4)
#' dd <- data.frame(x1 = rnorm(120), x2 = rnorm(120),
#'                  g = factor(rep(1:10, 12)))
#' dd$y <- rnorm(120, 1 + 0.6 * dd$x1 + 0.4 * dd$x2 +
#'                 rnorm(10, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x1 + x2 + (1 | g)) + gaussian(), data = dd)
#' h <- hypothesis(fit, c("x1 - x2 = 0", "exp(Intercept) = 1"))
#' h
#' h$hypothesis$Est.Error
#' attr(h, "test")$p
#' # brms's directional form: one-sided p, and a 90% interval
#' hypothesis(fit, "x1 > x2")
#' # class/group name the natural-scale random-effect summaries
#' hypothesis(fit, "Intercept > 0", class = "sd", group = "g")
#' # variance-component expressions need class = NULL, as in brms: an
#' # ICC with bootstrap intervals
#' hypothesis(fit, "sd_g__Intercept^2 / (sd_g__Intercept^2 + sigma^2) = 0",
#'            class = NULL, method = "boot", nsim = 20, seed = 1)
#' @export
hypothesis <- function(x, ...) UseMethod("hypothesis")

#' Usable parameter names
#'
#' brms's names for the parameters of a fit, which are the names
#' [hypothesis()] expressions accept: fixed-effect coefficients with
#' brms's `b_` prefix (`b_Intercept`, `b_x`, and `b_sigma_Intercept`
#' for a coefficient of a `sigma` formula), natural-scale random-effect
#' summaries (`sd_<group>__<coef>`, `cor_<group>__<coef1>__<coef2>`,
#' with a distributional or nonlinear parameter's name in the
#' coefficient part, `sd_g__sigma_Intercept`), and a distributional
#' parameter nobody wrote a formula for, on its natural scale (`sigma`,
#' `shape`, `sigma_ya`). Every name is spelled through brms's renaming:
#' `b_IxE2` for `I(x^2)`, `sd_g:h__Intercept` for `(1 | g:h)`.
#'
#' For sampled fits, `variables()` on the `frmtmb.sample::frm_sample()`
#' result lists the draw columns. The coefficients, the natural-scale
#' distributional parameters, an ordinal fit's thresholds
#' (`b_Intercept[1]`) and the `cs()` coefficients (`bcs_<column>[1]`)
#' have the names and the values this page gives them. So do the
#' covariance summaries, `sd_` and `cor_` among them, which the draws
#' carry as columns computed from each draw's covariance parameters;
#' those are stored as the sampler sampled them, on the unconstrained
#' scale and under their internal names (`theta_1`), beside them.
#'
#' brms's `variables()` also lists what a fit has no counterpart of:
#' group-level coefficients `r_<group>[<level>,<coef>]`, the centered
#' `Intercept`, `lprior` and `lp__`. A maximum-likelihood fit has no
#' draws of those, and [ranef()] reports the conditional modes.
#'
#' An ordinal fit's thresholds are `b_Intercept[k]`, and a `cs()`
#' category-specific term contributes `bcs_<column>[k]`, one name per
#' DESIGN COLUMN per category boundary. The column is the one
#' `stats::model.matrix()` builds, as it is in brms, so `cs(x)` on a
#' numeric predictor gives `bcs_x[1]`, `bcs_x[2]`, while `cs(f)` on a
#' factor with levels `a`, `b` and `c` gives the treatment-contrast pairs
#' `bcs_fb[k]` and `bcs_fc[k]`. See the "Category-specific effects, cs()"
#' section of [frm()].
#'
#' A residual correlation term ([frmtmb-autocor]) contributes its
#' natural-scale parameters under brms's names: `ar[1]`, `ar[2]`,
#' `ma[1]`, `cosy`, `cortime__<t1>__<t2>`.
#'
#' `gr(cov = )`, `gr(prec = )` and `equalto()` blocks contribute
#' `sd_`/`cor_` names for their within-level covariance. A `gp()` term
#' contributes brms's `sdgp_<term>` and `lscale_<term>`. Smooths, `car()`
#' and `spde()` blocks contribute none: their parameters are not
#' standard deviations. See the "Which random-effect blocks contribute
#' names" section of [hypothesis()].
#'
#' @param x A `frmtmb_fit` or `frmtmb_draws`.
#' @param ... Refused: an argument the method does not have is an
#'   error naming it, rather than silently changing nothing.
#' @return A character vector.
#' @examples
#' dd <- data.frame(x = rnorm(60), g = factor(rep(1:6, 10)))
#' dd$y <- rnorm(60, 1 + 0.5 * dd$x + rnorm(6, 0, 0.5)[dd$g], 1)
#' fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
#' variables(fit)
#' @export
variables <- function(x, ...) UseMethod("variables")

#' @rdname variables
#' @exportS3Method posterior::variables
#' @export
variables.frmtmb_fit <- function(x, ...) {
  require_fit_packages(x)
  frm_check_dots(...)
  vo <- hyp_vals_only(x)
  nm <- names(hyp_env_vals(x, vo$vals, vo$comp))
  nm[brms_variable_sort(x, nm)]
}

#' Deprecated name of variables()
#'
#' `parnames()` is brms's deprecated spelling of [variables()]. brms
#' still answers it, with a deprecation warning, so a ported script
#' runs; this does the same. The generic is defined here and not in
#' frmtmb.sample, which answers it on draws, so that one generic serves
#' both classes.
#'
#' @param x A `frmtmb_fit`, or a `frmtmb_draws` when frmtmb.sample is
#'   loaded.
#' @param ... Refused: an argument the method does not have is an error
#'   naming it.
#' @return `variables(x)`, with brms's deprecation warning.
#' @examples
#' dd <- data.frame(x = rnorm(60))
#' dd$y <- rnorm(60, 1 + 0.5 * dd$x)
#' fit <- frm(bf(y ~ x), family = gaussian(), data = dd)
#' suppressWarnings(parnames(fit))
#' @export
parnames <- function(x, ...) UseMethod("parnames")

#' @rdname parnames
#' @exportS3Method brms::parnames
#' @export
parnames.frmtmb_fit <- function(x, ...) {
  require_fit_packages(x)
  frm_check_dots(...)
  if (!via_brms_generic("parnames")) {
    frm_warning("'parnames' is deprecated. Please use 'variables' instead.",
                call. = FALSE)
  }
  variables(x)
}

#' Was the calling method dispatched by brms's generic `name`?
#'
#' brms's `parnames()` gives the deprecation warning itself before it
#' dispatches, so a method it reached must not warn again; frmtmb's own
#' generic is a bare `UseMethod()`, after which the method warns. The
#' answer is read from the frame that dispatched, not from what the
#' `parnames` binding resolves to now: a generic captured before brms
#' loaded is frmtmb's own while the binding is brms's, and that call
#' gave no warning at all. The
#' dispatcher is recognized by the namespace it was defined in, which a
#' captured generic keeps after brms is unloaded; brms is never loaded
#' to find out. frmtmb.sample's methods for draws ask the same
#' question.
#'
#' @noRd
via_brms_generic <- function(name) {
  # -1 is the method that called this helper, -2 what dispatched it
  f <- tryCatch(sys.function(-2L), error = function(e) NULL)
  if (!is.function(f)) return(FALSE)
  env <- environment(f)
  isNamespace(env) && identical(unname(getNamespaceName(env)), "brms") &&
    identical(f, get0(name, envir = env, inherits = FALSE))
}

#' The `Hypothesis` label brms writes for one hypothesis string:
#' whitespace removed, the two sides written `(lhs)-(rhs)`, the right
#' side dropped when it is `0`, then the sign and `0`
#' (`brms:::eval_hypothesis()`). A name given on the hypothesis vector
#' replaces it, as in brms. The bare-quantity spelling brms does not
#' have is labeled `(expr)`.
#'
#' @noRd
hyp_labels <- function(hypothesis) {
  nms <- names(hypothesis)
  vapply(seq_along(hypothesis), function(i) {
    if (length(nms) && !is.na(nms[i]) && nzchar(nms[i])) return(nms[i])
    h <- gsub("[ \t\r\n]", "", hypothesis[i])
    sign <- regmatches(h, regexpr("[<>]=?|=", h))
    if (!length(sign)) return(paste0("(", h, ")"))
    lr <- strsplit(h, "[<>]=?|=")[[1L]]
    lhs <- paste0("(", lr[1L], ")")
    if (length(lr) > 1L && lr[2L] != "0") {
      lhs <- paste0(lhs, "-(", lr[2L], ")")
    }
    paste(lhs, substr(sign, 1L, 1L), "0")
  }, "")
}

#' brms's hypothesis result, in brms's shape: a list with the
#' eight-column `hypothesis` frame, `samples`, `prior_samples`, `class`
#' and `alpha`, in brms's order (`brms:::combine_hlist()`). Anything a
#' method knows beyond brms's columns rides on attributes, so the list
#' and the frame stay exactly the shape a ported script indexes.
#'
#' `star` follows brms: for a two-sided row the interval excludes 0,
#' for a one-sided row `onesided_ok` says whether the claim passes at
#' `1 - alpha`.
#'
#' @noRd
hyp_brms_result <- function(labels, estimate, error, lower, upper,
                            evid_ratio, post_prob, dir, onesided_ok,
                            samples, prior_samples, prefix, alpha,
                            attrs = list()) {
  star <- ifelse(dir == "two.sided", !(lower <= 0 & 0 <= upper),
                 onesided_ok)
  star <- ifelse(!is.na(star) & star, "*", "")
  hs <- data.frame(Hypothesis = labels, Estimate = unname(estimate),
                   Est.Error = unname(error), CI.Lower = unname(lower),
                   CI.Upper = unname(upper),
                   Evid.Ratio = unname(evid_ratio),
                   Post.Prob = unname(post_prob), Star = star,
                   stringsAsFactors = FALSE)
  out <- list(hypothesis = hs, samples = samples,
              prior_samples = prior_samples,
              class = hyp_class_label(prefix), alpha = alpha)
  for (nm in names(attrs)) attr(out, nm) <- attrs[[nm]]
  attr(out, "direction") <- dir
  # NOT brms's class as well. The stated reason for carrying it was
  # that print() and plot() would dispatch differently without it, and
  # that was measured false: frmtmb exports both generics for
  # frmtmb_hypothesis, which comes first, so stripping brmshypothesis
  # leaves the printed output identical and plot() working.
  # What a frmtmb object must not do
  # is answer is(x, "<brms class>") TRUE, which is the rule the brms
  # port applies eighteen times.
  class(out) <- "frmtmb_hypothesis"
  out
}

#' A draws frame in brms's `samples` layout: one column per hypothesis,
#' named `H1`, `H2`, ...
#'
#' @noRd
hyp_samples_frame <- function(m, k) {
  if (is.null(m)) m <- matrix(numeric(0), 0L, k)
  m <- as.data.frame(unname(as.matrix(m)))
  names(m) <- paste0("H", seq_len(k))
  m
}

#' The brms arguments a method without posterior draws cannot honor,
#' refused by name rather than ignored.
#'
#' @noRd
hyp_refuse_draws_args <- function(scope, robust, what) {
  scope <- frm_match_arg(scope, c("standard", "ranef", "coef"))
  if (!identical(scope, "standard")) {
    frm_stop(what, " cannot honor scope = \"", scope, "\": brms evaluates ",
             "the hypothesis on each group level's draws from ", scope,
             "(summary = FALSE), and a maximum-likelihood fit has no draws ",
             "of a group level. Sample with frmtmb.sample::frm_sample() for ",
             "that, or write the level's own parameter out", call. = FALSE)
  }
  check_flag(robust, "robust")
  if (robust) {
    frm_stop(what, " cannot honor robust = TRUE: brms's robust summary is ",
             "the median and MAD of the draws, and a maximum-likelihood ",
             "fit reports one estimate and its standard error. Sample with ",
             "frmtmb.sample::frm_sample() for that", call. = FALSE)
  }
  invisible(scope)
}

#' @rdname hypothesis
#' @exportS3Method brms::hypothesis
#' @export
hypothesis.frmtmb_fit <- function(x, hypothesis, class = "b", group = "",
                                  scope = c("standard", "ranef", "coef"),
                                  alpha = 0.05, robust = FALSE,
                                  seed = NULL,
                                  method = c("wald", "profile", "boot"),
                                  nsim = 500, vcov = NULL, ...) {
  require_fit_packages(x)
  # a hypothesis on sigma or its coefficients reads the parameter whose
  # meaning changed; one on the mean does not
  if (any(grepl("sigma", c(hypothesis, class), fixed = TRUE))) {
    autocor_check_fit(x)
  }
  method <- frm_match_arg(method)
  hyp_refuse_draws_args(scope, robust, "hypothesis()")
  check_probability(alpha, "alpha")
  if (!is.null(vcov) && method != "wald") {
    frm_stop("hypothesis(vcov = ) applies to method = 'wald' only: ",
             "method = '", method, "' does not go through a covariance ",
             "matrix", call. = FALSE)
  }
  # Same rule as confint(): checked against what THIS method forwards
  # them to, and refused rather than warned about, because a warning
  # returns a table built as if the argument had not been given.
  frm_check_dots(..., .allow = switch(method,
    boot = names(formals(frm_bootstrap)),
    profile = names(formals(TMB::tmbprofile)),
    NULL))
  vo <- hyp_vals_only(x)
  known <- names(hyp_env_vals(x, vo$vals, vo$comp))
  prefix <- hyp_class_prefix(class, group)
  hp <- hyp_parse_all(hypothesis, known, class, group)
  exs <- hp$exprs
  labels <- hyp_labels(hypothesis)
  k_n <- length(exs)
  vals0 <- vapply(seq_along(exs), function(i) {
    val <- hyp_eval(x, exs[[i]], vo$vals, vo$comp)
    if (!is.numeric(val) || length(val) != 1L) {
      frm_stop("Hypothesis '", hypothesis[i], "' must evaluate to a single ",
               "number at the fitted estimates", call. = FALSE)
    }
    val
  }, numeric(1))
  # brms's interval: central 1 - alpha for "=", central 1 - 2 alpha for a
  # directional row, whose relevant end is then the one-sided bound
  lo_p <- ifelse(hp$dir == "two.sided", alpha / 2, alpha)
  na_col <- rep(NA_real_, k_n)
  no_prior <- hyp_samples_frame(matrix(NA_real_, 0L, k_n), k_n)

  if (method == "boot") {
    FUN <- function(ft) {
      w <- hyp_vals_only(ft)
      vapply(exs, function(ex) hyp_eval(ft, ex, w$vals, w$comp),
             numeric(1))
    }
    bs <- frm_bootstrap(x, FUN, nsim = nsim, seed = seed, ...)
    colnames(bs$t) <- hypothesis
    fin <- lapply(seq_len(k_n), function(i) {
      t_i <- bs$t[, i]
      t_i[is.finite(t_i)]
    })
    se <- vapply(fin, stats::sd, 1)
    lwr <- vapply(seq_len(k_n), function(i) {
      ce_pctl(as.matrix(fin[[i]]), lo_p[i])
    }, 1)
    upr <- vapply(seq_len(k_n), function(i) {
      ce_pctl(as.matrix(fin[[i]]), 1 - lo_p[i])
    }, 1)
    p <- vapply(seq_len(k_n), function(i) hyp_tail_p(fin[[i]], hp$dir[i]),
                1)
    samp <- hyp_samples_frame(bs$t, k_n)
    return(hyp_brms_result(
      labels, vals0, se, lwr, upr, na_col, na_col, hp$dir, p < alpha,
      samp, hyp_samples_frame(matrix(NA_real_, nrow(samp), k_n), k_n),
      prefix, alpha,
      list(method = method,
           test = data.frame(Hypothesis = labels, z = vals0 / se, p = p),
           draws = bs$t, nsim = nsim, converged = bs$converged)))
  }

  pc <- hyp_par_cov(x)
  qfun <- stats::qnorm
  pfun <- stats::pnorm
  stat_name <- "z"
  if (!is.null(vcov)) {
    rv <- resolve_vcov_arg(x, vcov, "hypothesis")
    if (is.null(pc$outer_pos)) {
      frm_stop("hypothesis(vcov = ) needs a plain maximum-likelihood fit ",
               "(the REML / profile branch reads the joint precision, ",
               "which a supplied covariance does not replace)",
               call. = FALSE)
    }
    pc$V <- rv$V[pc$outer_pos, pc$outer_pos, drop = FALSE]
    if (!is.null(rv$df)) {
      qfun <- function(p) stats::qt(p, rv$df)
      pfun <- function(q) stats::pt(q, rv$df)
      stat_name <- "t"
    }
  }
  # cov.fixed is NaN for a parameter the Hessian lost, which would take
  # every hypothesis that touches it, even a combination the data
  # determine (a_k + b where only the sum enters); hyp_prop_var() reads
  # the covariance without the lost directions and gives NaN to the
  # hypotheses that move along them, as predict() does. A supplied
  # `vcov` is used as given, through the factor that came with it
  # (vcov_cluster() on a fit whose covariance is held as one). On such a
  # fit a matrix without its factor gives no standard error to a
  # hypothesis that combines parameters: the product formed from the
  # whole matrix can lose every digit, and the sandwich from the whole
  # bread gave a fitted value's SE as 0 and 1228 times the exact one.
  bare <- FALSE
  if (!is.null(vcov)) {
    bare <- !is.null(pc$root) && is.null(rv$root)
    pc$Vp <- pc$V
    pc$jc <- NULL
    pc$root <- if (!is.null(rv$root)) {
      rv$root[pc$outer_pos, , drop = FALSE]
    }
  }
  lost_h <- lost_bare <- logical(k_n)
  profiles <- vector("list", k_n)
  se <- lwr <- upr <- stat <- p <- numeric(k_n)
  for (i in seq_len(k_n)) {
    ex <- exs[[i]]
    fn <- function(v) hyp_eval(x, ex, v, pc$comp)
    g <- hyp_fd_grad(fn, pc$vals)
    vg <- hyp_delta_var(pc, fn, pc$vals, g)
    if (bare && sum(g != 0) > 1L) {
      vg[] <- NaN
      lost_bare[i] <- TRUE
    }
    se[i] <- sqrt(vg)
    lost_h[i] <- attr(vg, "lost")
    if (!lost_h[i] && hyp_limit_moves(x, pc, fn, se[i])) {
      se[i] <- NaN
      lost_h[i] <- TRUE
    }
    dir <- hp$dir[i]
    wr <- hyp_wald_row(vals0[i], se[i], dir, alpha, qfun, pfun)
    stat[i] <- wr$stat
    p[i] <- wr$p
    q <- qfun(1 - lo_p[i])
    lwr[i] <- vals0[i] - q * se[i]
    upr[i] <- vals0[i] + q * se[i]
    if (method == "profile") {
      if (x$REML) {
        frm_stop("method = 'profile' requires an ML fit (REML integrates ",
                 "the fixed effects out of the outer problem)",
                 call. = FALSE)
      }
      quad_nested_refuse_profile(x, "hypothesis(method = 'profile')")
      if (isTRUE(x$control$profile)) {
        frm_stop("hypothesis(method = 'profile') needs a fit without ",
                 "frmtmb_control(profile = TRUE)", call. = FALSE)
      }
      g2 <- hyp_fd_grad(fn, pc$vals + 0.1 * (1 + abs(pc$vals)))
      if (max(abs(g - g2)) > 1e-4 * max(1, max(abs(g)))) {
        frm_stop("Hypothesis '", hypothesis[i], "' is not linear in the ",
                 "parameters; use method = 'boot'", call. = FALSE)
      }
      v <- numeric(pc$n_outer)
      v[pc$outer_pos] <- g
      const <- vals0[i] - sum(g * pc$vals)
      lev <- 1 - 2 * lo_p[i]
      if (lev <= 0) {
        frm_stop("A one-sided profile bound needs alpha below 0.5",
                 call. = FALSE)
      }
      pargs <- utils::modifyList(
        list(trace = FALSE, ytol = 0.5 * stats::qchisq(lev, 1) + 1),
        list(...)
      )
      pr <- do.call(profile_run, c(list(x, NULL, TMB::tmbprofile,
                                        lincomb = v), pargs))
      ci <- stats::confint(pr, level = lev)
      pr[[1L]] <- pr[[1L]] + const
      profiles[[i]] <- pr
      lwr[i] <- unname(ci[1]) + const
      upr[i] <- unname(ci[2]) + const
    }
  }
  se_pred_warn(lost_h, "hypotheses", fit = x)
  if (any(lost_bare)) {
    frm_warning(
      "hypothesis(vcov = ): the fixed design of this fit is ",
      "ill-conditioned, so its covariance is held as a factor, and the ",
      "supplied matrix does not carry one. A combination of parameters ",
      "formed from the whole matrix can lose every digit. So ",
      sum(lost_bare), " of ", k_n, " hypotheses have no standard error. ",
      "vcov_cluster(full = TRUE) carries its factor, and hypothesis() ",
      "without `vcov` uses the model's", call. = FALSE,
      class = "frmtmb_cov_products")
  }
  test <- data.frame(Hypothesis = labels, stat = stat, p = p)
  names(test)[2L] <- stat_name
  # a directional claim passes when its one-sided bound excludes 0,
  # which for a Wald interval is the same event as p < alpha
  ok <- ifelse(hp$dir == "greater", lwr > 0, upr < 0)
  extra <- list(method = method, test = test)
  if (method == "profile") {
    extra$profiles <- stats::setNames(profiles, labels)
  }
  hyp_brms_result(labels, vals0, se, lwr, upr, na_col, na_col, hp$dir, ok,
                  hyp_samples_frame(NULL, k_n), no_prior, prefix, alpha,
                  extra)
}

#' @export
print.frmtmb_hypothesis <- function(x, digits = 2, ...) {
  frm_check_dots(...)
  method <- attr(x, "method") %||% "posterior"
  cat("Hypothesis Tests for class ", x$class, ":\n", sep = "")
  hs <- x$hypothesis
  num <- vapply(hs, is.numeric, TRUE)
  hs[num] <- lapply(hs[num], round, digits)
  print(hs, quote = FALSE)
  pone <- (1 - x$alpha * 2) * 100
  ptwo <- (1 - x$alpha) * 100
  cat("---\n'CI': ", pone, "%-CI for one-sided and ", ptwo,
      "%-CI for two-sided hypotheses.\n", sep = "")
  if (identical(method, "posterior")) {
    cat("'*': For one-sided hypotheses, the posterior probability ",
        "exceeds ", ptwo, "%;\nfor two-sided hypotheses, the value ",
        "tested against lies outside the ", ptwo, "%-CI.\n", sep = "")
    cat("Posterior probabilities of point hypotheses assume equal ",
        "prior probabilities.\n", sep = "")
    return(invisible(x))
  }
  cat("Method: ", method, if (identical(method, "boot"))
        paste0(" (", attr(x, "nsim"), " bootstrap draws, ",
               sum(!attr(x, "converged")), " failed or not converged)"),
      ". Est.Error is the ", if (identical(method, "boot"))
        "bootstrap SD" else "standard error",
      ".\nEvid.Ratio and Post.Prob are NA: brms computes them from ",
      "posterior draws (a point\nhypothesis also from prior draws), and ",
      "a fit has none. See ?hypothesis.\n", sep = "")
  cat("'*': For one-sided hypotheses, the one-sided test rejects at ",
      "level ", x$alpha, ";\nfor two-sided hypotheses, the value tested ",
      "against lies outside the ", ptwo, "%-CI.\n", sep = "")
  tst <- attr(x, "test")
  if (!is.null(tst)) {
    tst[-1L] <- lapply(tst[-1L], signif, 4)
    print(tst, row.names = FALSE)
  }
  invisible(x)
}

#' Plot hypothesis tests
#'
#' Draws one panel per hypothesis of a [hypothesis()] result, stacked
#' in one column, `nvariables` panels to a page, as brms's
#' `plot.brmshypothesis()` lays them out. Each panel shows what the
#' method has: the distribution of the draws (a histogram with a
#' density line) for `method = "boot"` and for posterior draws, the
#' profile of the log-likelihood for `method = "profile"`, and the
#' normal density of the Wald estimate otherwise. Vertical lines mark
#' the estimate, the interval and zero.
#'
#' @section What `plot = FALSE` returns:
#' brms returns a list of ggplot objects, one per page, and draws them
#' unless `plot = FALSE`. frmtmb draws with base graphics and does not
#' depend on ggplot2, so it returns a list of `frmtmb_hyp_plot`
#' objects, one per page. Each holds the hypotheses of its page and the
#' settings of the call, and printing or plotting one draws that page.
#' The list is returned invisibly whether or not the call draws, as
#' brms returns its list.
#'
#' @section Prior draws:
#' brms overlays the density of the prior draws of each hypothesis
#' unless `ignore_prior = TRUE`, and so does this method, as a line in
#' the second of `colors`. A hypothesis of draws made by
#' `frmtmb.sample::frm_sample(sample_prior = "yes")` carries prior draws
#' wherever every parameter it names has them. A maximum-likelihood fit
#' has no prior, and draws made without prior draws have none, so their
#' `prior_samples` is all `NA` and only the posterior is drawn, as brms
#' does in that case.
#'
#' @param x A `frmtmb_hypothesis` object, or one `frmtmb_hyp_plot` for
#'   the print and plot methods of a plot object.
#' @param nvariables The number of hypotheses per page.
#' @param N brms's older name for `nvariables`. When set, it replaces
#'   `nvariables` with brms's deprecation warning.
#' @param ignore_prior If `TRUE`, leave out the density of the prior
#'   draws; see the section on prior draws.
#' @param chars The number of characters of a hypothesis kept in its
#'   panel title. A longer one is cut and ends in `"..."` before its
#'   last four characters, as in brms. `NULL` keeps all of it.
#' @param colors Two colors, as in brms. The first fills the histogram
#'   of the draws. The second draws the density of the prior draws,
#'   where there are any (see the section on prior draws). The default
#'   fills with light gray and draws the prior in a darker gray.
#' @param theme brms's ggplot2 theme. `NULL` (the default) changes
#'   nothing. A ggplot2 theme object is not applied, and a warning says
#'   so. Anything else is an error, as in brms.
#' @param ask If `TRUE` (the default), prompt before each new page
#'   after the first on an interactive device. `NULL`, the default
#'   before this version, is taken as `TRUE`.
#' @param plot If `FALSE`, return the plot objects without drawing
#'   them.
#' @param ... `do_plot`, brms's deprecated name for `plot`, is accepted
#'   with brms's warning. Base graphical parameters (`main`, `lwd`,
#'   ...) are accepted, as every `plot()` method must accept them, and
#'   ignored with a warning that names them. A name that abbreviates an
#'   argument of this method is that argument, by R's partial matching,
#'   as in brms: `col = "red"` is `colors = "red"`, and stops because
#'   `colors` needs two colors. Any other argument is an error that
#'   names it.
#' @return A list of `frmtmb_hyp_plot` objects, one per page,
#'   invisibly.
#' @seealso [hypothesis()]
#' @examples
#' set.seed(1)
#' dd <- data.frame(x1 = rnorm(80), x2 = rnorm(80))
#' dd$y <- rnorm(80, 1 + 0.5 * dd$x1 - 0.2 * dd$x2)
#' fit <- frm(bf(y ~ x1 + x2), family = gaussian(), data = dd)
#' h <- hypothesis(fit, c("x1 > 0", "x1 + x2 = 0"))
#' plot(h, ask = FALSE)
#' # the page objects, drawn one at a time
#' p <- plot(h, plot = FALSE)
#' length(p)
#' p[[1]]
#' @export
plot.frmtmb_hypothesis <- function(x, nvariables = 5, N = NULL,
                                   ignore_prior = FALSE, chars = 40,
                                   colors = NULL, theme = NULL, ask = TRUE,
                                   plot = TRUE, ...) {
  plot <- ce_do_plot(plot, ...)
  frm_check_dots(..., .hidden = "do_plot")
  ce_plot_ignored(...)
  if (!is.null(N)) {
    frm_warning("Argument 'N' is deprecated. Please use argument ",
                "'nvariables' instead.", call. = FALSE)
    nvariables <- N
  }
  check_count(nvariables, "nvariables", min = 1L)
  check_flag(ignore_prior, "ignore_prior")
  if (!is.null(chars)) check_count(chars, "chars", min = 1L)
  # NULL, the default of 0.66.0, asks as brms's TRUE does
  if (is.null(ask)) ask <- TRUE
  check_flag(ask, "ask")
  check_flag(plot, "plot")
  colors <- colors %||% c("gray90", "gray60")
  if (length(colors) != 2L) {
    frm_stop("Argument 'colors' must be of length 2.", call. = FALSE)
  }
  ce_theme_check(theme)
  n <- nrow(x$hypothesis)
  pages <- split(seq_len(n), ceiling(seq_len(n) / nvariables))
  plots <- lapply(unname(pages), function(i) {
    structure(list(hyp = x, rows = i, chars = chars, colors = colors,
                   ignore_prior = ignore_prior),
              class = "frmtmb_hyp_plot")
  })
  if (plot) {
    # brms's page rule: the first page never prompts, and `ask`
    # governs the pages after it
    oask <- grDevices::devAskNewPage(FALSE)
    on.exit(grDevices::devAskNewPage(oask), add = TRUE)
    for (k in seq_along(plots)) {
      hyp_draw_page(plots[[k]])
      if (k == 1L) grDevices::devAskNewPage(ask)
    }
  }
  invisible(plots)
}

#' @rdname plot.frmtmb_hypothesis
#' @export
print.frmtmb_hyp_plot <- function(x, ...) {
  # printing a plot object draws it, so it takes the graphical
  # parameters plot() takes, and names them as ignored the same way
  frm_check_dots(..., .hidden = s3_contract_args[["plot"]])
  ce_plot_ignored(...)
  hyp_draw_page(x)
  invisible(x)
}

#' @rdname plot.frmtmb_hypothesis
#' @export
plot.frmtmb_hyp_plot <- function(x, ...) {
  frm_check_dots(...)
  ce_plot_ignored(...)
  hyp_draw_page(x)
  invisible(x)
}

#' brms's `limit_chars()`: a label longer than `chars` is cut to
#' `chars - 3` characters and `"..."`, and its last four characters
#' (the `> 0` or `= 0` of a hypothesis) are kept after the cut.
#'
#' @noRd
hyp_limit_chars <- function(x, chars = NULL, lsuffix = 4L) {
  if (is.null(chars)) return(x)
  n <- nchar(x) - lsuffix
  suffix <- substr(x, n + 1L, n + lsuffix)
  x <- substr(x, 1L, n)
  x <- ifelse(n <= chars, x, paste0(substr(x, 1L, chars - 3L), "..."))
  paste0(x, suffix)
}

#' One page of a hypothesis plot: its hypotheses in one column, as
#' brms's `facet_wrap(ncol = 1)` stacks them.
#'
#' @noRd
hyp_draw_page <- function(p) {
  rows <- p[["rows"]]
  op <- graphics::par(mfrow = c(length(rows), 1L))
  on.exit(graphics::par(op), add = TRUE)
  x <- p[["hyp"]]
  method <- attr(x, "method") %||% "posterior"
  alpha <- x$alpha %||% 0.05
  hs <- x$hypothesis
  labels <- hyp_limit_chars(hs$Hypothesis, p[["chars"]])
  mark <- function(i) {
    graphics::abline(v = hs$Estimate[i], lwd = 2)
    graphics::abline(v = c(hs$CI.Lower[i], hs$CI.Upper[i]), lty = 2)
    graphics::abline(v = 0, col = 2)
  }
  for (i in rows) {
    h <- labels[i]
    if (method %in% c("boot", "posterior")) {
      d <- x$samples[[i]]
      d <- d[is.finite(d)]
      graphics::hist(d, freq = FALSE, breaks = "FD", main = h,
                     xlab = if (method == "boot") "bootstrap value" else
                       "posterior value",
                     col = p[["colors"]][1L], border = "gray60")
      if (length(unique(d)) > 1L) {
        graphics::lines(stats::density(d), lwd = 2)
      }
      # brms overlays the prior draws' density where there are any
      pd <- if (!isTRUE(p[["ignore_prior"]])) x$prior_samples[[i]]
      pd <- suppressWarnings(as.numeric(pd))
      pd <- pd[is.finite(pd)]
      if (length(unique(pd)) > 1L) {
        graphics::lines(stats::density(pd), lwd = 2,
                        col = p[["colors"]][2L])
      }
      mark(i)
    } else if (method == "profile") {
      pr <- attr(x, "profiles")[[i]]
      dnll <- pr$value - min(pr$value, na.rm = TRUE)
      graphics::plot(pr[[1L]], dnll, type = "l", lwd = 2, main = h,
                     xlab = "value",
                     ylab = "profile neg. log-likelihood change")
      graphics::abline(h = 0.5 * stats::qchisq(1 - 2 * alpha, 1), lty = 3)
      mark(i)
    } else {
      est <- hs$Estimate[i]
      se <- hs$Est.Error[i]
      xs <- seq(est - 4 * se, est + 4 * se, length.out = 200)
      graphics::plot(xs, stats::dnorm(xs, est, se),
                     type = "l", lwd = 2, main = h, xlab = "value",
                     ylab = "Wald (normal) density")
      mark(i)
    }
  }
  invisible(NULL)
}
