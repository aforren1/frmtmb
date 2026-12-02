# brms's parameter names, built from a fit's structure.
#
# brms names a population-level coefficient `b_<dpar>_<resp>_<coef>`,
# a group-level standard deviation `sd_<group>__<dpar>_<resp>_<coef>`
# and a group-level coefficient `r_<group>__<dpar>_<resp>[<level>,<coef>]`,
# dropping every prefix part that is `mu` or that a univariate model
# does not have (`brms:::combine_prefix()`, whose part order is
# `vars_prefix()`: dpar, resp, nlpar). Every piece passes through the
# renamers brms itself applies, ported below and read from brms 2.23.0
# in dev/brmsnames-log/brms-bodies6.txt to brms-bodies9.txt:
#
# - a design column through `rename()` (`get_model_matrix()`), so
#   `I(x^2)` is `IxE2` and a level `c-d` is `cMd`;
# - a response through `make_stan_names()`, so `y_a` is `ya`;
# - a group through `rename()`, which keeps the `:` of `g:h2` and turns
#   `mm(g1, g2)` into `mmg1g2`;
# - a level of an interaction group through `combine_groups()`, which
#   joins the parts with `_`, and a level in an `r_` name through
#   `rename_re_levels()`, which turns whitespace into `.`;
# - a smooth's unpenalized columns through `rename_sm()`,
#   `bs_<label>_<k>`.
#
# frmtmb's internal names order the prefix the other way round and keep
# the raw column names, so the brms spelling cannot be had by pasting a
# prefix on the internal one. It is built here, in one place, so that
# `variables()`, `hypothesis()`, `VarCorr()`, `frm_simulate()` and the
# names frmtmb.sample puts on draws cannot drift apart.

#' brms's `rename()`: its default character map, applied literally, and
#' its duplicate refusal.
#'
#' @noRd
brms_rename <- function(x, pattern = NULL, replacement = NULL,
                        fixed = TRUE, check_dup = FALSE) {
  pattern <- as.character(pattern)
  replacement <- as.character(replacement)
  if (!length(pattern) && !length(replacement)) {
    pattern <- c(" ", "(", ")", "[", "]", ",", "\"", "'", "?", "+", "-",
                 "*", "/", "^", "=", "$")
    replacement <- c(rep("", 9), "P", "M", "MU", "D", "E", "EQ", "USD")
  }
  if (length(replacement) == 1L) {
    replacement <- rep(replacement, length(pattern))
  }
  stopifnot(length(pattern) == length(replacement))
  keep <- nzchar(pattern)
  pattern <- pattern[keep]
  replacement <- replacement[keep]
  out <- x
  for (i in seq_along(pattern)) {
    out <- gsub(pattern[i], replacement[i], out, fixed = fixed)
  }
  dup <- duplicated(out)
  if (check_dup && any(dup)) {
    dup <- x[out %in% out[dup]]
    frm_stop("Internal renaming led to duplicated names. Consider renaming ",
             "your variables to have different suffixes.\nOccured for: ",
             paste0("'", dup, "'", collapse = ", "), call. = FALSE)
  }
  out
}

#' brms's `make_stan_names()`, which is how a response name enters every
#' parameter name.
#'
#' @noRd
brms_stan_name <- function(x) {
  gsub("[._]", "", make.names(x, unique = TRUE))
}

#' The brms prefix of one linear predictor: dpar, then response, then
#' nonlinear parameter (`vars_prefix()`), with `mu` and a univariate
#' model's response left out, so a distributional parameter is
#' `sigma_y` and a nonlinear parameter `y_a`.
#'
#' @noRd
brms_lp_prefix <- function(fit, lp) {
  # a dpar shared by every response (the nu of a Student-t rescor
  # model) is brms's plain `nu`
  mv <- length(fit$spec$responses) > 1L && !isTRUE(lp[["shared"]])
  resp <- if (mv) brms_stan_name(lp[["resp"]])
  nlp <- if (!is.null(lp[["resp"]])) {
    fit$spec$responses[[lp[["resp"]]]][["nlpars"]]
  }
  parts <- if (lp[["dpar"]] %in% nlp) {
    c(resp, lp[["dpar"]])
  } else {
    c(if (!identical(lp[["dpar"]], "mu")) lp[["dpar"]], resp)
  }
  paste(parts, collapse = "_")
}

#' `prefix_name`, or `name` when the prefix is empty.
#'
#' @noRd
brms_usc <- function(prefix, name) {
  if (nzchar(prefix)) paste0(prefix, "_", name) else name
}

#' Whether the user wrote a formula for this distributional parameter.
#' brms reports a dpar nobody modeled as the parameter itself, `sigma`
#' on its natural scale, and one written as `sigma ~ 1` as the
#' coefficient `b_sigma_Intercept`.
#'
#' @noRd
brms_dpar_written <- function(fit, lp) {
  if (identical(lp[["par"]], "beta")) return(TRUE)
  bform <- fit$bform
  if (is.null(bform)) return(TRUE)
  forms <- if (inherits(bform, "frmtmb_mvformula")) bform$forms else
    list(bform)
  i <- match(lp[["resp"]], names(fit$spec$responses))
  if (is.na(i) || i > length(forms)) return(TRUE)
  f <- forms[[i]]
  lp[["dpar"]] %in% c(names(f$pforms), names(f$nlforms))
}

#' The family of the response a linear predictor belongs to.
#'
#' @noRd
brms_lp_family <- function(fit, lp) {
  rs <- fit$spec$responses
  r <- if (is.null(lp[["resp"]])) rs[[1L]] else rs[[lp[["resp"]]]]
  r[["family"]]
}

#' The mixing weights of a finite mixture, as brms reports them: the
#' simplex `theta1 ... thetaK`, where frmtmb estimates the `K - 1` log
#' ratios against the last component. The map is not elementwise, so it
#' is a pair of closures over the whole row: `to_simplex()` takes an
#' `n x (K - 1)` matrix of log ratios to the `n x K` simplex, and
#' `to_logits()` takes it back.
#'
#' @noRd
brms_simplex_maps <- function(K) {
  list(
    to_simplex = function(E) {
      E <- cbind(matrix(E, ncol = K - 1L), 0)
      top <- apply(E, 1L, max)
      W <- exp(E - top)
      W / rowSums(W)
    },
    to_logits = function(P) {
      P <- matrix(P, ncol = K)
      log(P[, seq_len(K - 1L), drop = FALSE]) - log(P[, K])
    }
  )
}

#' One row per estimated coefficient, in `estimated_coef_names()` order:
#' its internal name, brms's name, and whether brms reports it as the
#' distributional parameter itself on the natural scale, in which case
#' the `linkinv` attribute maps the internal value onto that scale and
#' `linkfun` back. `dpar` and `resp` name the predictor of each row.
#'
#' An intercept-only distributional parameter nobody wrote a formula for
#' is `sigma`, `shape`, `nu` or, on a multivariate model, `sigma_ya`, as
#' in brms. Any other coefficient is `b_<prefix>_<column>`, a
#' smooth's unpenalized column is `bs_<prefix>_<label>_<k>`, and a
#' monotonic term's scale is `bsp_<prefix>_mo<x>`, as is a missing-value
#' predictor's coefficient, `bsp_<prefix>_mi<x>`. A name brms
#' would give twice across predictors takes brms's `__1` suffix
#' (`repair_stanfit()`); within one predictor the model is refused when
#' it is assembled, as brms refuses it.
#'
#' Two kinds of distributional parameter are not elementwise on their
#' natural scale, and a `linkinv` of the one coefficient would name a
#' value that is not the parameter:
#'
#' - a mixture's mixing weights. The `K - 1` log ratios are natural
#'   only together, as brms's simplex `theta1 ... thetaK`; the
#'   `simplex` attribute lists each such group with its rows, its `K`
#'   names and the maps of `brms_simplex_maps()`, and those rows carry
#'   no `linkinv`. A mixture with any theta formula keeps every theta as
#'   a coefficient.
#' - the dpars a family lists in `link_scale_dpars`, such as an `hmm()`
#'   transition logit, which one row of a softmax reads. brms has no
#'   such parameter, so they stay coefficients.
#'
#' @noRd
brms_coef_table <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  raw <- list(beta = names(tpl[["beta"]]), betad = names(tpl[["betad"]]))
  nm <- lapply(raw, function(v) {
    if (length(v)) paste0("b_", brms_rename(v)) else character(0)
  })
  nat <- lapply(raw, function(v) logical(length(v)))
  dpar <- lapply(raw, function(v) rep(NA_character_, length(v)))
  resp <- dpar
  inv <- lapply(raw, function(v) vector("list", length(v)))
  fun <- inv
  # mixing weights that qualify, per response: betad index and prefix
  thetas <- list()
  for (lp in fit$frame[["linpreds"]]) {
    # an equated dpar reads its target's coefficient, which the target
    # names; hyp_env_vals() lists the equated one as brms does
    if (!is.null(lp[["equate"]])) next
    cn <- colnames(lp[["X"]])
    par <- lp[["par"]]
    if (!length(cn) || !par %in% c("beta", "betad")) next
    pre <- brms_lp_prefix(fit, lp)
    dpar[[par]][lp[["idx"]]] <- lp[["dpar"]]
    resp[[par]][lp[["idx"]]] <- lp[["resp"]] %||% NA_character_
    fam <- brms_lp_family(fit, lp)
    scalar <- identical(par, "betad") && identical(cn, "(Intercept)") &&
      is.null(lp[["Z"]]) && is.null(lp[["constant"]]) &&
      is.null(lp[["nl_body"]]) && !brms_dpar_written(fit, lp) &&
      !lp[["dpar"]] %in% fam[["link_scale_dpars"]]
    if (scalar) {
      nm[[par]][lp[["idx"]]] <- pre
      nat[[par]][lp[["idx"]]] <- TRUE
      mix <- fam[["post"]][["dpar_response"]][["dpars"]]
      if (lp[["dpar"]] %in% mix && grepl("^theta[0-9]+$", lp[["dpar"]])) {
        key <- lp[["resp"]] %||% ".univariate"
        thetas[[key]][[lp[["dpar"]]]] <- list(idx = lp[["idx"]], pre = pre,
                                              lp = lp, mix = mix)
        next
      }
      inv[[par]][[lp[["idx"]]]] <- lp[["link"]]$linkinv
      fun[[par]][[lp[["idx"]]]] <- lp[["link"]]$linkfun
      next
    }
    out <- paste0("b_", brms_usc(pre, brms_rename(cn)))
    mo <- vapply(lp[["mo"]] %||% list(), function(e) as.integer(e[["col"]]),
                 1L)
    # brms holds mo() and mi() coefficients in one special-term vector,
    # `bsp`, so a mi() term is `bsp_` there as well (brms 2.23.0,
    # dev/correct-log/brms-mi.txt)
    mi <- vapply(lp[["mi"]] %||% list(), function(e) as.integer(e[["col"]]),
                 1L)
    # and so is a me() term, bsp_<prefix>_mexsx (brms 2.23.0 stan_sp())
    me <- vapply(lp[["me"]] %||% list(), function(e) as.integer(e[["col"]]),
                 1L)
    sp <- c(mo, mi, me)
    if (length(sp)) {
      out[sp] <- paste0("bsp_", brms_usc(pre, brms_rename(cn[sp])))
    }
    fx <- grepl("[.]fx[0-9]+$", cn)
    if (any(fx)) {
      lab <- brms_rename(sub("[.]fx[0-9]+$", "", cn[fx]))
      k <- sub("^.*[.]fx([0-9]+)$", "\\1", cn[fx])
      out[fx] <- paste0("bs", if (nzchar(pre)) paste0("_", pre), "_", lab,
                        "_", k)
    }
    nm[[par]][lp[["idx"]]] <- out
  }
  keep_d <- setdiff(seq_along(raw$betad), fit$frame[["betad_fixed_idx"]])
  n_beta <- length(raw$beta)
  groups <- list()
  for (th in thetas) {
    mix <- th[[1L]]$mix
    if (!all(mix %in% names(th))) {
      # a theta with a formula: the log ratios are coefficients, and so
      # are the ones without, since no simplex can be formed from them
      for (e in th) {
        nm$betad[e$idx] <- paste0("b_", brms_usc(e$pre, "Intercept"))
        nat$betad[e$idx] <- FALSE
      }
      next
    }
    K <- length(mix) + 1L
    lp1 <- th[[mix[1L]]]$lp
    names_k <- vapply(seq_len(K), function(k) {
      lp1[["dpar"]] <- paste0("theta", k)
      brms_lp_prefix(fit, lp1)
    }, "")
    groups[[length(groups) + 1L]] <- c(
      list(pos = n_beta + match(vapply(th[mix], function(e) {
        as.integer(e$idx)
      }, 1L), keep_d),
           names = names_k),
      brms_simplex_maps(K))
  }
  tab <- data.frame(
    internal = c(raw$beta, raw$betad[keep_d]),
    brms = make.unique(c(nm$beta, nm$betad[keep_d]), sep = "__"),
    natural = c(nat$beta, nat$betad[keep_d]),
    dpar = c(dpar$beta, dpar$betad[keep_d]),
    resp = c(resp$beta, resp$betad[keep_d]),
    stringsAsFactors = FALSE
  )
  attr(tab, "linkinv") <- c(inv$beta, inv$betad[keep_d])
  attr(tab, "linkfun") <- c(fun$beta, fun$betad[keep_d])
  attr(tab, "simplex") <- groups
  # where a linear predictor's own coefficients sit in this table: a
  # `beta` index is its own row, and a `betad` index has to skip the
  # rows a fixed betad dropped. coef() needs the map to name its
  # columns as brms does, and rebuilding it at the call site is what
  # would drift.
  attr(tab, "n_beta") <- n_beta
  attr(tab, "keep_d") <- keep_d
  # an equated dpar, bf(sigma1 = "sigma2"), owns no row: brms lists it
  # as a transformed parameter with its target's value, so it is carried
  # as its name, its target's row and its place among the predictors
  eq <- list()
  lps <- fit$frame[["linpreds"]]
  for (k in seq_along(lps)) {
    if (is.null(lps[[k]][["equate"]])) next
    row <- brms_lp_rows(lps[[k]], tab)[1L]
    # only a target reported as the parameter itself has a value to
    # repeat; a link-scale one (an hmm() transition cell) is a
    # coefficient, and the cell equated to it is no parameter at all
    if (is.na(row) || !tab$natural[row]) next
    eq[[length(eq) + 1L]] <- list(name = brms_lp_prefix(fit, lps[[k]]),
                                  row = row, pos = k)
  }
  if (length(eq)) attr(tab, "equated") <- eq
  tab
}

#' The table rows of one linear predictor's design columns, in design
#' column order, `NA` where the table has no row for it.
#'
#' @noRd
brms_lp_rows <- function(lp, tab) {
  idx <- lp[["idx"]]
  if (identical(lp[["par"]], "beta")) return(as.integer(idx))
  if (identical(lp[["par"]], "betad")) {
    return(attr(tab, "n_beta") + match(idx, attr(tab, "keep_d")))
  }
  rep(NA_integer_, length(idx))
}

#' The natural-scale distributional parameters `rows` of the table, with
#' each equated one (`bf(sigma1 = "sigma2")`) added under its own name
#' and its target's row, all in the order of the predictors: brms lists
#' `sigma1` beside `sigma2` in `variables()` and `summary()`, and its
#' value is `sigma2`'s.
#'
#' @noRd
brms_natural_rows <- function(fit, tab, rows) {
  name <- tab$brms[rows]
  row <- rows
  eq <- attr(tab, "equated")
  if (!length(eq)) return(list(name = name, row = row))
  pos <- match(linpred_key(tab$resp[rows], tab$dpar[rows]),
               names(fit$frame[["linpreds"]]))
  name <- c(name, vapply(eq, `[[`, "", "name"))
  row <- c(row, vapply(eq, `[[`, 1L, "row"))
  pos <- c(pos, vapply(eq, `[[`, 1L, "pos"))
  o <- order(pos)
  list(name = name[o], row = row[o])
}

#' brms's names for one linear predictor's design columns, the class
#' prefix (`b_`, `bs_`, `bsp_`, `bcs_`) dropped so that they read as
#' `fixef()` and `vcov()` name their rows.
#'
#' The design column name is kept where the table has no row for it,
#' which is a coefficient held fixed, and where the row is a NATURAL
#' one: brms calls that a spec_par and reports it on its own scale, so
#' putting `sigma` on a coefficient that is log sigma would name a
#' value that is not the one under the name. Only the rows `fixef()`
#' and `vcov()` actually carry are renamed, which is the pairing that
#' has to agree.
#'
#' @noRd
brms_lp_coef_names <- function(lp, tab) {
  cn <- colnames(lp[["X"]])
  r <- brms_lp_rows(lp, tab)
  out <- cn
  ok <- !is.na(r) & !tab$natural[r]
  out[ok] <- sub("^(b|bs|bsp|bcs)_", "", tab$brms[r[ok]])
  out
}

#' brms names of the estimated coefficients, parallel to
#' `estimated_coef_names(fit)`; see `brms_coef_table()`.
#'
#' @noRd
brms_coef_names <- function(fit) brms_coef_table(fit)$brms

#' brms's group name for a block: the grouping term with brms's
#' `rename()` applied, which keeps an interaction's `:`. A nested
#' `g/h` is already brms's `g` and `g:h` (`expand_slash_groups()`), and
#' an `mm()` group brms's `mmg1g2` (`mm_group_name()`).
#'
#' @noRd
brms_group_name <- function(bk) {
  brms_rename(bk[["group_name"]] %||% bk[["term_label"]])
}

#' brms's levels of a block's grouping factor. `combine_groups()` joins
#' the parts of an interaction group with `_`, and `for_r = TRUE` adds
#' `rename_re_levels()`'s whitespace-to-`.` for the `r_` names.
#'
#' The frame keeps those names in `brms_levels` (`brms_level_map()`),
#' because reformulas's `a:b` label cannot be split back when a part
#' holds a `:` itself (brms: `c:d_f` for parts `c:d` and `f`). Without
#' the map, the label's `:` are read as part separators.
#'
#' @noRd
brms_levels <- function(bk, for_r = FALSE) {
  lev <- bk[["levels"]]
  if (grepl(":", bk[["group_name"]] %||% "", fixed = TRUE)) {
    map <- bk[["brms_levels"]]
    out <- if (is.null(map)) rep(NA_character_, length(lev)) else
      unname(map[as.character(lev)])
    miss <- is.na(out)
    out[miss] <- gsub(":", "_", lev[miss], fixed = TRUE)
    lev <- out
  }
  if (for_r) lev <- gsub("[ \t\r\n]", ".", lev)
  lev
}

#' A grouping expression's values with an interaction's parts joined by
#' `_`, brms's `combine_groups()`; any other expression's values as they
#' are. The `_` twin of `group_values()`, which joins them by `:` as
#' reformulas labels the factor.
#'
#' @noRd
group_values_brms <- function(expr, data, env) {
  if (is.call(expr) && identical(expr[[1L]], as.name(":")) &&
      length(expr) == 3L) {
    a <- group_values_brms(expr[[2L]], data, env)
    b <- group_values_brms(expr[[3L]], data, env)
    out <- paste(a, b, sep = "_")
    out[is.na(a) | is.na(b)] <- NA_character_
    return(out)
  }
  as.character(group_values(expr, data, env))
}

#' brms's name of each level of an interaction group, named by the
#' fit's own label of the level, or `NULL` for any other group or where
#' the parts cannot be read.
#'
#' @noRd
brms_level_map <- function(expr, levels, data, env) {
  if (!(is.call(expr) && identical(expr[[1L]], as.name(":")))) return(NULL)
  lab <- tryCatch(as.character(group_values(expr, data, env)),
                  error = function(e) NULL)
  brms <- tryCatch(group_values_brms(expr, data, env),
                   error = function(e) NULL)
  if (is.null(lab) || length(lab) != length(brms)) return(NULL)
  stats::setNames(brms[match(levels, lab)], levels)
}

#' The prefix, the renamed coefficient and brms's coefficient name
#' (`get_rnames()`) of each dimension of one random-effect block, in the
#' block's own order. An `|ID|`-merged block spans several components,
#' and each coefficient takes the prefix of the component it came from.
#'
#' A block of a `gr(g, by = f)` term is one by-level of it, and brms's
#' `get_rnames()` pastes that level after the coefficient in the names
#' of its standard deviations and correlations, `sd_g__Intercept:fa`.
#' `rnames` carries that suffix; `rcoef` is the same name without it,
#' which is what brms's `r_` names and `ranef()` columns use.
#'
#' @noRd
brms_re_parts <- function(fit, bk) {
  cf <- brms_rename(bk[["cnms"]])
  pre <- character(length(cf))
  for (cp in bk[["components"]]) {
    lp <- fit$frame[["linpreds"]][[cp[["lp_key"]]]]
    if (is.null(lp)) next
    pos <- cp[["offset"]] + seq_len(cp[["dim"]])
    pre[pos] <- brms_lp_prefix(fit, lp)
    cf[pos] <- brms_rename(cp[["cnms"]])
  }
  rn <- ifelse(nzchar(pre), paste0(pre, "_", cf), cf)
  by <- bk[["by"]]
  list(prefix = pre, coef = cf, rcoef = rn,
       rnames = if (is.null(by)) rn else paste0(rn, ":", by$name))
}

#' brms's coefficient names for one random-effect block; see
#' `brms_re_parts()`.
#'
#' @noRd
brms_re_rnames <- function(fit, bk) brms_re_parts(fit, bk)$rnames

#' Whether a block's sampled `b` segment IS brms's `r_` coefficient: the
#' deviation of each level, laid out level by coefficient. A reduced-rank
#' block samples factor scores, an ICAR field samples its uncentered
#' values, and a smooth, Gaussian-process or SPDE block samples basis
#' weights; brms has no `r_` for any of those.
#'
#' @noRd
brms_block_has_r <- function(bk) {
  !identical(bk[["covstruct"]], "rr") && !cs_is_field(bk) &&
    !is.null(bk[["levels"]]) && !is.null(bk[["group_name"]])
}

#' Refuse the models whose brms names would merge two things, each with
#' brms's own message where brms has one:
#'
#' - two responses that `make_stan_names()` spells alike, `y_a` and
#'   `ya` (brms: "Cannot use the same response variable twice");
#' - two random-effect blocks that give one group the same coefficient
#'   (`frame_re()`): brms refuses the model, so there is no brms name for
#'   either copy, and two parameters under one name cannot both be read;
#' - an interaction group two of whose levels `combine_groups()` joins
#'   to one string, `1_2:3` and `1:2_3` both `1_2_3`. brms pastes before
#'   it builds the factor, so it fits the two as ONE level and pools
#'   their effects. Matching that would merge two groups the data keeps
#'   apart, and suffixing would give names brms never has, so the model
#'   is refused by name.
#'
#' @noRd
brms_check_re_dups <- function(fit) {
  rs <- names(fit$spec$responses)
  if (length(rs) > 1L && anyDuplicated(brms_stan_name(rs))) {
    frm_stop("Cannot use the same response variable twice in the same model. ",
             "brms spells a response without '_' and '.', so ",
             paste0("'", rs[brms_stan_name(rs) %in%
                              brms_stan_name(rs)[
                                duplicated(brms_stan_name(rs))]],
                    "'", collapse = " and "),
             " are one name; rename one of the columns", call. = FALSE)
  }
  seen <- character(0)
  for (bk in fit$frame[["re_blocks"]]) {
    if (cs_is_field(bk)) {
      next
    }
    g <- brms_group_name(bk)
    if (!is.null(bk[["levels"]])) {
      lev <- brms_levels(bk)
      if (anyDuplicated(lev)) {
        same <- bk[["levels"]][lev %in% lev[duplicated(lev)]]
        frm_stop("The levels ", paste0("'", same, "'", collapse = " and "),
                 " of group '", g, "' are one level in brms, which joins the ",
                 "parts of an interaction group with '_', and brms would ",
                 "pool their group-level effects. Recode the factors so that ",
                 "the joined levels differ, for example without '_' in them",
                 call. = FALSE)
      }
    }
    parts <- brms_re_parts(fit, bk)
    key <- paste(g, parts$rnames, sep = "\r")
    hit <- key %in% seen | duplicated(key)
    if (any(hit)) {
      i <- which(hit)[1L]
      frm_stop("Duplicated group-level effects are not allowed.\nOccured ",
               "for effect '", parts$coef[i], "' of group '", g, "'. Give ",
               "one of the two terms its own grouping column, a copy of the ",
               "factor under another name", call. = FALSE)
    }
    seen <- c(seen, key)
  }
  invisible(NULL)
}

#' Labels for a sampled parameter vector in template order, in brms's
#' spelling wherever brms has a parameter with the same content, and in
#' the internal spelling otherwise.
#'
#' - `beta`, `betad`: brms's names from `brms_coef_table()`, including
#'   the natural-scale name of an unmodeled distributional parameter,
#'   whose draws frmtmb.sample stores on that scale.
#' - `b`: `r_<group>[<level>,<coef>]`, with brms's `__<prefix>` after the
#'   group for a non-`mu` or multivariate component, for every block
#'   `brms_block_has_r()` accepts; a smooth's weights `s_<label>_<k>[i]`
#'   and an exact `gp()`'s `zgp_<term>[i]` (`brms_basis_labels()`); the
#'   states of `ar(cov = FALSE)` `zerr[i]`, of any other latent term
#'   `latent_state[i]`. Any other block keeps `b[<i>]`, the name the
#'   `stanfit` itself carries.
#' - `miss`: `miss_<i>` for an `mi()` value and brms's
#'   `Xme_<coef>[<i>]` for a `me()` latent value.
#' - `theta` of a `gp()` block: brms's `sdgp_<term>` and
#'   `lscale_<term>`, whose draws frmtmb.sample stores on brms's scales
#'   (`gp_brms_natural()`).
#' - everything else: the internal name, `theta_1`, `thetaac_1`,
#'   `meanme_<coef>` (brms's name and brms's scale), `logsdme_<coef>`,
#'   or the family's own extra-parameter names, with parentheses
#'   dropped. brms has no parameter with that content, except
#'   `meanme_<coef>`.
#'
#' `include_random = FALSE` drops `b` and `miss`, the layout of draws
#' taken with the random effects integrated out.
#'
#' @noRd
brms_par_labels <- function(fit, include_random = TRUE) {
  brms_check_re_dups(fit)
  tpl <- fit$frame[["par_template"]]
  lab <- brms_coef_names(fit)
  n_beta <- length(tpl[["beta"]])
  out <- character(0)
  for (cp in names(tpl)) {
    if (cp == "beta") {
      out <- c(out, lab[seq_len(n_beta)])
      next
    }
    if (cp == "betad") {
      # not lab[-seq_len(n_beta)]: with no location column that index is
      # empty and selects nothing, which dropped every betad label and
      # named the draws one column off (dev/ordmix-emptybeta.R)
      out <- c(out, lab[seq_along(lab) > n_beta])
      next
    }
    if (cp %in% c("b", "miss") && !include_random) next
    if (cp == "b") {
      out <- c(out, brms_r_labels(fit))
      next
    }
    if (cp == "miss") {
      out <- c(out, brms_miss_labels(fit))
      next
    }
    v <- names(tpl[[cp]])
    if (is.null(v)) {
      v <- paste0(cp, "_", seq_along(tpl[[cp]]), recycle0 = TRUE)
    }
    # a gp() block's sd and length scales are brms's sdgp_ and lscale_,
    # which a sampler stores on brms's scales (gp_brms_natural())
    if (cp == "theta") v <- gp_theta_labels(fit, v)
    out <- c(out, par_name_bare(v))
  }
  # brms's repair_stanfit(): a label given twice, such as the r_ level
  # names of `lvl 1` and `lvl.1`, takes a __1 suffix on the later copy
  make.unique(out, sep = "__")
}

#' The `miss` segment's labels, brms's names: `Ymi_<resp>[k]` for the
#' missing values of an `mi()` response, in the order of brms's `Jmi`,
#' `Yl_<resp>[k]` for every value of a `mi(sd)` one, with no `_<resp>` on a
#' model with one response, and `Xme_<coef>[<i>]` for the latent values of
#' a `me()` call (`rename_Xme()`), indexed by row, or by level of `gr`
#' with whitespace turned into `.`.
#'
#' @noRd
brms_miss_labels <- function(fit) {
  n <- length(fit$frame[["par_template"]][["miss"]])
  lab <- paste0("miss_", seq_len(n))
  multi <- length(fit$spec$responses) > 1L
  for (r in names(fit$frame[["mi_map"]] %||% list())) {
    m <- fit$frame[["mi_map"]][[r]]
    k <- match(m[["rows"]], sort(c(m[["rows"]], m[["unread"]])))
    if (!length(k)) next
    lab[m[["idx"]]] <- paste0(if (is.null(m[["se"]])) "Ymi" else "Yl",
                              if (multi) paste0("_", brms_stan_name(r)),
                              "[", k, "]")
  }
  for (t in fit$frame[["me"]]$terms %||% list()) {
    ix <- if (is.null(t$levels)) seq_along(t$idx) else
      gsub("[ \t\r\n]", ".", t$levels)
    lab[t$idx] <- paste0("Xme_", t$coef, "[", ix, "]")
  }
  lab
}

#' The `b` segment's labels, see `brms_par_labels()`.
#'
#' @noRd
brms_r_labels <- function(fit) {
  n_b <- length(fit$frame[["par_template"]][["b"]])
  lab <- paste0("b[", seq_len(n_b), "]")
  blocks <- fit$frame[["re_blocks"]]
  # a smooth's basis weights are brms's s_<label>_<k>, the coefficients
  # sds_<label>_<k> scales; an exact gp()'s are z, brms's zgp_<term>
  # (brms_basis_labels())
  bl <- brms_basis_labels(fit)
  for (bi in seq_along(blocks)) {
    if (!is.null(bl[[bi]])) lab[blocks[[bi]][["b_idx"]]] <- bl[[bi]]
  }
  for (bk in blocks) {
    # one latent per row and, under ma(), arma() and cosy(), one per group: the
    # chain's own states, which are not err, and `b[k]` in brms is a slope
    if (identical(bk[["covstruct"]], "latres")) {
      k <- seq_along(bk[["b_idx"]])
      # one block per response, under the suffix sderr carries
      rs <- if (length(fit$spec$responses) > 1L) {
        paste0("_", brms_stan_name(bk[["aux"]][["ac"]][["resp"]]))
      }
      # under ar(cov = FALSE) the states are one standard normal per row,
      # in row order: brms's own zerr, which its program declares and
      # scales into err
      st <- if (identical(bk[["aux"]][["kind"]], "condar")) "zerr" else
        "latent_state"
      lab[bk[["b_idx"]]] <- paste0(st, rs, "[", k, "]")
      next
    }
    if (!brms_block_has_r(bk)) next
    D <- bk[["dim"]]
    g <- brms_group_name(bk)
    parts <- brms_re_parts(fit, bk)
    lev <- brms_levels(bk, for_r = TRUE)
    k <- seq_along(bk[["b_idx"]]) - 1L
    li <- k %/% D + 1L
    ci <- k %% D + 1L
    pre <- parts$prefix[ci]
    lab[bk[["b_idx"]]] <- paste0("r_", g,
                                 ifelse(nzchar(pre), paste0("__", pre), ""),
                                 "[", lev[li], ",", parts$coef[ci], "]")
  }
  lab
}

#' brms's name for the smoothing standard deviation of each smooth
#' block, `sds_<prefix>_<label>_<k>` (`rename_sm()`), `NA` for any other
#' block. `k` counts the penalties of one smooth term, which frmtmb
#' holds as separate blocks under one label.
#'
#' @noRd
brms_sds_names <- function(fit) {
  blocks <- fit$frame[["re_blocks"]]
  out <- rep(NA_character_, length(blocks))
  seen <- character(0)
  for (bi in seq_along(blocks)) {
    bk <- blocks[[bi]]
    if (!identical(bk[["covstruct"]], "smooth")) next
    pre <- ""
    for (cp in bk[["components"]]) {
      lp <- fit$frame[["linpreds"]][[cp[["lp_key"]]]]
      if (!is.null(lp)) pre <- brms_lp_prefix(fit, lp)
    }
    # brms keeps a by-smooth's ':' in bs_sx:f2u_1 and drops it here,
    # sds_sxf2u_1
    base <- paste0("sds", if (nzchar(pre)) paste0("_", pre), "_",
                   gsub(":", "", brms_rename(bk[["group_name"]] %||%
                                               bk[["term_label"]]),
                        fixed = TRUE))
    seen <- c(seen, base)
    out[bi] <- paste0(base, "_", sum(seen == base))
  }
  out
}

#' brms's names for the `b` segment of a block brms keeps as basis
#' weights rather than `r_` coefficients, one character vector per
#' block (`NULL` for any other block):
#'
#' - a smooth: `s_<prefix>_<label>_<k>[i]`, the coefficients on the
#'   random part of the basis, which `sds_<prefix>_<label>_<k>` scales
#'   (brms's `s_1_1`, renamed by `rename_sm()`);
#' - an exact `gp()`: `zgp_<prefix>_<term>[i]`, the standardized values
#'   (brms's `zgp_1_1`, renamed by `rename_gp()`). Position `i` is the
#'   block's farthest-first order and not brms's first appearance, and
#'   the Cholesky factor that maps z to the field follows that order, so
#'   `zgp[i]` is not elementwise brms's `zgp[i]`; see the "The order of
#'   the field" section of `?frmtmb-gp`.
#'
#' An approximate `gp(k = )` keeps `b[i]`: its weights carry the
#' spectral density, where brms's `zgp` is standardized.
#'
#' @noRd
brms_basis_labels <- function(fit) {
  blocks <- fit$frame[["re_blocks"]] %||% list()
  out <- vector("list", length(blocks))
  sds <- brms_sds_names(fit)
  for (bi in which(!is.na(sds))) {
    n <- length(blocks[[bi]][["b_idx"]])
    out[[bi]] <- paste0(sub("^sds_", "s_", sds[bi]), "[", seq_len(n), "]")
  }
  for (e in gp_brms_terms(fit)) {
    for (k in seq_along(e$blocks)) {
      bk <- blocks[[e$blocks[k]]]
      if (!identical(bk[["covstruct"]], "gp")) next
      n <- length(bk[["b_idx"]])
      # brms puts a repeated label's suffix after the index (gp_brms_terms())
      dup <- e$dup[k] %||% ""
      base <- sub("^sdgp_", "zgp_", e$sdgp[k])
      base <- substr(base, 1L, nchar(base) - nchar(dup))
      out[[e$blocks[k]]] <- paste0(base, "[", seq_len(n), "]", dup)
    }
  }
  out
}

#' The random-effect blocks in brms's group-id order: response by
#' response, and within a response the distributional and nonlinear
#' parameters in the order the formula writes them, `mu` (the main
#' formula) first. brms numbers its ids that way (`sd_1`, `sd_2`, ...),
#' while it declares the predictors themselves in the family's order:
#' `bf(y ~ (1 | h), alpha ~ (1 | g), sigma ~ (1 | ga))` with
#' `skew_normal()` gives `sd_h`, `sd_g__alpha`, `sd_ga__sigma` but
#' `b_Intercept`, `b_sigma_Intercept`, `b_alpha_Intercept`
#' (dev/names-findings.md, item 1). Ties keep the frame's order, which is
#' the formula's within one predictor.
#'
#' @noRd
brms_block_order <- function(fit) {
  blocks <- fit$frame[["re_blocks"]] %||% list()
  order(brms_block_keys(fit, blocks), seq_along(blocks))
}

#' The sort key of each of `blocks` (the frame's, or
#' `by_merged_blocks()` of them) in brms's id order; see
#' `brms_block_order()`.
#'
#' @noRd
brms_block_keys <- function(fit, blocks) {
  if (!length(blocks)) return(numeric(0))
  rs <- names(fit$spec$responses)
  bform <- fit$bform
  forms <- if (inherits(bform, "frmtmb_mvformula")) bform$forms else
    list(bform)
  key <- vapply(blocks, function(bk) {
    best <- Inf
    for (cp in bk[["components"]]) {
      lp <- fit$frame[["linpreds"]][[cp[["lp_key"]]]]
      if (is.null(lp)) next
      ri <- match(lp[["resp"]] %||% rs[1L], rs)
      if (is.na(ri)) ri <- 1L
      f <- if (ri <= length(forms)) forms[[ri]]
      dp <- lp[["dpar"]]
      # a nonlinear parameter belongs to mu, which brms takes first
      at <- match(dp, names(f$nlforms))
      pos <- if (!is.na(at)) at / 1000 else {
        at <- match(dp, names(f$pforms))
        if (is.na(at)) 0 else at
      }
      best <- min(best, ri * 1e6 + pos)
    }
    if (is.finite(best)) best else 0
  }, 0)
  key
}

#' brms's parameter classes in `reorder_pars()`'s order, which is the
#' order of `variables()` and of the draws' columns. `.dpar` stands for
#' the model's distributional parameters, `.other` for a name brms has
#' no counterpart of (`theta_1`, `latent_state[k]`, `b[i]`).
#'
#' @noRd
brms_class_levels <- c(
  "b", "bs", "bsp", "bcs", "ar", "ma", "sderr", "lagsar", "errorsar",
  "car", "rhocar", "sdcar", "cosy", "cortime", "sd", "cor", "df", "sds",
  "sdgp", "lscale", ".dpar", "hs", "R2D2", "sdb", "sdbsp", "sdbs", "sdar",
  "sdma", "lncor", "Intercept", "tmp", "rescor", "delta", "simo", "r",
  "s", "zgp", "rcar", "sbhaz", "Ymi", "Yl", "meanme", "sdme", "corme",
  "Xme", ".other", "prior", "lprior", "lp",
  # a class reorder_pars() does not list sorts last, after lp__: brms
  # 2.23.0 lists a latent residual's err[k] there
  "err"
)

#' The permutation that puts brms names into brms's order
#' (`brms:::reorder_pars()`): by class (`brms_class_levels`), a class
#' `b` intercept before the other coefficients, then by the order brms
#' declares the parameters in. That last key is the order of `nm`
#' itself, except where brms's differs from the frame's:
#'
#' - `r_` coefficients: block by block in brms's id order
#'   (`brms_block_order()`), and within a block coefficient by
#'   coefficient, every level of one before the next (`r_1_1`,
#'   `r_1_2`), where the frame holds them level by level;
#' - the `me()` hyperparameters: group by group (`me_hyper_values()`).
#'
#' The `sd_` and `cor_` names come out of `hyp_env_vals()` in id order
#' already. The distributional parameters are ranked by the families'
#' own order, which is brms's `valid_dpars()`: `sigma_y`, `sigma_y2`
#' before `nu_y`.
#'
#' @noRd
brms_variable_sort <- function(fit, nm) {
  if (!length(nm)) return(integer(0))
  cl <- sub("[_[].*$", "", nm)
  # brms's class b is always b_<...>; the stanfit's `b[i]` is a block
  # brms has no counterpart of
  cl[cl == "b" & !startsWith(nm, "b_")] <- ".other"
  dps <- unique(c(
    unlist(lapply(fit$spec$responses, function(r) r[["family"]][["dpars"]])),
    unlist(lapply(fit$frame[["linpreds"]], `[[`, "dpar"))))
  is_dp <- (cl %in% dps | grepl("^theta[0-9]+$", cl)) &
    !cl %in% brms_class_levels
  rk <- match(cl, brms_class_levels)
  rk[is_dp] <- match(".dpar", brms_class_levels)
  rk[is.na(rk)] <- match(".other", brms_class_levels)
  dk <- integer(length(nm))
  dk[is_dp] <- match(cl[is_dp], c(dps, unique(cl[is_dp])))
  # a nonlinear parameter's intercept is an ordinary column of its b_
  # vector in brms's program, not a centered intercept, so it keeps its
  # place: b_a_Intercept, b_a_z, b_b_Intercept. So is the intercept of
  # `0 + Intercept` (or center = FALSE): brms lists b_sigma_Intercept,
  # b_Intercept, b_x, b_sigma_z for bf(y ~ 0 + Intercept + x, sigma ~ z)
  nl_int <- unlist(lapply(fit$frame[["linpreds"]], function(lp) {
    nlp <- if (!is.null(lp[["resp"]])) {
      fit$spec$responses[[lp[["resp"]]]][["nlpars"]]
    }
    if (lp[["dpar"]] %in% nlp || isFALSE(lp[["center"]])) {
      paste0("b_", brms_usc(brms_lp_prefix(fit, lp), "Intercept"))
    }
  }), use.names = FALSE)
  int <- cl == "b" & grepl("_Intercept([[][^]]*[]])?$", nm) &
    !nm %in% nl_int
  k1 <- k2 <- k3 <- rep(0, length(nm))
  rr <- brms_r_keys(fit)
  m <- match(nm, rr$label)
  hit <- !is.na(m)
  k1[hit] <- rr$block[m[hit]]
  k2[hit] <- rr$coef[m[hit]]
  k3[hit] <- rr$level[m[hit]]
  me <- fit$frame[["me"]]
  if (!is.null(me)) {
    n <- length(me$terms)
    mn <- names(me_hyper_values(me, numeric(n), numeric(n),
                                numeric(me$n_thetame %||% 0L)))
    mm <- match(nm, mn)
    k1[!is.na(mm)] <- mm[!is.na(mm)]
  }
  order(rk, dk, !int, k1, k2, k3, seq_along(nm))
}

#' The sort keys of every `r_` label of a fit (`brms_r_labels()`): the
#' block's rank in brms's id order, the coefficient within the block and
#' the level.
#'
#' @noRd
brms_r_keys <- function(fit) {
  blocks <- fit$frame[["re_blocks"]] %||% list()
  lab <- brms_r_labels(fit)
  rank <- match(seq_along(blocks), brms_block_order(fit))
  out <- list(label = character(0), block = integer(0), coef = integer(0),
              level = integer(0))
  for (bi in seq_along(blocks)) {
    bk <- blocks[[bi]]
    if (!brms_block_has_r(bk) || identical(bk[["covstruct"]], "latres")) {
      next
    }
    D <- bk[["dim"]]
    k <- seq_along(bk[["b_idx"]]) - 1L
    out$label <- c(out$label, lab[bk[["b_idx"]]])
    out$block <- c(out$block, rep(rank[bi], length(k)))
    out$coef <- c(out$coef, k %% D + 1L)
    out$level <- c(out$level, k %/% D + 1L)
  }
  out
}
