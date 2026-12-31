# frmtmb_spec + data -> frmtmb_frame: numeric design matrices, random-effect
# blocks, smooth bases, and the flat parameter template with index
# bookkeeping.
#
# Parameter layout (glmmTMB convention):
#   beta   - fixed effects of every primary (location) linear predictor of
#            every response (REML integrates these), including smooth
#            fixed (null-space) columns
#   betad  - fixed effects of all other dpar linear predictors
#   b      - all random-effect modes; each block level-major; |ID|-merged
#            blocks interleave their component coefficients within a level
#   theta  - all covariance / smoothing parameters
#   thetar - residual-correlation parameters (rescor only)
#
# Every linear predictor's Z spans the FULL b vector (sparse), so Z's
# column indices are b indices; |ID| merging is only a matter of column
# placement. Constant dpars keep their intercept column in betad but are
# excluded from estimation through the MakeADFun `map`.

#' Refuse a group-level coefficient that two terms of one linear
#' predictor both carry for the same grouping factor.
#'
#' `(1 | g) + (x | g)` gives g two independent intercept blocks, and
#' the likelihood sees only the sum of their variances, so the split
#' between them is not identified. lme4 and glmmTMB fit it anyway; brms
#' refuses it, and brms is the tiebreaker. The comparison is on the
#' coefficient names the design actually has, as brms's is, so
#' `(1 | g) + (0 + x | g)`, which splits one block into two without
#' repeating a coefficient, is still accepted. An exact twin term is
#' collapsed to one before this, as brms collapses it
#' (`drop_twin_bar_terms()`), and grouping factors are compared as
#' brms writes them (`expand_slash_groups()`, `mm_group_name()`).
#'
#' The glmmTMB covariance structures brms does not have are held to the
#' same rule: `rr(0 + x | g) + diag(0 + x | g)`, `equalto(...) + us(...)`
#' and `ar1(...) + diag(...)` on one factor and coefficient are refused.
#' brms has no verdict on them, and on the base commit they were not
#' identified at 150 groups either, apart from the known-matrix design
#' brms's own rule already covers.
#'
#' @noRd
refuse_duplicated_re <- function(cps) {
  seen_key <- character(0)
  seen_label <- character(0)
  seen_known <- logical(0)
  for (cp in cps) {
    known <- isTRUE(cp[["covstruct"]] %in% c("gr_cov", "gr_prec"))
    # the term as written, gr() and a covariance wrapper included, so
    # the two terms the message names can be told apart
    wr <- cp[["written"]] %||% cp[["bar"]]
    # a || term or a cor = FALSE one is named as the user wrote it, not
    # as the diag() term it is rewritten to
    lab <- if (!is.null(cp[["written_text"]])) {
      cp[["written_text"]]
    } else if (is.null(wr)) {
      cp[["label"]]
    } else {
      cs <- cp[["covstruct"]] %||% "us"
      if (cs %in% c("us", "gr_cov", "gr_prec", "us_t")) {
        paste0("(", deparse1(wr), ")")
      } else {
        paste0(cs, "(", deparse1(wr), ")")
      }
    }
    # brms compares grouping factors as the strings it writes, which is
    # what group_name holds: g/h arrives as g and g:h
    # (expand_slash_groups()), and a multi-membership group is named by
    # its members alone (mmg1g2), so weights or scale do not make it a
    # second factor
    grp <- cp[["group_name"]]
    keys <- paste0(grp, "\r", cp[["cnms"]])
    hit <- match(keys, seen_key)
    if (any(!is.na(hit))) {
      j <- which(!is.na(hit))[1L]
      frm_stop("Duplicated group-level effects are not allowed: the ",
               "coefficient '", cp[["cnms"]][j], "' of group '",
               grp, "' appears in both ",
               seen_label[hit[j]], " and ", lab, ". Only the sum ",
               "of the two variances is identified; write the coefficient ",
               "in one term",
               # an animal model's genetic and permanent-environment terms
               # ARE identified, through the matrix, and brms writes the
               # second on a copy of the column; so does this package
               if (known || seen_known[hit[j]]) {
                 paste0(". A term with a known covariance, gr(cov = ) or ",
                        "gr(prec = ), beside an ordinary one on the same ",
                        "factor is written on a copy of the column, as brms ",
                        "writes it: d$", cp[["group_name"]], "2 <- d$",
                        cp[["group_name"]], " and (1 | ",
                        cp[["group_name"]], "2)")
               }, call. = FALSE)
    }
    seen_key <- c(seen_key, keys)
    seen_label <- c(seen_label, rep(lab, length(keys)))
    seen_known <- c(seen_known, rep(known, length(keys)))
  }
  invisible(NULL)
}

#' Sum of offset() terms of one linear predictor, evaluated against the
#' combined model frame (whose columns are named by deparsed expressions).
#'
#' @noRd
extract_offset <- function(tt, mf, env) {
  oi <- attr(tt, "offset")
  if (is.null(oi) || !length(oi)) return(NULL)
  vars <- attr(tt, "variables")
  off <- 0
  for (i in oi) {
    expr <- vars[[i + 1L]]
    v <- mf[[deparse1(expr)]]
    if (is.null(v)) v <- eval(expr, mf, env)
    off <- off + as.numeric(v)
  }
  off
}

#' The variables of the `offset()` terms of a formula's right-hand side.
#'
#' @noRd
offset_vars <- function(f) {
  walk <- function(e) {
    if (!is.call(e)) return(character(0))
    if (identical(e[[1L]], as.name("offset"))) return(all.vars(e))
    unlist(lapply(as.list(e)[-1L], walk))
  }
  if (is.null(f)) return(character(0))
  unique(as.character(walk(if (inherits(f, "formula")) f[[length(f)]]
                           else f)))
}

#' The variables one dpar needs in the combined model frame: parametric
#' terms, bar variables, and raw smooth variables (never the s() calls
#' themselves, which model.frame cannot evaluate).
#'
#' @noRd
dpar_frame_rhs <- function(dp) {
  if (!is.null(dp[["nl_body"]])) {
    parts <- lapply(dp[["datavars"]], as.name)
    if (!length(parts)) return(1)
    out <- NULL
    for (p in parts) out <- if (is.null(out)) p else call("+", out, p)
    return(out)
  }
  parts <- list(reformulas::RHSForm(dp[["fixed"]]))
  for (rt in dp[["re"]] %||% list()) {
    for (v in by_term_vars(rt)) parts <- c(parts, list(as.name(v)))
    if (is.null(rt$mm)) {
      # a group-level mo() term's placeholder is not data; the variable
      # its mo() reads is
      lhs <- mo_ph_unwrite(rt$bar[[2]], dp[["mo_re"]], arg = TRUE)
      parts <- c(parts, list(lhs, rt$bar[[3]]))
      next
    }
    # mm(g1, g2) is not a model-frame variable: the member factors are,
    # and so is every mmc() argument. The mmc()-stripped left side goes
    # in as an expression so data-dependent bases still freeze.
    parts <- c(parts, list(rt$mm$lhs), rt$mm$groups)
    for (mc in rt$mm$mmc) parts <- c(parts, mc$exprs)
    for (v in all.vars(rt$mm$weights_expr)) {
      parts <- c(parts, list(as.name(v)))
    }
  }
  for (sspec in dp[["smooth"]] %||% list()) {
    # a smooth's term can be an expression (s(exp(x)), as brms fits it),
    # which the frame evaluates; as a name it was a column nobody has
    for (tm in sspec$term) {
      # a backticked column has no Stan name; brms 2.23.0 cannot parse
      # s(`my x`) ("unexpected symbol") and names nothing for it
      if (grepl("`", tm, fixed = TRUE)) {
        frm_stop("The smooth of ", tm, " is not supported: its variable ",
                 "is not a syntactic name, which brms 2.24.0 cannot parse ",
                 "in a smooth either. Rename the column, or compute it ",
                 "under a syntactic name", call. = FALSE)
      }
      parts <- c(parts, list(str2lang(tm)))
    }
    if (!is.null(sspec$by) && sspec$by != "NA") {
      parts <- c(parts, list(as.name(sspec$by)))
    }
  }
  for (ent in dp[["mo"]] %||% list()) {
    for (v in all.vars(ent$expr)) parts <- c(parts, list(as.name(v)))
    if (!is.null(ent$mult)) parts <- c(parts, list(ent$mult))
    for (v in all.vars(ent$mult)) parts <- c(parts, list(as.name(v)))
  }
  for (ent in dp[["miterms"]] %||% list()) {
    if (!is.null(ent$mult)) parts <- c(parts, list(ent$mult))
    if (!is.null(ent$idx)) parts <- c(parts, list(ent$idx))
  }
  for (v in me_frame_vars(dp)) parts <- c(parts, list(as.name(v)))
  for (cexpr in dp[["csterms"]] %||% list()) {
    for (v in all.vars(cexpr)) parts <- c(parts, list(as.name(v)))
  }
  for (ge in dp[["gpterms"]] %||% list()) {
    for (ex in c(ge$exprs, if (!is.null(ge$by)) list(ge$by))) {
      for (v in all.vars(ex)) parts <- c(parts, list(as.name(v)))
    }
  }
  # a field special (car(), spde()) needs its grouping variable in the
  # frame; the adjacency and mesh matrices are external data, like
  # gr(cov = A)'s. The RAW variables go in, not the expression - a
  # call-valued gr (gr = factor(node)) is evaluated against the frame at
  # assembly, the way every other special resolves its arguments, and
  # model.frame cannot be asked to carry the call itself.
  for (ft in dp[["fieldterms"]] %||% list()) {
    for (v in all.vars(ft[["gr"]])) parts <- c(parts, list(as.name(v)))
  }
  out <- NULL
  for (p in parts) out <- if (is.null(out)) p else call("+", out, p)
  out
}

#' mi() and me() interaction multipliers scale a single coefficient, so
#' they have to be one numeric column; a factor or character multiplier
#' would need contrast expansion, which the latent machinery has no
#' column for. Reject those up front: as.numeric() on a character vector
#' yields all-NA and the failure only surfaces as "NA/NaN gradient
#' evaluation" from the optimizer. A mo() multiplier is coded as brms
#' codes it instead (mo_sp_design()).
#'
#' @noRd
check_special_mult <- function(mult, expr, fn) {
  if (is.logical(mult)) return(as.numeric(mult))
  if (!is.numeric(mult) || is.factor(mult)) {
    frm_stop(fn, "() interactions support numeric multipliers only: ",
             deparse1(expr), " is ", class(mult)[1L],
             "; expand it to numeric indicator columns first", call. = FALSE)
  }
  as.numeric(mult)
}

#' brms enumerates its special terms in terms() order, so every mo()
#' main effect is numbered before any mo() interaction and simo_1 is not
#' always the first mo() written. Our parser keeps the written order and
#' emits mo(x):z ahead of the mo(x) that `mo(x) * z` implies, so the mo
#' list is re-sorted before the frame hands out simplexes; otherwise
#' zeta<j> and brms's simo_<j> would name different terms. mi() terms
#' are sorted by the same call, for the same reason one step later: it is
#' the order their coefficients are numbered and reported in.
#'
#' Sorting by interaction order alone reproduces terms(): order() is
#' stable, so terms of equal order keep the order they were written in,
#' which is what terms() does with keep.order = FALSE.
#'
#' @noRd
mo_terms_in_brms_order <- function(mo_terms) {
  if (length(mo_terms) < 2L) return(mo_terms)
  ord <- vapply(mo_terms, function(e) mo_interaction_order(e[["mult"]]),
                integer(1))
  mo_terms[order(ord)]
}

#' The names of every function an expression calls, at any depth, so a
#' `mo()` term can refuse a latent variable inside it.
#'
#' @noRd
mo_call_heads <- function(e) {
  if (!is.call(e)) return(character(0))
  c(if (is.name(e[[1L]])) as.character(e[[1L]]),
    unlist(lapply(as.list(e)[-1L], mo_call_heads)))
}

#' How many `:`-separated components a term has, counting the special
#' itself. A NULL multiplier is a main effect, order 1.
#'
#' @noRd
mo_interaction_order <- function(mult) {
  if (is.null(mult)) return(1L)
  count <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name(":"))) {
      count(e[[2L]]) + count(e[[3L]])
    } else 1L
  }
  1L + count(mult)
}

#' The columns each `mo()` term of one linear predictor codes, brms's
#' sp model matrix (`brms:::sp_model_matrix()`).
#'
#' brms replaces each `mo()` call of the special terms by a column of
#' ones and takes `model.matrix()` of the result, so a term's columns
#' are the columns its other factors code, each with its own simplex and
#' coefficient: `mo(x):z` is one column `z`, `mo(x) * f` with a factor
#' `f` of levels a, b, c gives `mox` and the contrasts `mox:fb` and
#' `mox:fc`, and `mo(x):f` without the main term codes every level,
#' `mox:fa`, `mox:fb`, `mox:fc`, which is `model.matrix()`'s own rule for
#' a factor whose margin is not in the formula. One formula holds every
#' term, so that rule sees the main terms. The names put the factors in
#' the order of brms's name (`mo_term_entries()`).
#'
#' This is brms 2.24.0's program: `mo(x) * f` with a three-level `f` is
#' `bsp[1] mo(simo_1) + bsp[2] mo(simo_2) Csp_1 + bsp[3] mo(simo_3)
#' Csp_2`, with `Csp_1` and `Csp_2` the indicators of `fb` and `fc`.
#' brms 2.23.0 multiplied every column by `Csp_1` and stopped on a
#' factor of three or more levels (brms#1828).
#'
#' Returns one element per entry: `labels`, `mult` (the column values,
#' `NULL` for a main term) and `mm_col` (the model-matrix column a
#' newdata row is rebuilt from), and attribute `"mm"`, what that
#' rebuilding needs.
#'
#' @noRd
mo_sp_design <- function(ents, mf, env) {
  vkeys <- vapply(ents, function(e) deparse1(e$expr), "")
  mo_keys <- vapply(ents, function(e) {
    deparse1(as.call(list(as.name("mo"), e$expr)))
  }, "")
  mo_nm <- paste0("mo", vkeys)
  has_mult <- vapply(ents, function(e) !is.null(e$mult), NA)
  out <- lapply(seq_along(ents), function(i) {
    list(labels = mo_nm[i], mult = list(NULL), mm_col = NA_character_)
  })
  if (!any(has_mult)) return(out)
  ukeys <- unique(vkeys)
  dummies <- paste0(".frm_mod", seq_along(ukeys))
  dum <- dummies[match(vkeys, ukeys)]
  facs <- lapply(seq_along(ents), function(i) {
    f <- ents[[i]]$factors %||%
      c(mo_keys[i], if (has_mult[i]) {
        vapply(colon_factors(ents[[i]]$mult), deparse1, "")
      })
    f[f == mo_keys[i]] <- dum[i]
    f
  })
  fo <- stats::as.formula(paste("~", paste(vapply(facs, paste, "",
                                                  collapse = ":"),
                                           collapse = " + ")), env = env)
  md <- as.data.frame(mf)
  for (d in dummies) md[[d]] <- rep(1, nrow(md))
  tt <- stats::terms(fo)
  mfr <- stats::model.frame(tt, md, na.action = stats::na.pass)
  mm <- stats::model.matrix(tt, mfr)
  asgn <- attr(mm, "assign")
  fmat <- attr(tt, "factors")
  for (i in which(has_mult)) {
    j <- which(vapply(seq_len(ncol(fmat)), function(k) {
      setequal(rownames(fmat)[fmat[, k] > 0], facs[[i]])
    }, NA))
    cols <- which(asgn == j[1L])
    raw <- colnames(mm)[cols]
    # model.matrix() names a column's factors in the order the formula
    # first reads its variables, which is how brms's names arise: the
    # special terms alone, in terms() order, so `z * mo(x)` is mox:z and
    # `z + mo(x):z` is z:mox
    labs <- vapply(raw, function(cn) {
      pieces <- strsplit(cn, ":", fixed = TRUE)[[1L]]
      pieces[pieces == dum[i]] <- mo_nm[i]
      paste(pieces, collapse = ":")
    }, "")
    out[[i]] <- list(labels = unname(labs),
                     mult = lapply(cols, function(k) unname(mm[, k])),
                     mm_col = raw)
  }
  attr(out, "mm") <- list(terms = stats::delete.response(stats::terms(mfr)),
                          xlev = stats::.getXlevels(tt, mfr),
                          contrasts = attr(mm, "contrasts"),
                          dummies = dummies)
  out
}

#' The `mo()` multipliers of one linear predictor on new data, by
#' model-matrix column (`mo_sp_design()`'s `"mm"`), or `NULL` when the
#' predictor has none.
#'
#' @noRd
mo_sp_newdata <- function(lp, newdata) {
  spec <- lp[["mo_mm"]]
  if (is.null(spec)) return(NULL)
  nd <- as.data.frame(newdata)
  for (d in spec$dummies) nd[[d]] <- rep(1, nrow(nd))
  mf2 <- stats::model.frame(spec$terms, nd, na.action = stats::na.pass,
                            xlev = spec$xlev)
  mm <- stats::model.matrix(spec$terms, mf2, contrasts.arg = spec$contrasts)
  if (anyNA(mm)) {
    frm_stop("A mo() interaction's multiplier has missing values in ",
             "newdata", call. = FALSE)
  }
  mm
}

#' A placeholder of `mo_bar_rewrite()` in a group-level term, back as
#' the `mo()` call it stands for, or, with `arg = TRUE`, as the variable
#' that call reads.
#'
#' @noRd
mo_ph_unwrite <- function(e, map, arg = FALSE) {
  if (!length(map) || is.null(e)) return(e)
  sub <- lapply(map, function(m) {
    if (arg) m$expr else as.call(list(as.name("mo"), m$expr))
  })
  do.call(substitute, list(e, sub))
}

#' Column names of a group-level term with its placeholders named as
#' brms names them: `.frm_mo1` is `mox`, `.frm_mo1:z` is `mox:z`.
#'
#' @noRd
mo_ph_rename <- function(cn, map) {
  if (!length(map)) return(cn)
  vapply(cn, function(x) {
    p <- strsplit(x, ":", fixed = TRUE)[[1L]]
    hit <- p %in% names(map)
    p[hit] <- vapply(p[hit], function(ph) {
      paste0("mo", deparse1(map[[ph]]$expr))
    }, "")
    paste(p, collapse = ":")
  }, "", USE.NAMES = FALSE)
}

#' Whether any linear predictor of a frame has a group-level `mo()`
#' column.
#'
#' @noRd
frame_has_mo_re <- function(frame) {
  any(vapply(frame[["linpreds"]], function(lp) {
    length(lp[["Z_mo"]]) > 0L
  }, NA))
}

#' The position in `lp$mo` of the population-level `mo()` column a
#' group-level column named `name` varies, `NA` when there is none.
#' Matched as a set of factors, so `(mo(x):z | g)` finds the `z:mox` of
#' `z + mo(x):z`.
#'
#' @noRd
mo_re_index <- function(lp, name) {
  key <- function(s) {
    vapply(strsplit(s, ":", fixed = TRUE), function(p) {
      paste(sort(p), collapse = ":")
    }, "")
  }
  match(key(name), key(vapply(lp[["mo"]] %||% list(), `[[`, "", "label")))
}

#' The coefficient columns of every group-level `mo()` term of one
#' linear predictor, each with the population-level `mo()` column whose
#' coefficient it varies (its position in `lp$mo`).
#'
#' brms requires that column ("Special group-level terms require
#' corresponding population-level terms") and reads the group-level
#' coefficient as a deviation of that column's `bsp` on that column's
#' simplex (`mo_re_index()`). A `(mo(x) | g)` with no population-level
#' `mo(x)` is refused: brms 2.23.0 writes Stan code that reads no
#' simplex and drops the term without a word.
#'
#' @noRd
mo_re_link <- function(lp, components, re_blocks, comp_block, comp_offset) {
  out <- list()
  for (ci in lp[["comp_ids"]]) {
    cp <- components[[ci]]
    if (is.null(cp[["mo_re"]])) next
    bk <- re_blocks[[comp_block[ci]]]
    for (cf in cp$mo_re$cf) {
      k <- mo_re_index(lp, cp$cnms[cf])
      if (is.na(k)) {
        frm_stop("Special group-level terms require corresponding ",
                 "population-level terms: ", cp$cnms[cf], " in ",
                 cp$label, " varies the coefficient of a mo() column the ",
                 "formula does not have. Add the population-level term, ",
                 "e.g. y ~ mo(x) + (mo(x) | g)", call. = FALSE)
      }
      if (identical(as.integer(lp[["mo"]][[k]][["D"]]), 0L)) {
        # the column is 0 on every row, so a variance of its coefficient
        # over the levels has nothing to act on; fitted, it printed its
        # start value as an estimate
        frm_stop(cp$cnms[cf], " in ", cp$label, ": ",
                 deparse1(lp[["mo"]][[k]][["expr"]]), " has one value, so ",
                 "the mo() term is 0 on every row and its coefficient ",
                 "cannot vary over the levels of a group. Remove it from ",
                 "the group-level term", call. = FALSE)
      }
      cols <- bk[["c_idx"]][(seq_len(bk[["n_levels"]]) - 1L) * bk[["dim"]] +
                              comp_offset[ci] + cf]
      out[[length(out) + 1L]] <- list(cols = cols, mo = k)
    }
  }
  out
}

#' ar1()/hetar1() correlate two levels by their POSITION in the ordering
#' factor, never by the distance between the labels: with times 1..6 and
#' 10 present, cor(t6, t10) is fitted as rho, not rho^4, and rho itself
#' comes out biased. glmmTMB reads the levels the same way and our
#' agreement tests pin that reading down, so the likelihood stays as it
#' is and the user gets told instead. Silence is right when the labels
#' carry no numbers: position is then the only meaning available.
#' `[glmmTMB#1278]`
#'
#' @noRd
warn_ar1_level_gaps <- function(bar, mf, cs_name) {
  v <- all.vars(bar[[2]])
  if (length(v) != 1L || !is.factor(mf[[v]])) return(invisible(NULL))
  lv <- levels(mf[[v]])
  pos <- suppressWarnings(as.numeric(lv))
  if (anyNA(pos) || any(pos != trunc(pos))) return(invisible(NULL))
  gap <- which(abs(diff(pos)) != 1)
  if (!length(gap)) return(invisible(NULL))
  i <- gap[1L]
  frm_warning(cs_name, "(): the levels of '", v, "' are whole numbers but ",
              "not consecutive ('", lv[i], "' is followed by '", lv[i + 1L],
              "'), and ", cs_name, "() correlates levels by position, so ",
              "that gap counts as a single step. For irregularly spaced ",
              "positions use ou() over num_factor(): ou(num_factor(", v,
              ") + 0 | ...)", call. = FALSE)
  invisible(NULL)
}

#' The two values of a bernoulli response in the order that codes them
#' 0 and 1: brms's `data_response()` takes the levels of
#' `as.factor(y)`, and a numeric response with one value is read as the
#' 1 of 0 and 1 unless that value is 0. A logical is read as the number
#' it is, so an all-`TRUE` response is all successes, where brms's
#' `as.factor(TRUE)` has one level and codes it 0.
#'
#' @noRd
bernoulli_levels <- function(y) {
  if (is.logical(y)) y <- as.numeric(y)
  lv <- levels(as.factor(y))
  if (is.numeric(y) && length(lv) == 1L) {
    lv <- if (lv == "0") c("0", "1") else c("0", lv)
  }
  lv
}

#' A bernoulli response coded 0 and 1 against `levels`, brms's
#' `as.integer(as_factor(y, levels)) - 1`, refused in brms's words when
#' a value is not one of the two.
#'
#' @noRd
bernoulli_code <- function(y, levels, what = "Family 'bernoulli'") {
  if (is.logical(y)) y <- as.numeric(y)
  code <- as.integer(factor(y, levels = levels)) - 1L
  bad <- !is.na(y) & (is.na(code) | code > 1L)
  if (any(bad)) {
    frm_stop(what, " requires responses to contain only two different ",
             "values", if (length(levels) <= 2L) {
               paste0(", and the fitted model codes ",
                      paste0("'", levels, "' as ", seq_along(levels) - 1L,
                             collapse = " and "), ". The value(s) ",
                      paste0("'", unique(as.character(y[bad])), "'",
                             collapse = ", "), " are neither")
             }, call. = FALSE)
  }
  as.numeric(code)
}

#' A bernoulli response read from newdata, on the 0 and 1 codes the fit
#' stores, which is what every quantity that compares it with the draws
#' or the fitted values needs. Any other response is returned as it is.
#'
#' @noRd
response_codes_newdata <- function(rspec, y, what) {
  lv <- rspec$family[["bin_levels"]]
  if (is.null(lv) || is.null(y)) return(y)
  bernoulli_code(y, lv, what = paste0(what, ": family 'bernoulli'"))
}

#' Pull one response out of the combined model frame and coerce it to the
#' numeric form the objective needs. Ordinal factors become category
#' codes and keep their labels in a `y_levels` attribute, a bernoulli
#' response is coded 0 and 1 by level order as brms codes it and keeps
#' the two values in a `bin_levels` attribute, binomial two-level
#' factors become 0/1, and unsupported factor responses or non-finite
#' values are rejected here. A family that already carries `bin_levels`
#' (a refit of a fitted model) is coded against those.
#'
#' @noRd
extract_y <- function(resp, mf) {
  y <- mf[[deparse1(resp$resp_expr)]]
  if (is.null(y)) {
    y <- eval(resp$resp_expr, mf, resp$formula_env)
  }
  lv <- NULL
  bin_lv <- NULL
  if (identical(resp$family[["family"]], "bernoulli") && !is.matrix(y)) {
    uy <- if (is.numeric(y)) unique(y[!is.na(y)])
    if (is.null(resp$family[["bin_levels"]]) && length(uy) &&
          all(uy > 0 & uy < 1)) {
      # coded as brms codes them, but two values inside (0, 1) are
      # usually a proportion, which the coding turns into successes and
      # failures without a word (lme4#682); -0.5 and 0.5 are not
      frm_warning("Family 'bernoulli': the response takes only the ",
                  "values ", paste(sort(uy), collapse = " and "),
                  ", which lie strictly between 0 and 1. They are coded ",
                  "0 and 1 by their order, as brms codes them. If they ",
                  "are proportions, fit them with binomial() and ",
                  "trials(), or with Beta()", call. = FALSE)
    }
    bin_lv <- resp$family[["bin_levels"]] %||% bernoulli_levels(y)
    y <- bernoulli_code(y, bin_lv)
  } else if (identical(resp$family[["type"]], "categorical")) {
    # a nominal response: the level order fixes the reference category
    # and the dpar names, and the codes carry no meaning without the
    # labels, so simulate() and the probability columns can restore them
    known <- resp$family[["cat_levels"]]
    lv <- if (!is.null(known)) {
      # frm() already read the levels off this response (and said so, if
      # coercing a character vector); repeating the message here would
      # print it twice for one fit
      obs <- levels(factor(y))
      if (!all(obs %in% known)) {
        frm_stop("categorical(): the response holds values (",
                 paste(setdiff(obs, known), collapse = ", "),
                 ") that are not among the family's categories (",
                 paste(known, collapse = ", "), ")", call. = FALSE)
      }
      known
    } else {
      categorical_y_levels(y, deparse1(resp$resp_expr))
    }
    if (!is.null(lv)) y <- as.numeric(factor(y, levels = lv))
  } else if (is.factor(y) && identical(resp$family[["type"]], "ordinal")) {
    # An unordered factor's level order is alphabetical unless someone
    # set it, and that order IS the model here. brms 2.23.0 refuses it;
    # this used to warn and fit.
    code0 <- ord_code0(resp$family)
    if (!is.ordered(y)) {
      frm_stop("Family '", resp$family[["family"]], "' requires either ",
               if (code0 == 0L) "non-negative" else "positive",
               " integers or ordered factors as responses. '",
               deparse1(resp$resp_expr), "' is an unordered factor, whose ",
               "level order (", paste(levels(y), collapse = " < "),
               ") is not a category order anyone stated. Use ",
               "factor(..., levels = ..., ordered = TRUE)", call. = FALSE,
               package = frm_family_package(resp$family))
    }
    # the codes carry no meaning without the labels, and simulate() has
    # to hand draws back in the response's own type
    lv <- levels(y)
    # category codes 1..K in level order; brms codes a hurdle family's
    # first level as the category 0
    y <- as.numeric(y) - 1 + code0
  } else if (is.character(y) &&
               identical(resp$family[["type"]], "ordinal")) {
    # brms 2.23.0 refuses text, digits too, with this sentence.
    # Labels have no category order, and the
    # coercion below turned them into NA, which stopped later in an
    # anonymous internal error
    code0 <- ord_code0(resp$family)
    frm_stop("Family '", resp$family[["family"]], "' requires either ",
             if (code0 == 0L) "non-negative" else "positive",
             " integers or ordered factors as responses. '",
             deparse1(resp$resp_expr), "' is a character vector (",
             paste0("'", utils::head(unique(y[!is.na(y)]), 4L), "'",
                    collapse = ", "),
             "). Use as.integer() for codes, or ",
             "factor(..., levels = ..., ordered = TRUE) with the ",
             "levels in their order", call. = FALSE,
             package = frm_family_package(resp$family))
  } else if (is.factor(y)) {
    if (!identical(resp$family[["family"]], "binomial") || nlevels(y) != 2L) {
      frm_stop("Factor responses are only supported for binomial families ",
               "with 2 levels (ordinal families accept ordered factors)",
               call. = FALSE)
    }
    y <- as.numeric(y) - 1
  }
  if (is.matrix(y) && ncol(y) == 1L) {
    y <- drop(y)   # scale() and friends return n x 1 matrices (glmmTMB#937)
  }
  if (is.matrix(y)) {
    storage.mode(y) <- "double"
  } else {
    y <- as.numeric(as.vector(y))
  }
  if (any(!is.finite(y) & !is.na(y))) {
    frm_stop("Non-finite (Inf/NaN) values in the response are not allowed",
             call. = FALSE)
  }
  # attached last: the numeric coercions above drop attributes
  if (!is.null(lv)) attr(y, "y_levels") <- lv
  if (!is.null(bin_lv)) attr(y, "bin_levels") <- bin_lv
  y
}

#' The families that need a number of trials, as brms's `has_trials()`
#' lists them among the families frmtmb has. `multinomial` could read
#' its trials from the row sums, and did; brms requires the term and
#' checks it against the row sums, and so does frmtmb now.
#'
#' @noRd
trials_families <- c("binomial", "beta_binomial", "zero_inflated_binomial",
                     "zero_inflated_beta_binomial",
                     "multinomial", "dirichlet_multinomial")

#' Refuse `se()` on a family whose density does not read it.
#'
#' A capability test, not a name test. `se()` is the one core addition
#' term whose whole effect lives inside the density: the core neither
#' multiplies it in nor reshapes anything with it, it only hands
#' `aterms[["se"]]` to the family and maps out a now redundant `sigma`.
#' So the question is whether the density READS it, and the family
#' answers by declaring it, which is what `accepts_aterms` and
#' `required_aterms` are for. An undeclared family (`accepts_aterms =
#' NULL`, which otherwise means "every term") is refused, because "did
#' not say" cannot mean yes for a term that changes nothing unless it is
#' read: that is the same silent wrong answer the allow-list exists to
#' close.
#'
#' It reads the formula and the family only, so `assemble_frame()` also
#' runs it before the data check when the `se()` column is missing, as
#' brms refuses the term from the formula alone.
#'
#' @noRd
check_se_declared <- function(resp) {
  if (family_declares_aterm(resp$family, "se")) return(invisible(NULL))
  frm_stop(
    "se() carries a known standard deviation into the density, ",
    "so only a family that reads it can be given one, and '",
    resp$family[["family"]], "' does not declare that it does. ",
    "A family declares it with frmtmb_family(accepts_aterms = ",
    "c(..., \"se\")) or with required_aterms = \"se\", which ",
    "also refuses a model that leaves the term out. The density ",
    "then reads aterms[[\"se\"]] as the standard deviation, and ",
    "honors se(x, sigma = TRUE) by reading aterms[[\"se_sigma\"]] ",
    "and using sqrt(dpars[[\"sigma\"]]^2 + aterms[[\"se\"]]^2) ",
    "where it is TRUE. The built-in families that read it are ",
    "gaussian, student and skew_normal", call. = FALSE,
    package = frm_family_package(resp$family))
}

#' Refuse a group-level category-specific term, `(cs(x) | g)`, where it
#' has no meaning or no fit.
#'
#' brms fits it on the ordinal families, in the formula of the latent
#' predictor, and says in these words that no other family or parameter
#' takes it. It also stops on `gr(by = )` beside it, and writes a Stan
#' program with undefined names for `mm()`. The bar form `cs(x | g)`, a
#' compound-symmetry covariance, is a different thing and is not reached
#' here.
#'
#' @noRd
check_cs_in_bar <- function(resp) {
  fam <- resp$family
  for (dp in resp$dpars) {
    for (re in dp[["re"]] %||% list()) {
      if (is.null(re[["cs_lhs"]])) next
      term <- paste0("(", deparse1(re$written), ")")
      check_cs_target(fam, dp[["name"]], paste0("the group-level term ", term))
      bad <- if (!is.null(re$mm)) "mm()" else if (!is.null(re$by)) {
        "gr(by = )"
      } else if (!re$covstruct %in% c("us", "diag", "us_t", "diag_t",
                                      "gr_cov", "gr_prec")) {
        paste0(re$covstruct, "()")
      }
      if (!is.null(bad)) {
        frm_stop("A group-level cs() term is not supported with ", bad, ": ",
                 term, ". Write it in a plain (... | g) or (... || g) term",
                 call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

#' Stop where a predictor takes no category-specific effect: `what` is
#' the term that asks for one.
#'
#' @noRd
check_cs_target <- function(fam, dpar, what) {
  ord_mix <- !is.null(fam[["mix"]][["ord"]])
  ordinal <- identical(fam[["type"]], "ordinal")
  if (is.null(cs_target_family(fam, dpar)) &&
        (ordinal || !grepl("^mu[0-9]*$", dpar))) {
    # brms's sentence first, on any family (sigma ~ cs(w) on a
    # gaussian too)
    frm_stop("Category specific effects are only supported for the ",
             "main parameter 'mu'. cs() moves the thresholds of an ",
             "ordinal family's latent predictor",
             if (ord_mix) {
               ", which in an ordinal mixture is mu1, mu2, ..."
             },
             ", and `", dpar, "`, which has ", what, ", is not that ",
             "predictor", call. = FALSE)
  }
  if (!ordinal) {
    frm_stop("Category specific effects are not supported for this ",
             "family. cs() needs an ordinal family: cumulative(), ",
             "sratio(), cratio(), acat() or hurdle_cumulative(), and ",
             "this model has ", what, call. = FALSE)
  }
  if (thres_grouped(fam)) {
    # brms 2.23.0 refuses the pair in the same words
    frm_stop("Cannot use category specific effects in models with ",
             "multiple thresholds. cs() gives each threshold ",
             "position one coefficient, and with thres(gr = ) the ",
             "positions differ by group; this model has ", what,
             call. = FALSE)
  }
  invisible(NULL)
}

#' Split one group-level category-specific component over the `K1`
#' thresholds: one component per coefficient and threshold, coefficient
#' slowest, which is brms's order of the block's columns.
#'
#' Each threshold's part of the predictor is a linear predictor of its
#' own that no coefficient but these enters (cs_group_lp()), so the
#' block spans `K1` predictors as an `|ID|` block does, and what reads
#' such a block reads this one.
#'
#' @noRd
cs_component_split <- function(cp, K1) {
  cols <- if (cp$dim > 1L) {
    lapply(gr_known_split(cp), function(s) {
      s$label <- cp$label
      s
    })
  } else {
    list(cp)
  }
  out <- list()
  for (s in cols) {
    for (k in seq_len(K1)) {
      s$lp_key <- cs_group_key(cp$resp, cp$dpar, k)
      s$cs_k <- k
      out[[length(out) + 1L]] <- s
    }
  }
  out
}

#' A coefficient's name at threshold `k`, as brms writes it, or as it is
#' where the term is not category-specific.
#'
#' @noRd
cs_coef_name <- function(x, k) if (is.null(k)) x else paste0(x, "[", k, "]")

#' How the block key of a group-level cs() term starts. A key a user
#' writes holds the label first, and no name starts with a space.
#'
#' @noRd
cs_group_id <- " cs"

#' The name a threshold's group-level predictor goes by among the
#' distributional parameters, and its key among the linear predictors.
#'
#' @noRd
cs_group_dpar <- function(dpar, k) paste0(".csg_", dpar, "_", k)

#' @noRd
cs_group_key <- function(resp, dpar, k) {
  linpred_key(resp, cs_group_dpar(dpar, k))
}

#' The predictor of threshold `k`'s group-level category-specific
#' effects: `parent`'s rows with no column and no offset, so that only
#' its `Z` is left. `cs_of` names the parameter it belongs to.
#'
#' @noRd
cs_group_lp <- function(parent, k, env) {
  lp <- parent
  lp[c("smooths", "gps", "mo", "mi", "me", "cs", "cs_mm")] <-
    rep(list(list()), 7L)
  lp["mo_mm"] <- list(NULL)
  lp["offset"] <- list(NULL)
  lp["alias_null"] <- list(NULL)
  lp["contrasts"] <- list(NULL)
  lp[["dropped_colnames"]] <- character(0)
  lp[["param_colnames"]] <- character(0)
  lp[["n_param_cols"]] <- 0L
  lp[["X"]] <- matrix(0, nrow(parent[["X"]]), 0L)
  lp[["idx"]] <- integer(0)
  lp[["terms"]] <- stats::terms(stats::as.formula("~ 0", env = env))
  lp[["link"]] <- frmtmb_links[["identity"]]
  lp[["cs_of"]] <- parent[["dpar"]]
  lp[["cs_k"]] <- k
  lp[["dpar"]] <- cs_group_dpar(parent[["dpar"]], k)
  lp
}

#' The parameter a linear predictor belongs to: its own, or for a
#' threshold's group-level effects the one whose thresholds they move.
#'
#' @noRd
lp_owner_dpar <- function(lp) lp[["cs_of"]] %||% lp[["dpar"]]

#' The linear predictors of one response's group-level
#' category-specific effects, in threshold order; of parameter `dpar`,
#' or of all.
#'
#' @noRd
cs_group_lps <- function(frame, resp, dpar = NULL) {
  Filter(function(lp) {
    !is.null(lp[["cs_of"]]) && identical(lp[["resp"]], resp) &&
      (is.null(dpar) || identical(lp[["cs_of"]], dpar))
  }, frame[["linpreds"]])
}

#' One response's values `dpv` with its thresholds' group-level effects,
#' the entries the predictors `lps` of one parameter hold, added to that
#' parameter's `n x (K - 1)` offsets (cs_slot()) and dropped. On doubles
#' or on the tape.
#'
#' @noRd
cs_group_add <- function(dpv, lps) {
  if (!length(lps)) return(dpv)
  "c" <- RTMB::ADoverload("c")
  nm <- vapply(unname(lps), `[[`, "", "dpar")
  if (!all(nm %in% names(dpv))) {
    frm_stop("internal: the group-level category-specific effects of `",
             lps[[1L]][["cs_of"]], "` were not evaluated. Please report this",
             call. = FALSE)
  }
  re <- do.call(c, unname(dpv[nm]))
  CS <- if (inherits(re, "advector")) {
    RTMB::matrix(re, length(re) / length(nm), length(nm))
  } else {
    matrix(re, ncol = length(nm))
  }
  slot <- cs_slot(lps[[1L]][["cs_of"]])
  dpv[[slot]] <- if (is.null(dpv[[slot]])) CS else dpv[[slot]] + CS
  dpv[nm] <- NULL
  dpv
}

#' cs_group_add() for every parameter of one response of a fit.
#'
#' @noRd
cs_groups_join <- function(fit, resp, dpv) {
  g <- cs_group_lps(fit$frame, resp)
  for (of in unique(vapply(unname(g), `[[`, "", "cs_of"))) {
    dpv <- cs_group_add(dpv, cs_group_lps(fit$frame, resp, of))
  }
  dpv
}

#' The predictors a response's values are built from: its parameters'
#' names, then those of its thresholds' group-level effects.
#'
#' @noRd
resp_lp_dpars <- function(object, rspec) {
  c(names(rspec$dpars),
    vapply(unname(cs_group_lps(object$frame, rspec$resp_name)), `[[`, "",
           "dpar"))
}

#' Refuse a binomial-type response with no `trials()` term, as brms does.
#'
#' The densities read `trials %||% 1`, so a response without the term
#' used to be fitted as one trial per row. brms refuses it, and a
#' count response of 0 to 10 written without its trials was fitted as a
#' binomial that could not produce most of its own data. A mixture is
#' checked through its components, as brms checks them.
#'
#' @noRd
check_trials_given <- function(resp, av) {
  fam <- resp$family
  fams <- c(fam[["family"]], fam[["component_families"]])
  if (!any(fams %in% trials_families) || !is.null(av[["trials"]])) {
    return(invisible(NULL))
  }
  frm_stop("Specifying 'trials' is required for this model. ",
           paste(intersect(fams, trials_families), collapse = ", "),
           " reads the number of trials from the formula: write ",
           resp$resp_name, " | trials(n) ~ ...",
           if (!all(fams %in% multinomial_families)) {
             ", or use bernoulli() for a response of zeros and ones"
           }, call. = FALSE)
}

#' Say when a response has only two outcomes and `bernoulli()` would do.
#'
#' brms MESSAGES this, with this sentence, for a binomial-type family
#' whose trials are all one and for an ordinal or categorical response
#' with two categories. It is a
#' message and not a warning because the model is still correct; it is
#' only doing more work than it has to, and on an ordinal family it
#' estimates one threshold where bernoulli estimates an intercept.
#'
#' Called from `frm()` alone, which is brms's `brm()` and `standata()`:
#' the internal re-assemblies (influence(), the prior table, the
#' simulator) would otherwise say it once per call. A mixture is read
#' through its components, as brms's `has_trials()` reads it.
#'
#' @noRd
suggest_bernoulli <- function(spec, frame) {
  for (resp in spec$responses) {
    fam <- resp$family
    nm <- resp$resp_name
    fams <- c(fam[["family"]], fam[["component_families"]])
    two <- if (any(fams %in% trials_families)) {
      tr <- frame[["aterm_values"]][[nm]][["trials"]]
      length(tr) > 0L && max(tr) == 1
    } else if (isTRUE(fam[["type"]] %in% c("ordinal", "categorical"))) {
      lv <- frame[["y_levels"]][[nm]]
      K <- fam[["cat_K"]] %||% if (length(lv)) length(lv) else {
        max(frame[["y"]][[nm]], na.rm = TRUE)
      }
      identical(as.numeric(K), 2)
    } else {
      FALSE
    }
    if (isTRUE(two)) {
      frm_message("Only 2 levels detected so that family 'bernoulli' might ",
                  "be a more efficient choice.")
    }
  }
  invisible(NULL)
}

#' Data-dependent bases (poly, ns, scale) must be frozen at fit time: the
#' combined model frame's terms carry predvars for every variable; patch
#' them onto a sub-formula's terms by deparsed-variable match before any
#' newdata evaluation (glmmTMB#402 and the largest bug class in
#' lme4/glmmTMB prediction history).
#'
#' @noRd
patch_predvars <- function(tt, map) {
  if (is.null(map) || !length(map)) return(tt)
  vars <- attr(tt, "variables")
  pv <- vars
  changed <- FALSE
  for (i in seq_along(vars)[-1]) {
    key <- deparse1(vars[[i]])
    if (!is.null(map[[key]])) {
      pv[[i]] <- map[[key]]
      changed <- TRUE
    }
  }
  if (changed) attr(tt, "predvars") <- pv
  tt
}

#' The design columns one `cs()` term contributes, and what a `newdata`
#' row is recoded against.
#'
#' brms hands a `cs()` term to `model.matrix()` like any other
#' population-level term, so a factor or character predictor becomes
#' treatment-contrast dummies with one coefficient per dummy per
#' threshold: `cs(fc)` is the pair `fcb`, `fcc`, `cs(fch)` on a
#' character column is `fchb`, `fchc`, and a factor with numeric-looking
#' levels is `fnum2`, `fnum3`. frmtmb
#' called `as.numeric()` on the value instead, so a factor model was
#' fitted on the INTEGER CODES and a character column died in the
#' optimizer.
#'
#' The returned `terms` object carries `predvars`, so a data-dependent
#' basis inside `cs()` (`poly()`, `scale()`, `ns()`) is frozen at the
#' fit as it is for the ordinary design; `xlevels` and `contrasts` are
#' the FIT's, which is what a `newdata` factor is recoded against
#' rather than against its own levels.
#'
#' @noRd
cs_term_design <- function(cexpr, mf, env) {
  tt <- stats::terms(stats::as.formula(call("~", cexpr), env = env))
  mfc <- stats::model.frame(tt, mf, na.action = stats::na.pass)
  tt <- attr(mfc, "terms")
  X <- stats::model.matrix(tt, mfc)
  contr <- attr(X, "contrasts")
  X <- X[, setdiff(colnames(X), "(Intercept)"), drop = FALSE]
  if (!ncol(X)) {
    frm_stop("cs(", deparse1(cexpr), ") contributes no design column",
             call. = FALSE)
  }
  list(X = X, terms = tt, xlevels = stats::.getXlevels(tt, mfc),
       contrasts = contr, colnames = colnames(X),
       label = deparse1(cexpr))
}

#' The same columns on `newdata`, through the fit's terms, levels and
#' contrasts. A column set that does not match the fit's is a refusal
#' rather than a silent recoding.
#'
#' @noRd
cs_term_newdata <- function(spec, newdata) {
  tt <- spec[["terms"]]
  newdata <- check_newdata_frame(tt, newdata, spec[["xlevels"]])
  mfc <- stats::model.frame(tt, newdata, na.action = stats::na.pass,
                            xlev = spec[["xlevels"]])
  X <- stats::model.matrix(tt, mfc, contrasts.arg = spec[["contrasts"]])
  X <- X[, setdiff(colnames(X), "(Intercept)"), drop = FALSE]
  if (!identical(colnames(X), spec[["colnames"]])) {
    frm_stop("cs(", spec[["label"]], "): newdata gives the design ",
             "column(s) ", paste(colnames(X), collapse = ", "),
             " where the fit has ",
             paste(spec[["colnames"]], collapse = ", "), call. = FALSE)
  }
  X
}

#' The population-level columns a refused `cs()` column is aliased with,
#' named rather than left to the reader. They come from the least-squares
#' weights of the cs column on `cbind(1, X)`, which is exact here because
#' the column IS in that span, so a weight below a thousandth of the
#' largest one is rounding.
#'
#' @noRd
cs_alias_cols <- function(M, z, xnames) {
  if (!length(xnames)) return(character(0))
  co <- tryCatch(stats::setNames(qr.coef(qr(M), z)[-1L], xnames),
                 error = function(e) NULL)
  if (is.null(co) || all(is.na(co))) return(character(0))
  co[is.na(co)] <- 0
  names(co)[abs(co) > 1e-3 * max(abs(co))]
}

#' The same names as a phrase, capped so a wide design does not produce a
#' paragraph.
#'
#' @noRd
cs_alias_phrase <- function(alias, cap = 6L) {
  if (!length(alias)) return("the design as a whole")
  paste0(paste0("'", utils::head(alias, cap), "'", collapse = ", "),
         if (length(alias) > cap) ", ..." else "")
}

#' The edit that actually works, which depends on what the formula holds.
#' Advising "write `x + cs(x)` as `cs(x)`" on `poly(x, 2) + cs(x)` sends
#' the reader to delete a term that is not there and loses the quadratic;
#' the edit that works is `I(x^2) + cs(x)`, which reaches the identical
#' maximum with one parameter fewer (-317.979080807 either way).
#' A SMOOTH has no such spelling,
#' because it is the smooth's own unpenalized linear column
#' (`s(x).fx1`) that is aliased, so there one of the two terms has to go.
#' Each worked example stays in ITS OWN branch: the polynomial rewrite
#' pasted into the general case advertised a `poly()` that
#' `x + z + cs(I(x + z))` does not contain.
#'
#' @noRd
cs_alias_advice <- function(term, xnames, alias) {
  if (term %in% (xnames %||% character(0))) {
    return(paste0("Write '", term, " + cs(", term, ")' as 'cs(", term,
                  ")' alone, which fits the same set of distributions, ",
                  "or drop the cs()."))
  }
  if (any(grepl("\\.fx[0-9]+$", alias))) {
    return(paste0("That column is a SMOOTH's unpenalized linear part, ",
                  "and no spelling of the formula keeps both it and the ",
                  "cs() term, so drop one of the two."))
  }
  if (any(grepl("^poly\\(", alias))) {
    return(paste0("That column is a POLYNOMIAL basis's linear part. Drop ",
                  "the cs(), or respell the basis without it: ",
                  "'I(x^2) + cs(x)' in place of 'poly(x, 2) + cs(x)' ",
                  "reaches the same maximum with one parameter fewer."))
  }
  paste0("No population-level term spells '", term, "' on its own, so ",
         "there is nothing to delete by that name: drop either the cs() ",
         "term or the population-level term(s) carrying the column(s) ",
         "named above.")
}

#' The code-indicator basis of one `mo()` term, the space every simplex
#' the objective could choose puts that term's column in.
#'
#' `mo()` contributes `b * D * cumsum(zeta)[codes + 1]`. Over the simplex
#' those vectors span the functions of `codes` that vanish at code 0,
#' which is exactly the treatment-dummy basis of the codes, times the
#' interaction multiplier when the term carries one (`mo(x):z`). `NULL`
#' when the term has no usable codes.
#'
#' @noRd
mo_indicator_basis <- function(mi) {
  codes <- mi[["codes"]]
  D <- mi[["D"]]
  if (!length(codes) || !length(D) || D < 1L) return(NULL)
  B <- outer(as.integer(codes), seq_len(D), "==") * 1
  mult <- mi[["mult"]]
  if (!is.null(mult)) B <- B * as.numeric(mult)
  colnames(B) <- paste0(mi[["label"]], ".", seq_len(D))
  B
}

#' Refuse a `cs()` model whose category-specific columns the data cannot
#' separate from the rest of the predictor.
#'
#' `cs()` gives a column one coefficient per threshold and the
#' thresholds are already one intercept per threshold, so a cs column
#' inside the span of the population-level design plus the constant adds
#' nothing: in `y ~ x + cs(x)` the substitution `b -> b + t`,
#' `bcs[k] -> bcs[k] - t` leaves every row's density unchanged, and the
#' same holds for a factor written on both sides. brms 2.23.0 builds
#' both blocks and samples the ridge;
#' frmtmb refuses, because maximum likelihood has no prior
#' to hold the ridge and what it reported was an estimate with a
#' standard error of 2.7e5.
#'
#' The test is on RANKS, not column counts, because the stored `X`
#' carries zero placeholder columns for `mo()`, `mi()` and `me()` terms
#' that the objective fills later. That is also why the rank test ALONE
#' is blind to those terms, and why `mo()` gets the separate test below.
#' `mi()` and `me()` do not: their columns are observed-or-latent values
#' rather than a function of a data column, so there is no basis to test
#' them against at frame time. `?frm` says so.
#'
#' The rank is `qr()`'s, at its default `tol = 1e-7` on columns scaled to
#' unit norm, so the boundary is a condition number near 1e7: measured, a
#' `cs()` column correlated with a population-level one at `eps = 1e-6`
#' (condition number 2.2e6) fits and `eps = 1e-7` (2.3e7) is refused.
#'
#' @noRd
check_cs_identified <- function(X, cs_info, lp_key, mo_info = list()) {
  if (length(cs_info) < 1L) return(invisible(NULL))
  Z <- matrix(unlist(lapply(cs_info, `[[`, "vals"), use.names = FALSE),
              nrow = length(cs_info[[1L]][["vals"]]))
  Xm <- if (is.null(X) || !ncol(X)) NULL else as.matrix(X)
  M <- if (is.null(Xm)) matrix(1, nrow(Z), 1L) else cbind(1, Xm)
  scal <- function(A) {
    s <- sqrt(colSums(A^2))
    s[!(s > 0)] <- 1                 # a zero column keeps its zeros
    sweep(A, 2L, s, "/")
  }
  rnk <- function(A) qr(scal(A))$rank
  base <- rnk(M)
  for (j in seq_len(ncol(Z))) {
    if (rnk(cbind(M, Z[, seq_len(j), drop = FALSE])) >= base + j) next
    col <- sub("^cs", "", cs_info[[j]][["label"]])
    term <- deparse1(cs_info[[j]][["expr"]] %||% str2lang(col))
    # the column names the culprit, the TERM names what to edit: a
    # factor's dummy is not something the formula mentions
    which_col <- if (identical(col, term)) "the column " else {
      paste0("its column '", col, "' ")
    }
    alone <- rnk(cbind(M, Z[, j, drop = FALSE])) < base + 1L
    frm_stop(
      "cs(", term, ") is not identified in '", lp_key, "': ", which_col,
      if (alone && diff(range(Z[, j])) == 0) {
        paste0("is constant over the rows, and an ordinal family ",
               "already has one threshold per category boundary, so ",
               "nothing separates a category-specific coefficient from ",
               "its threshold. Drop the term.")
      } else if (alone) {
        alias <- cs_alias_cols(M, Z[, j], colnames(Xm))
        paste0("is already spanned by the population-level part of the ",
               "predictor (", cs_alias_phrase(alias),
               "), so adding a constant to that coefficient and ",
               "subtracting the same constant from every threshold's ",
               "coefficient leaves the likelihood unchanged. ",
               cs_alias_advice(term, colnames(Xm), alias),
               " brms 2.24.0 builds both blocks and samples the ridge; ",
               "maximum likelihood has no prior to hold it.")
      } else {
        paste0("is a linear combination of the other cs() columns and ",
               "the population-level design, so its coefficients are ",
               "not separately estimable. Drop the redundant term.")
      },
      call. = FALSE)
  }
  # mo() terms. The stored column is a zero placeholder, so the rank
  # loop above cannot see it, but what the objective puts there is
  # D * cumsum(zeta)[codes + 1] for a simplex zeta, and every such vector
  # lies in the span of the code INDICATORS. When the cs() columns plus
  # the rest of the predictor already span that indicator space, no
  # simplex escapes: shifting the mo() coefficient is absorbed exactly.
  # Measured on `yo ~ mo(m) + cs(m)`, m an ordered factor with 4 levels:
  # 3 extra parameters bought 6.4e-09 of log likelihood and every one of
  # 9 standard errors came back NaN.
  # The second condition keeps the refusal ABOUT cs(): a mo()
  # term that the population-level design alone already absorbs is a
  # different and PRE-EXISTING problem, which nothing reports today -
  # `yo ~ mo(m) + m` fits with a negative covariance eigenvalue (-6441)
  # and 6 of 6 non-finite standard errors, in silence. It is not
  # refused here: that would be a change about mo()
  # rather than about cs().
  bz <- rnk(cbind(M, Z))
  for (mi in mo_info) {
    Dm <- mo_indicator_basis(mi)
    if (is.null(Dm)) next
    if (rnk(cbind(M, Z, Dm)) > bz) next
    if (rnk(cbind(M, Dm)) <= base) next
    mnm <- deparse1(mi[["expr"]])
    frm_stop(
      "mo(", mnm, ") and the cs() term(s) of '",
      lp_key, "' are not identified together: cs() already gives every ",
      "value of '", mnm, "' its own coefficient at ",
      "each category boundary, so the monotonic term adds no direction ",
      "the cs() coefficients cannot absorb, whatever its simplex. Keep ",
      "one of the two: mo() alone when the effect is monotone and the ",
      "same at every boundary, cs() alone when it is not. An INTERACTION ",
      "of the two survives, because it is not a function of '", mnm,
      "' alone: write 'z + mo(", mnm, "):z + cs(", mnm, ")' rather than ",
      "'mo(", mnm, ") * z + cs(", mnm, ")', whose main effect is the part ",
      "that is refused.", call. = FALSE)
  }
  invisible(NULL)
}

#' sparse.model.matrix names the columns of matrix-valued terms (poly,
#' ns, scale) by bare index instead of the term-prefixed dense names.
#' Names are load-bearing (frozen param_colnames, coefficient labels), so
#' take them from a one-row dense header over the same frame.
#'
#' This is the sparse counterpart of `stats::model.matrix()` used by
#' `assemble_frame()` when `sparse_x = TRUE`. It takes the terms of one
#' linear predictor, the combined model frame, and the contrasts, and
#' returns a sparse design matrix whose column names match the dense
#' path exactly. It errors if the two paths disagree on the column
#' count, because every later stage indexes coefficients by those names.
#'
#' @noRd
sparse_mm <- function(tt, mf, contrasts.arg = NULL) {
  X <- Matrix::sparse.model.matrix(tt, mf, contrasts.arg = contrasts.arg)
  # keeping the frame's terms attribute on the one-row slice routes
  # model.matrix through deparse-name column matching, never
  # re-evaluating data-dependent bases (poly, scale) on a single row
  mf1 <- mf[1L, , drop = FALSE]
  attr(mf1, "terms") <- attr(mf, "terms")
  hdr <- stats::model.matrix(tt, mf1, contrasts.arg = contrasts.arg)
  if (ncol(hdr) != ncol(X)) {
    frm_stop("Internal error: sparse and dense fixed-effect designs disagree ",
             "on columns; refit without frmtmb_control(sparse_x = TRUE)",
             call. = FALSE)
  }
  colnames(X) <- colnames(hdr)
  X
}

#' Cheap rank screen for a sparse design: |diag(R)| of the sparse QR
#' collapses on aliased columns. The threshold is 1e6 times looser than
#' the dense test's `design_alias_tol`, so anything the dense path would
#' drop gets flagged; a flagged design is re-checked densely, which
#' decides the exact drop set (identical to the dense path by
#' construction).
#'
#' @noRd
sparse_maybe_deficient <- function(X) {
  d <- tryCatch(
    abs(Matrix::diag(Matrix::qrR(Matrix::qr(X), backPermute = FALSE))),
    error = function(e) NULL
  )
  is.null(d) || !all(is.finite(d)) || min(d) <= 0 ||
    min(d) < 1e-5 * max(d)
}

#' The tolerance of every rank test on a fixed design: the frame's drop
#' of aliased columns, se_design_null(), design_whitener() and
#' lp_design_kappa(). A column is aliased when the QR leaves less than
#' this fraction of its norm, as in glm.fit().
#'
#' lm() and lme4 use 1e-7, which also drops a column that is far from
#' zero against its spread: `x + 1e7` with sd 1 leaves 1e-7 of its norm
#' once the intercept is taken out, so the frame dropped the slope, an
#' identified one, and fitted `y ~ 1` with a message: on 72 of 80 data
#' sets at offsets of 1e7 and 1e8 (poisson, bernoulli, gaussian and
#' Gamma, with and without `(1 | g)`), 0.43 to 50 log-likelihood units
#' below the model asked for. brms drops no
#' column. An exact alias leaves rounding, near 1e-16 of the norm, and
#' is dropped at either tolerance.
#'
#' @noRd
design_alias_tol <- 1e-11

#' The QR of a fixed design with its columns scaled to unit root mean
#' square, at `design_alias_tol`: the rank test of the frame's drop and
#' of se_design_null(), the one design_whitener() runs on its rows.
#'
#' On the unscaled design the two tests disagreed. On `poly(x, 5, raw =
#' TRUE)` with x on [1000, 1010] the unscaled QR kept 6 columns where
#' the scaled one found 5 (condition numbers 3e14 to 3.5e16), so the
#' frame kept a column that design_whitener() then refused, no basis
#' engaged, and every standard error but one was NaN on 12 of 12 fits of
#' degree 5 to 8. Scaling
#' changes nothing for an exact alias, and keeps `x + 1e8` with sd 1,
#' whose scaled column leaves 1e-8 of its norm.
#'
#' @noRd
design_rank_qr <- function(X) {
  X <- as.matrix(X)
  s <- sqrt(colSums(X^2) / max(1L, nrow(X)))
  s[!is.finite(s) | !(s > 0)] <- 1
  base::qr(X / rep(s, each = nrow(X)), tol = design_alias_tol)
}

#' The largest condition number, at unit root mean square columns, of a
#' fixed design the frame keeps whole (design_kappa_keep()).
#'
#' A rank test alone kept designs no fit could use. `poly(x, k, raw =
#' TRUE)` with x on [1000, 1010], degree 5 to 8, seeds 501 to 503: at
#' any tolerance of the scaled test from 1e-11 to 1e-9, 8 of 12 fits
#' kept designs with condition numbers of 4.7e13 to 2.8e16 and stopped at
#' "false convergence (8)" with every standard error NaN; the designs
#' kept at 4.6e8 to 3.7e11 reached glm()'s maximum on the same columns
#' to 1.6e-5 with finite standard errors. A shifted
#' column `x + m` with sd 1 has a condition number near 2 m, and fitted
#' the centered model at 1e8 and 1e9 (the same script). At 1e10, eps
#' times the bound is 2e-6, and the bound leaves a factor of 10 to
#' design_whitener()'s rank test at 1e-11, so a design the frame keeps
#' gets its basis.
#'
#' @noRd
design_kappa_max <- 1e10

#' A fixed design with every column but the intercept centered, as
#' opt_center() centers it (the design itself where no column is the
#' intercept and the columns do not span the constant; where they span
#' it, as `0 + f` does, every column outside that span is centered). A
#' column whose centered root mean square is at most
#' `design_alias_tol` of its own is constant to rounding, and is set to
#' exactly zero: centering leaves a constant column's rounding, which
#' the scaled QR would otherwise blow up to a full column.
#'
#' @noRd
design_center <- function(X) {
  ic <- match("(Intercept)", colnames(X))
  stay <- rep(FALSE, ncol(X))
  if (is.na(ic)) {
    # no intercept column, but columns that span the constant (`0 + f`):
    # a multiple of the constant taken from a column outside that span
    # leaves the column space as it was, and a column far from zero is as
    # collinear with the constant there as beside an intercept
    one <- rep(1, nrow(X))
    q <- qr(X, tol = design_alias_tol)
    if (!(sqrt(sum(qr.resid(q, one)^2)) <= 1e-8 * sqrt(nrow(X)))) return(X)
    g <- qr.coef(q, one)
    stay <- !is.na(g) & abs(g) > 1e-8
  } else {
    stay[ic] <- TRUE
  }
  m <- colMeans(X)
  m[stay] <- 0
  Xc <- X - rep(m, each = nrow(X))
  raw <- sqrt(colSums(X^2))
  cen <- sqrt(colSums(Xc^2))
  flat <- !stay & !(cen > design_alias_tol * raw)
  Xc[, flat] <- 0
  Xc
}

#' The columns of a fixed design that the frame keeps, and why the rest
#' go. Aliased (attribute `aliased`): the columns the rank test drops on
#' the centered design (design_center(), design_rank_qr()), which an
#' exact alias, a constant column among them, fails after centering as
#' before. Capped (attribute `capped`): of the rest, in their order, each
#' column that would leave a design the optimizer's basis cannot fit,
#' because its centered condition number at unit scale is above
#' `design_kappa_max` or because the design itself, uncentered, is rank
#' deficient at `design_alias_tol` at unit scale, where
#' design_whitener() refuses it. The earlier of two such columns is kept,
#' as lm() keeps the earlier of two aliased columns.
#'
#' The rank test is centered because a column's distance from zero does
#' not make it aliased. Uncentered it dropped `w1:w2` of `y ~ w1 * w2`
#' and `I(w1^2)` of `y ~ w1 + I(w1^2)` at an offset of 1e6 (and at 1e5
#' under the first spelling of the bound), 32 to 47 log-likelihood units
#' below the model asked for, with a message that called the design rank
#' deficient where the data identify both columns.
#' A raw polynomial on [1000, 1010] is ill-conditioned
#' centered too, and is still capped.
#'
#' @noRd
design_kappa_keep <- function(X) {
  cn <- colnames(X)
  Xc <- design_center(X)
  q <- design_rank_qr(Xc)
  kept <- sort(q$pivot[seq_len(q$rank)])
  aliased <- cn[setdiff(seq_along(cn), kept)]
  out <- function(keep) {
    structure(cn[keep], aliased = aliased,
              capped = cn[setdiff(kept, keep)])
  }
  if (length(kept) < 2L) return(out(kept))
  fits <- function(cols) {
    if (design_rank_qr(X[, cols, drop = FALSE])$rank < length(cols)) {
      return(FALSE)
    }
    qc <- design_rank_qr(Xc[, cols, drop = FALSE])
    qc$rank == length(cols) &&
      1 / base::rcond(qr.R(qc), triangular = TRUE) <= design_kappa_max
  }
  if (fits(kept)) return(out(kept))
  keep <- kept[1L]
  for (j in kept[-1L]) {
    if (fits(c(keep, j))) keep <- c(keep, j)
  }
  out(keep)
}

#' The warning of a fixed design whose columns the frame dropped although
#' the data identify them (design_kappa_keep(), `capped`): the fitted
#' model is not the one written. Class `frmtmb_design_capped`.
#'
#' @noRd
design_cap_warn <- function(lp_key, capped) {
  frm_warning(
    "The fixed design of '", lp_key, "' identifies column(s) ",
    paste(capped, collapse = ", "), ", but they are dropped: at unit ",
    "scale its condition number is above ", format(design_kappa_max),
    " even with its columns centered, or its columns are dependent to ",
    format(design_alias_tol), " without centering, and the optimizer ",
    "cannot fit such a design. The model fitted is not the one written. ",
    "Rescale or center the variables, or use poly() for powers, to keep ",
    "them",
    call. = FALSE, class = "frmtmb_design_capped")
}

#' `k` directions along which a fixed design with full rank but too
#' large a condition number is nearly flat, for the estimability test of
#' prediction: the right singular vectors of its smallest singular values
#' at unit root mean square columns, mapped back to the columns' own
#' units and normalized.
#'
#' @noRd
design_near_null <- function(X, k) {
  s <- sqrt(colSums(X^2) / max(1L, nrow(X)))
  s[!is.finite(s) | !(s > 0)] <- 1
  v <- svd(X / rep(s, each = nrow(X)), nu = 0L)$v
  N <- v[, ncol(v) - seq_len(k) + 1L, drop = FALSE] / s
  N / rep(sqrt(colSums(N^2)), each = nrow(N))
}

#' A random-effect bar whose left-hand side has no intercept, with one
#' added, or `NULL` when it has one already. `cmc = FALSE` builds the
#' term's design this way and then drops the intercept column, which
#' leaves a factor's treatment contrasts (brms:::validate_terms()).
#'
#' @noRd
bar_with_intercept <- function(bar) {
  tl <- stats::terms(stats::as.formula(call("~", bar[[2L]])))
  if (attr(tl, "intercept") != 0L) return(NULL)
  labs <- attr(tl, "term.labels")
  bar[[2L]] <- str2lang(paste(c("1", labs), collapse = " + "))
  bar
}

#' Whether `cmc = FALSE` changes the columns of a random-effect bar's
#' left-hand side on this model frame: only a factor main effect
#' without an intercept is coded differently, and numeric slopes or an
#' `f:x` without `f` keep their columns. `TRUE` when the columns cannot
#' be built here, so the caller keeps its rewrite and its checks.
#'
#' @noRd
cmc_changes_columns <- function(bar, mf, env) {
  cc <- cmc_bar_columns(bar, mf, env)
  is.null(cc) || !identical(cc$cell, cc$contrast)
}

#' The columns of a random-effect bar's left-hand side under cell-mean
#' coding (`cell`, the default) and under `cmc = FALSE` (`contrast`), or
#' `NULL` when they cannot be built on this model frame. The refusal
#' quotes both, because what `cmc = FALSE` does depends on the factor's
#' contrasts: treatment contrasts leave a level out, and an ordered
#' factor's polynomial contrasts leave no level out but are not levels.
#'
#' @noRd
cmc_bar_columns <- function(bar, mf, env) {
  cols <- function(icpt) {
    tt <- stats::terms(stats::as.formula(call("~", bar[[2L]]), env = env))
    if (icpt) attr(tt, "intercept") <- 1L
    fr <- stats::model.frame(tt, mf, na.action = stats::na.pass)
    setdiff(colnames(stats::model.matrix(tt, fr)),
            if (icpt) "(Intercept)")
  }
  tryCatch(list(cell = cols(FALSE), contrast = cols(TRUE)),
           error = function(e) NULL)
}

#' A column list for a message, cut after `max` names.
#'
#' @noRd
cmc_col_list <- function(x, max = 6L) {
  if (length(x) > max) x <- c(x[seq_len(max)], "...")
  paste(x, collapse = ", ")
}

# Operators that reformulas expands structurally inside a grouping
# expression; everything else on the right of a bar is an ordinary call
# whose value has to exist as a single model-frame column.
grp_structural_ops <- c(":", "/", "*", "+", "%in%")

#' A grouping factor written as a call - `(1 | factor(x))`,
#' `(1 | interaction(a, b))` - is one variable of the combined model frame,
#' stored under its deparsed name. reformulas instead re-evaluates the
#' expression inside the frame, where the call's own arguments (x, a, b)
#' are not columns, and dies with an error raised several frames down.
#' Point the bar at the existing column by name instead; the original bar
#' is what the fit keeps, so prediction still evaluates the expression
#' against newdata. `[lme4#464, #156]`
#'
#' @noRd
resolve_group_calls <- function(bars, fr, env) {
  acc <- new.env(parent = emptyenv())
  acc$fr <- fr
  sub_call <- function(e) {
    if (!is.call(e)) return(e)
    if (as.character(e[[1L]])[1L] %in% grp_structural_ops) {
      for (i in seq_along(e)[-1]) e[[i]] <- sub_call(e[[i]])
      return(e)
    }
    key <- deparse1(e)
    if (!key %in% names(acc$fr)) {
      # defensive: a call nested inside ':' need not be a frame variable
      acc$fr[[key]] <- eval(e, acc$fr, env)
    }
    as.name(key)
  }
  bars <- lapply(bars, function(b) {
    b[[3L]] <- sub_call(b[[3L]])
    b
  })
  list(bars = bars, fr = acc$fr)
}

#' The pooled level set of a multi-membership term.
#'
#' brms pools the members into ONE grouping factor
#' (`frame_re()`: `unique(ulapply(groups, extract_levels))`), so the
#' levels are each member variable's own levels concatenated in the
#' order the variables were written, deduplicated. A factor contributes
#' `levels()`, anything else the sorted unique values, and a level
#' present in only one member still gets a coefficient.
#'
#' @noRd
mm_pooled_levels <- function(gvals) {
  unique(unlist(lapply(gvals, function(v) {
    if (is.factor(v)) levels(v) else levels(factor(v))
  }), use.names = FALSE))
}

#' Read the member columns of one multi-membership term out of a data
#' frame (the combined model frame at fit time, `newdata` at prediction
#' time).
#'
#' @noRd
mm_member_values <- function(mmspec, data, env) {
  lapply(mmspec$groups, function(g) {
    v <- data[[deparse1(g)]]
    if (is.null(v)) v <- eval(g, data, env)
    if (is.null(v)) {
      frm_stop("mm(): membership variable '", deparse1(g),
               "' is not in the data", call. = FALSE)
    }
    v
  })
}

#' Membership indices and row weights.
#'
#' Returns an `n x J` integer matrix of level indices (`NA` for a level
#' outside `levels`) and an `n x J` weight matrix. The default weights
#' are `1/J` on every row and are NOT rescaled, which is what brms's
#' `data_gr_local()` does: `scale =` only ever touches a supplied
#' weight matrix.
#'
#' @noRd
mm_index_weights <- function(mmspec, data, env, levels) {
  gvals <- mm_member_values(mmspec, data, env)
  n <- length(gvals[[1L]])
  ng <- length(gvals)
  J <- matrix(NA_integer_, n, ng)
  for (k in seq_len(ng)) {
    J[, k] <- match(as.character(gvals[[k]]), levels)
  }
  if (is.null(mmspec$weights_expr)) {
    W <- matrix(1 / ng, n, ng)
  } else {
    W <- eval(mmspec$weights_expr, data, env)
    W <- as.matrix(W)
    if (!identical(dim(W), c(n, ng))) {
      frm_stop("mm(weights = ", deparse1(mmspec$weights_expr),
               "): expected a matrix with one row per observation and one ",
               "column per membership variable (", n, " x ", ng, "), got ",
               nrow(W), " x ", ncol(W),
               ". Build it with cbind(w1, w2)", call. = FALSE)
    }
    storage.mode(W) <- "double"
    if (any(!is.finite(W))) {
      frm_stop("mm(weights = ", deparse1(mmspec$weights_expr),
               "): the weights must all be finite", call. = FALSE)
    }
    if (isTRUE(mmspec$scale)) {
      if (any(W < 0)) {
        frm_stop("mm(scale = TRUE) cannot scale negative weights; pass ",
                 "scale = FALSE to use them as they are", call. = FALSE)
      }
      rs <- rowSums(W)
      if (any(rs == 0)) {
        frm_stop("mm(scale = TRUE): row(s) of the weight matrix sum to ",
                 "zero, so the scaled weights are undefined (first at row ",
                 which(rs == 0)[1L], ")", call. = FALSE)
      }
      W <- W / rs
    }
  }
  list(J = J, W = W, n = n, n_members = ng)
}

#' The contrasts `model.matrix()` codes the factors of a group-level
#' term's left side with on `data`, which is what `mkReTrms()` reads: a
#' factor's own `contrasts` attribute, else the session's
#' `options("contrasts")` at the fit. A prediction passes them back as
#' `contrasts.arg`, as the population-level design reads its stored
#' `contrasts`. Each is named as the prediction's model frame names its
#' column, by the deparsed variable (`factor(cyl)`). `NULL` when the term
#' has no factor.
#'
#' @noRd
re_term_contrasts <- function(lhs, data, env) {
  tt <- stats::terms(stats::as.formula(call("~", lhs), env = env))
  # each variable as the frame holds it, else evaluated on the frame:
  # `data` can be a model frame that holds `factor(cyl)` and no `cyl`,
  # where model.frame() of the left side failed and the term kept no
  # contrasts
  cols <- list()
  for (v in as.list(attr(tt, "variables"))[-1L]) {
    nm <- deparse1(v)
    x <- data[[nm]]
    if (is.null(x)) {
      x <- tryCatch(eval(v, as.data.frame(data), env),
                    error = function(e) NULL)
    }
    if (is.factor(x) || is.character(x) || is.logical(x)) cols[[nm]] <- x
  }
  if (!length(cols)) return(NULL)
  funs <- as.character(getOption("contrasts"))
  lapply(cols, function(x) {
    attr(x, "contrasts") %||% funs[[1L + is.ordered(x)]]
  })
}

#' The stored contrasts of `contr` that `model.matrix()` can apply to the
#' model frame `mf`: its factor columns. A name `mf` lacks would only
#' warn, and a column that is not a factor there has no contrasts.
#'
#' @noRd
re_contrasts_for <- function(contr, mf) {
  if (is.null(contr)) return(NULL)
  ok <- vapply(names(contr), function(v) {
    x <- mf[[v]]
    !is.null(x) && (is.factor(x) || is.character(x) || is.logical(x))
  }, NA)
  if (!any(ok)) return(NULL)
  contr[ok]
}

#' Per-member design matrices of one multi-membership term.
#'
#' Every member shares the ordinary columns of the bar's left side, and
#' each `mmc()` term contributes ONE column whose values are member
#' specific: member `k` uses `mmc()`'s `k`-th argument. So the returned
#' list holds `J` matrices of identical column count and names, one per
#' member, which is the same encoding brms writes into `Z_..._k`.
#'
#' @noRd
mm_member_designs <- function(mmspec, data, env, n_members,
                              predvar_map = NULL, xlev = NULL,
                              use_model_frame = FALSE) {
  tt <- stats::terms(stats::as.formula(call("~", mmspec$lhs), env = env))
  tt <- patch_predvars(tt, predvar_map)
  # cmc = FALSE: treatment contrasts without the intercept column, as
  # for any other group-level term (brms:::validate_terms())
  cmc_drop <- isFALSE(mmspec[["cmc"]]) && attr(tt, "intercept") == 0L
  if (cmc_drop) attr(tt, "intercept") <- 1L
  Xp <- if (use_model_frame) {
    data <- check_newdata_frame(tt, data, xlev)
    mf2 <- stats::model.frame(tt, data, na.action = stats::na.pass,
                              xlev = xlev)
    stats::model.matrix(tt, mf2, contrasts.arg = re_contrasts_for(
      mmspec[["contrasts"]], mf2))
  } else {
    stats::model.matrix(tt, data)
  }
  if (cmc_drop) Xp <- Xp[, colnames(Xp) != "(Intercept)", drop = FALSE]
  n <- nrow(Xp)
  mmc_vals <- lapply(mmspec$mmc, function(mc) {
    cols <- lapply(mc$exprs, function(ex) {
      v <- data[[deparse1(ex)]]
      if (is.null(v)) v <- eval(ex, data, env)
      if (is.factor(v) || is.character(v)) {
        frm_stop("mmc() requires numeric variables; '", deparse1(ex),
                 "' is a ", if (is.factor(v)) "factor" else "character",
                 " column", call. = FALSE)
      }
      as.numeric(v)
    })
    matrix(unlist(cols, use.names = FALSE), nrow = n)
  })
  cnms <- c(colnames(Xp),
            vapply(mmspec$mmc, `[[`, "", "label"))
  if (!length(cnms)) {
    frm_stop("A multi-membership term needs at least one coefficient: ",
             deparse1(mmspec$lhs), " | ", mmspec$label,
             " has an empty design", call. = FALSE)
  }
  designs <- lapply(seq_len(n_members), function(k) {
    out <- Xp
    for (m in seq_along(mmc_vals)) {
      out <- cbind(out, mmc_vals[[m]][, k])
    }
    colnames(out) <- cnms
    out
  })
  list(designs = designs, cnms = cnms)
}

#' Build the local Z of one multi-membership component: `n` rows by
#' `dim * n_levels` columns, level-major within a level exactly as the
#' single-membership blocks are, so phase 3 places it with no special
#' case. Row `i` puts `w_ik * x_ik` on member `k`'s level block, summed
#' over members, which is why a degenerate `mm(g, g)` reproduces
#' `(1 | g)` bit for bit.
#'
#' @noRd
mm_local_Z <- function(J, W, designs, n_levels) {
  n <- nrow(J)
  D <- ncol(designs[[1L]])
  ii <- integer(0); jj <- integer(0); xx <- numeric(0)
  for (k in seq_len(ncol(J))) {
    jk <- J[, k]
    for (cc in seq_len(D)) {
      val <- W[, k] * designs[[k]][, cc]
      keep <- which(!is.na(jk) & val != 0)
      if (!length(keep)) next
      ii <- c(ii, keep)
      jj <- c(jj, (jk[keep] - 1L) * D + cc)
      xx <- c(xx, val[keep])
    }
  }
  # duplicated (i, j) pairs are SUMMED by sparseMatrix(), which is what
  # makes a row that names the same level twice add its two weights
  Matrix::sparseMatrix(i = ii, j = jj, x = xx,
                       dims = c(n, D * n_levels))
}

# Internal censoring codes, shared with brms: -1 left, 0 observed,
# 1 right, 2 interval. The names are the accepted spellings.
cens_code_map <- c(none = 0, left = -1, right = 1, interval = 2)

#' brms lets cens() carry spelled-out codes as well as numbers, and a
#' plain as.numeric() would turn those into NAs with only a coercion
#' warning, so decode before the numeric conversion the other addition
#' terms use. Prefix matching mirrors brms prepare_cens(); unlike brms
#' it is case-insensitive, because "Right" reads as a typo, not garbage.
#'
#' @noRd
decode_cens <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  if (!is.character(v)) return(as.numeric(v))
  key <- tolower(trimws(v))
  # the numeric codes the error message advertises can arrive as
  # strings (a character column, or a factor built from one); prefix
  # matching would reject every one of them, so read those directly.
  # Out-of-range numbers fall through to the -1/0/1/2 check, which
  # names the offending value
  num <- suppressWarnings(as.numeric(key))
  idx <- vapply(key, function(k) {
    hit <- if (nzchar(k)) which(startsWith(names(cens_code_map), k)) else
      integer(0)
    if (length(hit) == 1L) hit else NA_integer_
  }, integer(1L), USE.NAMES = FALSE)
  bad <- unique(v[is.na(idx) & is.na(num)])
  if (length(bad)) {
    frm_stop("cens() cannot decode: ",
             paste0("\"", bad, "\"", collapse = ", "),
             "; use \"none\", \"left\", \"right\", or \"interval\" ",
             "(any unambiguous prefix), or the codes 0, -1, 1, 2",
             call. = FALSE)
  }
  out <- unname(cens_code_map[idx])
  ifelse(is.na(num), out, num)
}

#' Normalize and check the `data2` argument of [frm()].
#'
#' `data2` must be a named list; anything else is a user mistake that
#' would otherwise surface far away, inside one of the structural
#' lookups. Takes the user's value and returns a named list, with `NULL`
#' becoming an empty one. Errors on any other shape.
#'
#' @noRd
validate_data2 <- function(data2) {
  if (is.null(data2)) return(list())
  nms <- names(data2)
  if (!is.list(data2) || (length(data2) && is.null(nms)) ||
      any(!nzchar(nms))) {
    frm_stop("data2 must be a named list, e.g. data2 = list(W = W)",
             call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    frm_stop("data2 has duplicate names: ",
             paste(unique(nms[duplicated(nms)]), collapse = ", "),
             call. = FALSE)
  }
  data2
}

#' Resolve a structural object named by a special term.
#'
#' Takes the unevaluated argument of a term such as `car(M)`,
#' `gr(cov =)` or `spde(fem)`, together with `data2`, `data` and the
#' formula environment, and returns the object it names.
#'
#' Structural objects (adjacency matrices, precisions, covariance
#' matrices, FEM triples) resolve from `data2` before anything else, so
#' a fit that names them there is self-contained: `saveRDS()` carries
#' them on the fit and a later refit never reaches back into the calling
#' environment that built them, which by then may be gone.
#'
#' brms accepts a bare name in `data2` and nothing more. This keeps that
#' rule and adds one: a compound expression is evaluated with `data2` in
#' front of the data mask, so `car(solve(P))` finds `P` in `data2` too.
#' The historical data-then-formula-env evaluation stays as the
#' fallback, so models written before `data2` existed keep working.
#'
#' @noRd
lookup_structural <- function(expr, data2, data, env, what) {
  e2 <- NULL
  if (length(data2)) {
    if (is.symbol(expr)) {
      nm <- as.character(expr)
      if (nm %in% names(data2)) return(data2[[nm]])
    }
    # the wrapper list separates "evaluated to NULL" from "failed"
    val <- tryCatch(
      list(v = eval(expr, data2, list2env(as.list(data), parent = env))),
      error = function(e) list(err = e)
    )
    if (is.null(val[["err"]])) return(val[["v"]])
    e2 <- val[["err"]]
  }
  tryCatch(eval(expr, data, env), error = function(e) {
    # the data2-mask attempt saw the widest scope, so when both paths
    # fail its error names the real cause (the fallback just repeats
    # "not found" for objects that only exist in data2)
    frm_stop(structural_lookup_msg(expr, data2, what,
                                   if (is.null(e2)) e else e2),
             call. = FALSE)
  })
}

#' The known covariance of a `gr(g, cov = A)` or `mm(g1, g2, cov = A)`
#' term, on the levels of its block.
#'
#' @noRd
gr_cov_matrix <- function(expr, data2, data, env, lv, what) {
  A <- lookup_structural(expr, data2, data, env, what)
  if (!is.matrix(A) || nrow(A) != ncol(A)) {
    frm_stop(what, ": cov must be a square matrix", call. = FALSE)
  }
  # brms's validate_recov_matrix(), in its words. A triangle that disagrees
  # with the other changed the fit by which one the density read, and a
  # matrix that is not positive definite stopped on a NaN gradient
  if (!isSymmetric(unname(A))) {
    frm_stop(what, ": within-group covariance matrices must be symmetric",
             call. = FALSE)
  }
  if (is.null(rownames(A)) || !all(lv %in% rownames(A))) {
    frm_stop(what, ": cov needs dimnames covering all grouping levels",
             call. = FALSE)
  }
  if (min(eigen(A, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    frm_stop(what, ": within-group covariance matrices must be positive ",
             "definite", call. = FALSE)
  }
  unname(A[lv, lv])
}

#' A known-covariance block fits an unstructured covariance within the
#' levels, so a term that asked for another structure there is refused
#' once its columns are known: one column needs none. An uncorrelated
#' term passes: the caller fits it as one block per column
#' (`gr_known_split()`).
#'
#' @noRd
gr_cov_check_within <- function(re, cnms) {
  ws <- re[["within_struct"]]
  d <- length(cnms)
  if (is.null(ws) || d < 2L || identical(ws, "diag")) {
    return(invisible(NULL))
  }
  frm_stop(re[["within_label"]], " has ", d, " columns. ",
           "gr(cov = ) and gr(prec = ) fix the covariance over ",
           "the levels and fit an unstructured one within ",
           "them, so several columns do not combine with ",
           "another structure", call. = FALSE)
}

#' One component per column of an uncorrelated term over a known matrix,
#' `(0 + f || gr(g, cov = A))`: brms 2.23.0 fits each column with its own
#' sd over the matrix, `r_1_k = sd_1[k] * (Lcov_1 * z_1[k])`,
#' which is a one-column known-covariance block
#' per column, as lme4's `||` split writes a numeric column. Each keeps
#' the term's bar, and `col_pick` says which column of the bar's design
#' it is, for a prediction that builds the design again.
#'
#' @noRd
gr_known_split <- function(cp) {
  d <- cp$dim
  nl <- cp$n_levels
  lapply(seq_len(d), function(j) {
    s <- cp
    # Zlocal's columns are level-major: level l, column j is (l-1) d + j
    s$Zlocal <- cp$Zlocal[, (seq_len(nl) - 1L) * d + j, drop = FALSE]
    s$dim <- 1L
    s$cnms <- cp$cnms[j]
    s$col_pick <- j
    s["aux_kron"] <- list(NULL)
    s["aux_Qk"] <- list(NULL)
    s$label <- paste0(cp$label, " [", cp$cnms[j], "]")
    mo <- cp[["mo_re"]]
    if (!is.null(mo)) {
      hit <- match(j, mo[["cf"]])
      s["mo_re"] <- list(if (!is.na(hit)) {
        list(cf = 1L, raw = mo[["raw"]][hit])
      })
    }
    s
  })
}

#' A missing value's chart: `mi_chart_fun()` maps the value to the latent
#' parameter frmtmb holds, `mi_chart_inv()` back, on doubles or on the
#' tape, and `mi_chart_logjac()` is the log-Jacobian the objective adds
#' for the map from the parameter to the value. Stan's own transform for
#' `real<lower=0>`, `real<lower=0,upper=1>` and
#' `real<lower=-pi(),upper=pi()>`.
#'
#' The two bounded charts stop half a unit in the last place short of each
#' end. A value that rounds to the end of its interval is a density of
#' `log(0)` on the tape, so a Newton step at `u = 37` was `-Inf` while
#' `u = -700` was finite: beta `mi()` with a mean near 1 stopped on a NaN
#' gradient and a mean near 0 did not.
#'
#' @noRd
mi_chart_eps <- 2^-53

#' @noRd
mi_chart_fun <- function(y, chart) {
  e <- mi_chart_eps
  unit <- function(p) {
    stats::qlogis(pmin(pmax((p - e) / (1 - 2 * e), e), 1 - e))
  }
  switch(chart %||% "identity", log = log(y), logit = unit(y),
         circle = unit((y + pi) / (2 * pi)), y)
}

#' @noRd
mi_chart_inv <- function(u, chart) {
  e <- mi_chart_eps
  switch(chart %||% "identity", log = exp(u),
         logit = e + (1 - 2 * e) / (1 + exp(-u)),
         circle = 2 * pi * (e + (1 - 2 * e) / (1 + exp(-u))) - pi, u)
}

#' @noRd
mi_chart_logjac <- function(u, chart) {
  # log(p) + log1p(-p) of the inverse logit, by |u|, so that neither end
  # overflows; it is smooth at 0, where the two halves have slope 0
  lp <- function(u) -abs(u) - 2 * log1p(exp(-abs(u)))
  switch(chart %||% "identity",
         log = u,
         logit = lp(u),
         # a periodic density has infinite mass on the line, so a sampler
         # needs brms's window as much as a positive family needs its own
         circle = log(2 * pi) + lp(u),
         0 * u)
}

#' What stands in for a missing response on the data side, where a
#' family's `valid_y` reads the column: a value of its observed rows' mean
#' is in the support of any family that has one.
#'
#' @noRd
mi_placeholder <- function(obs) {
  mean(obs)
}

#' Whether a chart moves the value, which is what puts a Jacobian in the
#' objective. `"no_mode"` is the identity chart under another name.
#'
#' @noRd
mi_chart_maps <- function(chart) {
  isTRUE(chart %in% c("log", "logit", "circle"))
}

#' A family whose likelihood is not a product over rows, or a term that
#' reads the lagged residual, holds each row whatever the row's weight.
#'
#' @noRd
mi_rows_joint <- function(frame, r) {
  fam <- frame[["spec"]]$responses[[r]]$family
  ac <- frame[["autocor"]][[r]]
  # a registered term's density reads mu at every row (the lag SAR's mean
  # is A^-1 mu), so each row's predictor stays read
  !is.null(fam_structure(fam)[["loglik"]]) ||
    (!is.null(ac) && (autocor_is_cond(ac) || autocor_is_seam(ac)))
}

#' Whether every missing value of response `r` stays latent whatever reads
#' it: a joint family, or the lagged residual of a `cov = FALSE` term. A
#' registered term's missing values can leave: the objective takes the
#' exact margin of the rows that remain (`autocor_seam_margin_loglik()`),
#' as the ar() family's blocks drop a row (`autocor_drop_rows()`).
#'
#' @noRd
mi_rows_held <- function(frame, r) {
  mi_rows_joint(frame, r) && !autocor_is_seam(frame[["autocor"]][[r]])
}

#' Which rows of response `s` still have their density in the objective, with
#' the missing rows of `read` (a list by response) latent: a missing row that
#' has left, or a weight of 0, takes the density out.
#'
#' @noRd
mi_rows_live <- function(frame, s, read) {
  n <- NROW(frame[["y"]][[s]])
  if (mi_rows_joint(frame, s)) return(rep(TRUE, n))
  w <- frame[["aterm_values"]][[s]][["weights"]]
  live <- if (is.null(w)) rep(TRUE, n) else rep_len(w > 0, n)
  m <- frame[["mi_map"]][[s]]
  if (!is.null(m)) live[setdiff(m[["rows"]], read[[s]])] <- FALSE
  live
}

#' The rows of each `mi()` response that a density in the objective reads
#' beyond the response's own: a predictor's `mi(r)`, the lagged residual of a
#' `cov = FALSE` autocorrelation term, and every row of `mi(sd)` or of a family
#' whose likelihood is not a product over rows.
#'
#' A value is read only if its reader's density stays, so this peels from the
#' leaves until nothing moves: `z | mi() ~ mi(y)` with `z` missing where `y` is
#' takes both rows out, in that order, each integrating to 1 once the one
#' reading it has gone. A value on a cycle has a reader at every step and stays.
#'
#' @noRd
mi_rows_read <- function(frame) {
  mp <- frame[["mi_map"]]
  read <- lapply(mp, `[[`, "rows")
  peel <- names(mp)[!vapply(names(mp), function(r) {
    !is.null(mp[[r]][["se"]]) || mi_rows_held(frame, r)
  }, NA)]
  repeat {
    before <- lengths(read)
    for (r in peel) {
      reached <- integer(0)
      for (lp in frame[["linpreds"]]) {
        for (mt in lp[["mi"]] %||% list()) {
          if (!identical(mt[["var"]], r)) next
          live <- which(mi_rows_live(frame, lp[["resp"]], read))
          reached <- c(reached, if (is.null(mt[["idxl"]])) live else
            mt[["idxl"]][live])
        }
      }
      read[[r]] <- intersect(read[[r]], reached)
    }
    if (identical(lengths(read), before)) return(read)
  }
}

#' The maximum-likelihood design of a frame with `mi()`: a missing value no
#' density reads integrates to 1, so its row leaves the objective, and
#' `logLik()` is the complete-case one without any approximation. Brms's
#' posterior for every other parameter is that one too. A row some density
#' reads stays latent, under its Laplace approximation, and `frm_sample()`
#' keeps every row (`mi_sampling()`), which is what this saves.
#'
#' A read value keeps its family's chart, von_mises's window among them: a
#' reader takes the value linearly, so the periodic density does not make the
#' line equivalent, and a value on the line runs off to tens of radians.
#'
#' @noRd
mi_ml_frame <- function(frame) {
  mp <- frame[["mi_map"]] %||% list()
  if (!length(mp) || !is.null(frame[["mi_sampling"]])) return(frame)
  frame[["mi_sampling"]] <- list(mi_map = mp, me = frame[["me"]],
                                 miss = frame[["par_template"]][["miss"]])
  miss <- frame[["par_template"]][["miss"]]
  keep <- rep(TRUE, length(miss))
  read <- mi_rows_read(frame)
  for (r in names(mp)) {
    m <- mp[[r]]
    k <- m[["rows"]] %in% read[[r]]
    keep[m[["idx"]][!k]] <- FALSE
    m[["unread"]] <- m[["rows"]][!k]
    m[["rows"]] <- m[["rows"]][k]
    m[["idx"]] <- m[["idx"]][k]
    mp[[r]] <- m
  }
  pos <- cumsum(keep)
  for (r in names(mp)) mp[[r]][["idx"]] <- pos[mp[[r]][["idx"]]]
  frame[["mi_map"]] <- mp
  # the me() values follow the mi() ones in the vector
  gone <- sum(!keep)
  me <- frame[["me"]]
  if (!is.null(me) && gone) {
    for (j in seq_along(me$terms)) {
      me$terms[[j]]$idx <- me$terms[[j]]$idx - gone
    }
    for (j in seq_along(me$groups)) {
      me$groups[[j]]$idx <- me$groups[[j]]$idx - gone
    }
    frame[["me"]] <- me
  }
  frame[["par_template"]][["miss"]] <- if (any(keep)) miss[keep]
  frame
}

#' What a sampler needs of `mi()` that the fit does not hold, one seam for
#' frmtmb.sample, which reads no internal.
#'
#' `what = "fit"`: the fit with every missing row latent again and the
#' chart restored (the inverse of `mi_ml_frame()`), its objective retaped.
#' A sampler has to hold the rows a density does not read, because brms
#' reports a draw of each, and the posterior of everything else is the
#' same with them or without them. Read rows start at their estimates.
#'
#' `what = "laplace"`: an unfitted object (`frm(dry_run = "objective")`) on
#' the maximum-likelihood design, for `frm_sample(formula, laplace = TRUE)`.
#' That route integrates the values out as `frm()` does, so it has the same
#' error on an unread row unless the row leaves the objective.
#'
#' `what = "natural"`: the charted columns of the draws, by the name
#' `brms_miss_labels()` gives them, with `linkinv` from the chart to the
#' value and `linkfun` back, as `gp_brms_natural()` gives for a `gp()`.
#'
#' @noRd
mi_sampling <- function(fit, what = "fit") {
  what <- frm_match_arg(what, c("fit", "laplace", "natural"))
  mp <- fit$frame[["mi_map"]] %||% list()
  if (what == "natural") {
    lab <- brms_miss_labels(fit)
    out <- list(names = character(0), linkinv = list(), linkfun = list())
    for (r in names(mp)) {
      if (!mi_chart_maps(mp[[r]][["chart"]])) next
      cht <- mp[[r]][["chart"]]
      ix <- mp[[r]][["idx"]]
      out$names <- c(out$names, lab[ix])
      out$linkinv <- c(out$linkinv, rep(list(function(x) {
        mi_chart_inv(x, cht)
      }), length(ix)))
      out$linkfun <- c(out$linkfun, rep(list(function(x) {
        mi_chart_fun(x, cht)
      }), length(ix)))
    }
    return(out)
  }
  if (what == "laplace") {
    if (!length(mp)) return(fit)
    fit$frame <- mi_ml_frame(fit$frame)
    check_mi_laplace(fit$frame)
    fit$estimates[["miss"]] <- fit$frame[["par_template"]][["miss"]]
    return(mi_retape(fit))
  }
  full <- fit$frame[["mi_sampling"]]
  if (is.null(full)) return(fit)
  fit$frame[["mi_sampling"]] <- NULL
  if (!any(lengths(lapply(mp, `[[`, "unread")))) return(fit)
  est <- full$miss
  old <- fit$estimates[["miss"]]
  for (r in names(mp)) {
    m <- mp[[r]]
    if (!length(m[["rows"]])) next
    n <- full$mi_map[[r]]
    est[n[["idx"]][match(m[["rows"]], n[["rows"]])]] <- old[m[["idx"]]]
  }
  for (j in seq_along(full$me$groups)) {
    est[full$me$groups[[j]]$idx] <- old[fit$frame[["me"]]$groups[[j]]$idx]
  }
  fit$frame[["mi_map"]] <- full$mi_map
  fit$frame[["me"]] <- full$me
  fit$frame[["par_template"]][["miss"]] <- full$miss
  fit$estimates[["miss"]] <- est
  mi_retape(fit)
}

#' The objective of a fit whose latent values changed.
#'
#' @noRd
mi_retape <- function(fit) {
  tpl <- fit$frame[["par_template"]]
  random <- c(if (!is.null(tpl[["b"]])) "b",
              if (!is.null(tpl[["miss"]])) "miss",
              if (isTRUE(fit$REML)) "beta")
  fit$obj <- gp_tape_scope(fit$frame, RTMB::MakeADFun(
    build_objective(fit$frame), gp_tape_order(fit$frame, fit$estimates),
    random = random, map = fit$frame[["map"]], silent = TRUE))
  fit
}

#' How far the Laplace approximation of each read value lands from its
#' integral, `log(Laplace) - log(integrate())`, one value at a time with
#' everything else at the estimate. The chart's Jacobian is in the objective,
#' so the integral runs on the chart. `NA` where the integral did not resolve.
#'
#' The variable is in units of the value's own curvature, because `integrate()`
#' takes a scale of 1 on an infinite range and a well-pinned value is far
#' narrower than that. The tolerance is loose because the estimate behind it is
#' conservative: at 0.1 the total matches a core and two tails at 1e-6 to 0.04 on
#' eight shapes, at about 100 sweeps per value, not 250.
#'
#' @noRd
mi_laplace_row_errors <- function(fit, at) {
  env <- fit$obj$env
  # last.par, so that this reads a moved parameter after fit$obj$fn(q)
  par <- env$last.par
  miss_pos <- which(names(par) == "miss")
  H <- env$spHess(par, random = TRUE)
  hk <- Matrix::diag(H)[match(miss_pos, env$random)]
  f0 <- env$f(par)
  vapply(at, function(k) {
    u0 <- par[miss_pos[k]]
    s <- 1 / sqrt(hk[k])
    if (!is.finite(s)) return(NA_real_)
    h <- function(z) {
      vapply(z, function(zi) {
        p <- par
        p[miss_pos[k]] <- u0 + s * zi
        v <- exp(f0 - env$f(p))
        if (is.finite(v)) v else 0
      }, 0)
    }
    i <- stats::integrate(h, -Inf, Inf, subdivisions = 100L, rel.tol = 0.1,
                          stop.on.error = FALSE)$value
    if (!is.finite(i) || i <= 0) return(NA_real_)
    0.5 * log(2 * pi) - log(i)
  }, 0)
}

#' The most read values `mi_laplace_note()` integrates per parameter: each is
#' about 100 sweeps of the whole objective, so beyond this the rest are scaled
#' from an even sample. With 10 rows the second stage is about 37 percent of a
#' fit.
#'
#' @noRd
mi_laplace_max_rows <- 10L

#' Tierney-Kadane's first term over every read value: `f4 / (8 f2^2) - 5 f3^2 /
#' (24 f2^3)`, from three taped inner Hessians. It tracks `integrate()` on smooth
#' families and fails near a kink, so it gates and does not decide.
#'
#' @noRd
mi_laplace_tk <- function(fit) {
  env <- fit$obj$env
  par <- env$last.par.best
  mp <- which(names(par) == "miss")
  ix <- match(mp, env$random)
  d2 <- function(p) Matrix::diag(env$spHess(p, random = TRUE))[ix]
  f2 <- d2(par)
  # in units of each value's own width, so that a well-pinned value is read
  # on its own scale
  st <- 0.2 / sqrt(pmax(f2, 1e-8))
  up <- par
  up[mp] <- up[mp] + st
  dn <- par
  dn[mp] <- dn[mp] - st
  fp <- d2(up)
  fm <- d2(dn)
  f3 <- (fp - fm) / (2 * st)
  f4 <- (fp - 2 * f2 + fm) / st^2
  e <- f4 / (8 * f2^2) - 5 * f3^2 / (24 * f2^3)
  e[!is.finite(e)] <- 0
  sum(e)
}

#' The share of a `circle` chart's read rows near the end of the window, or
#' `NA`. There the value has two modes, which the gate's Hessians barely see: a
#' move of y's parameters hardly moves a two-mode total, and the second stage
#' alone misses a shift of 7.34 standard errors. It reads 0.97 to 1.00 on 36 fits
#' near the end, 0 on 12 at mean 0.
#'
#' @noRd
mi_laplace_window_share <- function(fit, r, rows) {
  tryCatch({
    dp <- eval_dpars(fit)[[r]]
    n <- max(rows)
    mu <- rep_len(as.numeric(dp[["mu"]]), max(n, length(dp[["mu"]])))[rows]
    k <- rep_len(as.numeric(dp[["kappa"]]), max(n, length(dp[["kappa"]])))[rows]
    mean(pi - abs(mu) < 2 / sqrt(k))
  }, error = function(e) NA_real_)
}

#' The outer parameters a read response's own density carries: each `betad`
#' of it, or its `mu` intercept if it has none, as exponential.
#'
#' @noRd
mi_laplace_own_pars <- function(fit, who) {
  mp <- outer_par_map(fit)
  out <- integer()
  for (r in who) {
    pre <- paste0(r, "_")
    own <- which(mp$comp == "betad" & startsWith(mp$names, pre))
    if (!length(own)) {
      own <- which(mp$comp == "beta" &
                     mp$names == paste0(pre, "(Intercept)"))
    }
    out <- c(out, own)
  }
  stats::setNames(out, mp$names[out])
}

#' Terms under one `|ID|` key over `mm()` with different weights: brms holds
#' the weights per group, so it reads the first term's for every term. Refused
#' rather than picked: frmtmb's own model would give each term its weights,
#' which is not brms's, and brms's drops what a term wrote. Compared by value,
#' because `weights = W` and `weights = cbind(w1, w2)` can be one matrix.
#'
#' @noRd
check_id_mm_weights <- function(cps) {
  first <- cps[[1L]]
  for (cp in cps[-1L]) {
    if (is.null(first$mm_W) || is.null(cp$mm_W)) next
    if (isTRUE(all.equal(first$mm_W, cp$mm_W, check.attributes = FALSE))) next
    frm_stop("Terms under one |ID| key give mm() different weights: ",
             first$label, " and ", cp$label, ". brms reads the first term's ",
             "weights for every term, and frmtmb will not pick one silently. ",
             "Give the terms one set of weights, or different keys",
             call. = FALSE)
  }
  invisible(NULL)
}

#' Where a read value's Laplace approximation is exact: a gaussian value that
#' only gaussian means read, on the identity link, since its log density is
#' then a quadratic. A registered term's value that only the term's density
#' reads is not latent at all (`mi_rows_held()`).
#'
#' @noRd
mi_laplace_exact <- function(frame) {
  gaussian_resp <- function(r) {
    identical(frame[["spec"]]$responses[[r]]$family[["family"]], "gaussian")
  }
  for (r in names(frame[["mi_map"]])) {
    if (!length(frame[["mi_map"]][[r]][["rows"]])) next
    if (!gaussian_resp(r)) return(FALSE)
  }
  for (lp in frame[["linpreds"]]) {
    if (!length(lp[["mi"]])) next
    if (!gaussian_resp(lp[["resp"]]) || !identical(lp[["dpar"]], "mu") ||
          !identical(lp[["link"]][["name"]], "identity")) {
      return(FALSE)
    }
  }
  TRUE
}

#' How many rows of the data keep a density in the objective, which is what
#' `BIC()`, `df.residual()` and `anova()` count. A row is counted once if
#' any response reads it: in a multivariate model a row that one response
#' lost to a missing value and another still reads stays. A row that no
#' response's `subset()` keeps has no density at all, and through 0.81.0
#' it was counted (80 where 72 rows carry data). A response under
#' `subset()` has its own rows, and `mi_map` is on those. `nobs()` is
#' brms's count, the rows of the data, and does not read this.
#'
#' @noRd
loglik_nobs <- function(frame) {
  if (!length(frame[["y"]])) return(frame[["n_obs"]])
  held <- integer(0)
  for (r in names(frame[["y"]])) {
    rows <- seq_len(NROW(frame[["y"]][[r]]))
    un <- frame[["mi_map"]][[r]][["unread"]]
    of <- frame[["subset_rows"]][[r]] %||% rows
    held <- c(held, of[setdiff(rows, un)])
  }
  length(unique(held))
}

#' The values each response's density reads, row by row, for `anova()`'s
#' same-data check: two fits of 72 rows each can read rows 1 to 72 and 9
#' to 80, and a count of rows does not tell them apart. The rows are put
#' in the order of the data's row names, so a fit of the same rows given
#' in another order, or of a copy whose row names restart at 1 (a
#' filtered tibble), reads the same values.
#'
#' @noRd
loglik_rows_key <- function(fit) {
  fr <- fit$frame
  rn <- rownames(fit$data) %||% as.character(seq_len(fr[["n_obs"]]))
  out <- list()
  for (r in sort(names(fr[["y"]]))) {
    y <- fr[["y"]][[r]]
    ro <- loglik_rows_order(fit, r, rn)
    keep <- ro$keep
    ord <- ro$ord
    sel <- ro$sel
    # a factor, character or logical response by its labels, read off the
    # data: the frame holds its codes, and two factors of other outcomes
    # whose codes agree (a..d against w..z) are other data.
    # A logical reads as "0"/"1", an integer's text.
    raw <- loglik_rows_raw(fit, r)
    out[[r]] <- if (!is.null(raw)) {
      raw <- raw[sel]
      as.character(if (is.logical(raw)) as.integer(raw) else raw)
    } else {
      v <- if (is.matrix(y)) y[keep, , drop = FALSE][ord, , drop = FALSE] else {
        y[keep][ord]
      }
      v <- if (is.factor(v)) as.character(v) else v
      if (is.numeric(v) || is.logical(v)) as.numeric(unname(v)) else {
        as.character(unname(v))
      }
    }
  }
  # one response each: compared by its values, not its name, so `y ~ 1`
  # and `I(y) ~ x`, or `y` and a copy `y2`, are the same data
  if (length(out) == 1L) unname(out) else out
}

#' The rows of response `r` that its density reads (`keep`, among the
#' response's rows), their order by the data's row names (`ord`), and
#' the data rows they are in that order (`sel`), for `loglik_rows_key()`
#' and `loglik_aterms_key()`.
#'
#' @noRd
loglik_rows_order <- function(fit, r, rn) {
  fr <- fit$frame
  rows <- seq_len(NROW(fr[["y"]][[r]]))
  keep <- setdiff(rows, fr[["mi_map"]][[r]][["unread"]])
  lab <- rn[(fr[["subset_rows"]][[r]] %||% rows)[keep]]
  num <- suppressWarnings(as.numeric(lab))
  ord <- if (length(lab) && !anyNA(num)) {
    order(num)
  } else {
    order(lab, method = "radix")
  }
  list(keep = keep, ord = ord,
       sel = (fr[["subset_rows"]][[r]] %||% rows)[keep][ord])
}

#' The addition terms that make a likelihood one of other data, row by
#' row in the order of `loglik_rows_key()`, for `anova()`: `cens()`,
#' whose censored rows contribute a probability where the others
#' contribute a density, with the upper ends of its interval rows, and
#' `weights()`, which count each row that many times. An absent term is
#' its neutral value, so `cens(c)` with every row `"none"` and
#' `weights(w)` with every `w` 1 are the data of a fit without the term.
#' The terms that leave the likelihood a density of the same rows are
#' not here: `trunc()`, `se()`, `trials()` and `rate()`, whose fits are
#' other models of the same observations (brms 2.23.0's
#' `hash_response()` does not read the bounds of `trunc()` either).
#' A registered term declared `observed` (frmtmb.eam's `dec()`) is here
#' under each of its keys. It has no neutral value: a density that reads
#' it scores it, so a fit without it is a fit of other data.
#'
#' @noRd
loglik_aterms_key <- function(fit) {
  fr <- fit$frame
  rn <- rownames(fit$data) %||% as.character(seq_len(fr[["n_obs"]]))
  out <- list()
  for (r in sort(names(fr[["y"]]))) {
    n <- NROW(fr[["y"]][[r]])
    ro <- loglik_rows_order(fit, r, rn)
    av <- fr[["aterm_values"]][[r]]
    at <- function(v, neutral) {
      v <- as.numeric(v %||% neutral)
      if (length(v) == 1L) v <- rep(v, n)
      v[ro$keep][ro$ord]
    }
    cens <- at(av[["cens"]], 0)
    y2 <- at(av[["cens_y2"]], NA_real_)
    y2[cens != 2] <- NA_real_
    out[[r]] <- list(cens = cens, cens_y2 = y2,
                     weights = at(av[["weights"]], 1))
    for (nm in sort(names(av))) {
      if (isTRUE(registered_aterm_of(nm)[["observed"]])) {
        out[[r]][[nm]] <- at(av[[nm]], NA_real_)
      }
    }
  }
  if (length(out) == 1L) unname(out) else out
}

#' The first addition term of `loglik_aterms_key()` on which two keys
#' differ, as the name `anova()` reports, or `NULL` where they agree.
#' The keys are of fits that `loglik_rows_same()` has passed, so they
#' hold the same responses over the same rows. Attribute `absent` names
#' the key, `"a"` or `"b"`, that does not hold the term at all.
#'
#' @noRd
loglik_aterms_diff <- function(a, b) {
  for (i in seq_along(a)) {
    for (nm in union(names(a[[i]]), names(b[[i]]))) {
      if (identical(a[[i]][[nm]], b[[i]][[nm]])) next
      return(structure(aterm_base(nm),
                       absent = if (is.null(a[[i]][[nm]])) "a" else
                         if (is.null(b[[i]][[nm]])) "b"))
    }
  }
  NULL
}

#' A response's raw values on the fit's data rows when they are labels (a
#' factor, character or logical vector), for `loglik_rows_key()`; `NULL`
#' for a numeric or matrix response, or one that does not evaluate there.
#'
#' @noRd
loglik_rows_raw <- function(fit, r) {
  rspec <- fit$spec$responses[[r]]
  if (is.null(rspec) || is.null(fit$data)) return(NULL)
  raw <- tryCatch(eval(rspec$resp_expr, as.data.frame(fit$data),
                       rspec$formula_env), error = function(e) NULL)
  if (is.null(raw) || !is.null(dim(raw)) ||
        length(raw) != nrow(fit$data) ||
        !(is.factor(raw) || is.character(raw) || is.logical(raw))) {
    return(NULL)
  }
  raw
}

#' Whether two `loglik_rows_key()` keys are the same data: equal element
#' by element, where a numeric key meets a label key through its text, so
#' the integer 1..4 and the ordered factor of the same labels compare.
#'
#' @noRd
loglik_rows_same <- function(a, b) {
  if (identical(a, b)) return(TRUE)
  if (length(a) != length(b) || !identical(names(a), names(b))) return(FALSE)
  all(vapply(seq_along(a), function(i) {
    x <- a[[i]]
    y <- b[[i]]
    if (is.character(x) != is.character(y)) {
      x <- as.character(x)
      y <- as.character(y)
    }
    identical(x, y)
  }, NA))
}

#' After a fit: warn when the Laplace approximation of the read values has a
#' material error. The threshold is on the total, in nats of `logLik()`,
#' because that is what can move an estimate; its calibration against shifts
#' measured in exact standard errors is in `?bf`.
#'
#' @noRd
mi_laplace_note <- function(fit) {
  act <- fit$control$check_mi %||% "warning"
  if (identical(act, "ignore")) return(fit)
  mp <- fit$frame[["mi_map"]] %||% list()
  n_read <- sum(vapply(mp, function(m) length(m[["rows"]]), 0L))
  if (!n_read || mi_laplace_exact(fit$frame)) return(fit)
  who <- names(mp)[vapply(mp, function(m) length(m[["rows"]]) > 0L, NA)]
  head <- paste0("The Laplace approximation of the ", n_read,
                 " missing value(s) of ", paste0("`", who, "`", collapse = ", "),
                 " that another density reads ")
  tail <- paste0("frmtmb.sample::frm_sample() has no such error. If the ",
                 "predictor that reads the value carries little about it, ",
                 "deleting those rows gives nearly the same model without the ",
                 "error. See ?bf, Missing values under mi()")
  say <- function(msg) {
    if (identical(act, "stop")) {
      frm_stop(msg, call. = FALSE, class = "frmtmb_mi_laplace_error")
    }
    frm_warning(msg, call. = FALSE, class = "frmtmb_mi_laplace_error")
  }
  # the window's end has two modes, a reason a measurement of one mode misses
  for (r in who) {
    if (!identical(mp[[r]][["chart"]], "circle")) next
    sh <- mi_laplace_window_share(fit, r, mp[[r]][["rows"]])
    if (isTRUE(sh >= 0.1)) {
      fit$mi_laplace <- list(n_read = n_read, window = sh)
      say(paste0(head, "expands about one mode, and ",
                 format(100 * sh, digits = 2), " percent of the rows of `", r,
                 "` it reads have a mean within 2 / sqrt(kappa) of the end of ",
                 "the window, where the value has two. The error there is -1 ",
                 "to -4.2 per value, and estimates can be off by up to 17 ",
                 "standard errors. ", tail))
      return(fit)
    }
  }
  tk <- tryCatch(mi_laplace_tk(fit), error = function(e) Inf)
  fit$mi_laplace <- list(tk = tk, n_read = n_read)
  if (abs(tk) <= 1) return(fit)
  at <- if (n_read > mi_laplace_max_rows) {
    unique(round(seq(1, n_read, length.out = mi_laplace_max_rows)))
  } else {
    seq_len(n_read)
  }
  total <- function(q) {
    suppressWarnings(fit$obj$fn(q))
    err <- tryCatch(mi_laplace_row_errors(fit, at),
                    error = function(e) rep(NA_real_, length(at)))
    if (any(is.finite(err))) mean(err, na.rm = TRUE) * n_read else NA_real_
  }
  p <- fit$opt$par
  # the inner mode and last.par come back whatever a moved parameter leaves
  on.exit(suppressWarnings(fit$obj$fn(fit$opt$par)), add = TRUE)
  own <- mi_laplace_own_pars(fit, who)
  se <- tryCatch(
    sqrt(diag(solve(stats::optimHess(p, fit$obj$fn, fit$obj$gr)))),
    error = function(e) rep(NA_real_, length(p)))
  se[!is.finite(se)] <- 0.1
  t0 <- total(p)
  moves <- vapply(own, function(j) {
    q <- p
    q[j] <- q[j] + se[j]
    abs(total(q) - t0)
  }, 0)
  fit$mi_laplace <- list(tk = tk, n_read = n_read, rows = at, total = t0,
                         moves = moves)
  if (any(is.finite(moves)) && max(moves, na.rm = TRUE) >= mi_laplace_limit) {
    k <- which.max(moves)
    say(paste0(head, "moves `", names(moves)[k], "` by about ",
               format(moves[k], digits = 2), " standard errors, by integrate() ",
               "over the values at the estimate and at one standard error ",
               "above it. ", tail))
  }
  fit
}

#' A move of 1 standard error changes the objective's slope by 1, so a total
#' that moves by d predicts a shift of d standard errors: 75 of 76 shifts of 1
#' or more, and 3 of 39 below 0.5.
#'
#' @noRd
mi_laplace_limit <- 0.5

#' `frm()` integrates a read value out by a Laplace approximation, which
#' expands about one mode by its curvature. asym_laplace's log density is
#' piecewise linear, so the inner Hessian is 0 on both sides of its kink
#' and the fit stops on a NaN gradient, and a mixture has one mode per
#' component. The rows no density reads have left the objective by now
#' (`mi_ml_frame()`), so this speaks only of the rows that need the
#' approximation. The sampler needs no curvature.
#'
#' @noRd
check_mi_laplace <- function(frame) {
  mp <- frame[["mi_map"]] %||% list()
  bad <- names(mp)[vapply(mp, function(m) {
    length(m[["rows"]]) &&
      (identical(m[["chart"]], "no_mode") || isTRUE(m[["no_laplace"]]))
  }, NA)]
  if (!length(bad)) return(invisible(NULL))
  frm_stop("frm() cannot fit mi() on `", bad[1L], "`: another density reads ",
           "its missing values, so they are integrated out by a Laplace ",
           "approximation, which expands about one mode by its curvature, ",
           "and this family has no such mode: asym_laplace's log density has ",
           "no curvature at its kink, and a mixture has one mode per ",
           "component. frmtmb.sample::frm_sample() samples this model, as ",
           "brms does", call. = FALSE)
}

#' Build one field term's block through its structure's `term$build`.
#'
#' The structure gets the parsed spec, the grouping values of the rows,
#' and `lookup(expr, what)`, which resolves a structural matrix exactly as
#' `gr(cov = A)` resolves its matrix (`lookup_structural()`). What comes
#' back is checked here, because the frame indexes a design with it: a
#' row map that is off by one or a level list with a repeat would build
#' a different model than the one written, with no error anywhere
#' downstream.
#'
#' @noRd
field_term_build <- function(ft, gv, data2, data, env, n) {
  fn <- ft[["special"]]
  lookup <- function(expr, what = paste0(fn, "()")) {
    lookup_structural(expr, data2, data, env, what)
  }
  out <- cs_entry(fn)[["term"]][["build"]](ft[["spec"]], gv, lookup)
  lv <- out[["levels"]]
  ix <- out[["index"]]
  ok_lv <- is.character(lv) && length(lv) > 0L && !anyNA(lv) &&
    !anyDuplicated(lv)
  ok_ix <- is.numeric(ix) && length(ix) == n && !anyNA(ix) &&
    all(ix == trunc(ix)) && all(ix >= 1 & ix <= length(lv))
  if (!ok_lv || !ok_ix) {
    frm_stop("The term slot of the '", fn, "' structure built an invalid ",
             "block for ", ft[["label"]], ": build() must return levels, ",
             "a character vector without repeats, and index, one whole ",
             "number in 1..length(levels) for each of the ", n, " rows",
             call. = FALSE)
  }
  out[["index"]] <- as.integer(ix)
  out
}

#' Do two resolved structural matrices describe the same thing?
#'
#' Compared on the RESOLVED objects rather than on the deparsed
#' expressions: `|ID|`-linked terms live in different `bf()` formulas,
#' and two formula environments can bind the same name to different
#' matrices. Both sides are already reordered onto the block's levels,
#' so a plain elementwise comparison answers the question. The tolerance
#' is relative to the larger of the two, because a relationship matrix
#' assembled twice (a pedigree recomputed per formula) can differ in the
#' last bits without describing a different structure.
#'
#' @noRd
same_structural_matrix <- function(a, b) {
  if (is.null(a) || is.null(b)) return(FALSE)
  if (!identical(dim(a), dim(b))) return(FALSE)
  scale <- max(1, suppressWarnings(max(abs(a))))
  d <- suppressWarnings(max(abs(a - b)))
  isTRUE(is.finite(d) && d <= 1e-10 * scale)
}

#' Message for a structural object that a lookup could not find.
#'
#' Takes the unevaluated expression, the `data2` list, the term name and
#' the caught condition, and returns one string that names what was
#' looked for, what `data2` holds, and the underlying error. It exists
#' so that every structural term reports a miss the same way.
#'
#' @noRd
structural_lookup_msg <- function(expr, data2, what, e) {
  txt <- deparse1(expr)
  held <- if (length(data2)) {
    paste0(" data2 holds: ", paste(names(data2), collapse = ", "), ".")
  } else {
    " data2 is empty."
  }
  if (is.symbol(expr)) {
    paste0(what, ": cannot find '", txt, "'. Pass structural objects ",
           "in data2, e.g. frm(..., data2 = list(", txt, " = ", txt,
           ")); a fit whose matrices come from data2 also survives ",
           "saveRDS() and refits in a new session.", held)
  } else {
    paste0(what, ": cannot evaluate '", txt, "' (", conditionMessage(e),
           "). Put the objects it needs in data2, e.g. ",
           "frm(..., data2 = list(...)).", held)
  }
}

#' Is this object something `model.frame()` could never hold as a
#' column?
#'
#' The set is decided by `model.frame()` itself, not by taste. Its C
#' code accepts a vector type - logical, integer, double, complex,
#' character, raw - and everything built on one, so a factor, a `Date`,
#' a `POSIXct`, a `difftime` and a matrix are all legal columns. Every
#' other type is refused with `invalid type (...) for variable 'x'`:
#' lists (a data.frame and a `POSIXlt` are lists), functions,
#' environments, and language objects (a formula is a call). Those are
#' exactly the objects that cannot be a column reference, so a body name
#' that resolves to one is a reference to the object.
#'
#' A vector of any type is deliberately not in the set. A numeric or
#' character vector in the formula environment is a legal model-frame
#' variable, and `model.frame()` already resolves it through the
#' formula environment when `data` has no such column; taking it
#' lexically instead would change a fit that works today. A matrix is
#' not in the set either: matrix columns are a real feature here
#' (smooths and functional terms), so a matrix has to keep reaching the
#' frame.
#'
#' `NULL` is not in the set. `get0()` returns `NULL` for a name that is
#' absent from the environment too, and that name has to stay in the
#' frame so the failure is `model.frame()`'s "object 'x' not found"
#' rather than a coercion error later.
#'
#' @noRd
nl_lexical_only <- function(obj) {
  if (is.null(obj)) return(FALSE)
  is.function(obj) || is.list(obj) || is.environment(obj) ||
    is.language(obj)
}

#' Drop nonlinear-body names that are objects, not data.
#'
#' `parse_one_response()` collects every symbol of the nonlinear body
#' that is not a nonlinear parameter and asks the combined model frame
#' for it. That is right for `pk_ode(exp(lka), time, dose)`, where only
#' the arguments are symbols, and wrong as soon as a helper takes
#' another object as an argument - `solve_pk(pk_dyn, ...)` would ask
#' `model.frame()` for a column named `pk_dyn`, and
#' `solve_pk(..., events = doses)` for a column named `doses`. The body
#' is evaluated in its own formula environment anyway, so a name that
#' is not a column of `data` and resolves there to something
#' `model.frame()` could never accept as a column of any data - see
#' `nl_lexical_only()` - is left to resolve lexically.
#'
#' A column always wins over a same-named object in the environment, so
#' a variable called `t`, `c` or `data` is unaffected, and a list column
#' named in a body still fails at `model.frame()` the way an unusable
#' column should.
#'
#' The names left to resolve lexically are recorded, because they are
#' also the suspects when the body later fails. A misspelled column that
#' shares a name with a base function (`t`, `c`, `df`) is no longer
#' caught by `model.frame()`, so the symptom moves to a coercion error
#' deep in the objective; `nl_body_error()` turns that back into a
#' message that names the candidates.
#'
#' @noRd
drop_nl_lexical_datavars <- function(spec, data) {
  dn <- names(data)
  for (i in seq_along(spec$responses)) {
    for (nm in names(spec$responses[[i]]$dpars)) {
      dp <- spec$responses[[i]]$dpars[[nm]]
      if (is.null(dp[["nl_body"]]) || !length(dp[["datavars"]])) next
      keep <- vapply(dp[["datavars"]], function(v) {
        if (v %in% dn) return(TRUE)
        obj <- tryCatch(get0(v, envir = dp[["nl_env"]], ifnotfound = NULL),
                        error = function(e) NULL)
        !nl_lexical_only(obj)
      }, TRUE)
      spec$responses[[i]]$dpars[[nm]]$datavars <- dp[["datavars"]][keep]
      spec$responses[[i]]$dpars[[nm]]$nl_lexical <- dp[["datavars"]][!keep]
    }
  }
  spec
}

#' Decide which names in a nonlinear body are references to another
#' distributional parameter's value.
#'
#' `nl_dpar()` marks every body name that matches one of the family's
#' dpars as a CANDIDATE reference and leaves it in `datavars` as well,
#' because the formula alone cannot tell the two apart. A column of the
#' data wins: that keeps every body brms accepts meaning exactly what it
#' means there (in brms a body name is a column or a nonlinear
#' parameter, never a dpar). Only a name with no column behind it reads
#' the other parameter's per-row value, which is what a variance
#' function of the model's own mean needs -
#' `nlf(sigma ~ ls + th * log(abs(mu)))`, nlme's
#' `varPower(form = ~ fitted(.))`.
#'
#' Dropping the resolved names from `datavars` also keeps them out of
#' the combined model frame, which would otherwise ask `model.frame()`
#' for a column called `mu` and fail before the body ever runs.
#'
#' @noRd
resolve_nl_dpar_refs <- function(spec, data) {
  dn <- names(data)
  for (i in seq_along(spec$responses)) {
    for (nm in names(spec$responses[[i]]$dpars)) {
      dp <- spec$responses[[i]]$dpars[[nm]]
      refs <- dp[["nl_dpar_refs"]] %||% character(0)
      if (!length(refs)) next
      refs <- setdiff(refs, dn)
      spec$responses[[i]]$dpars[[nm]]$nl_dpar_refs <- refs
      spec$responses[[i]]$dpars[[nm]]$datavars <-
        setdiff(dp[["datavars"]], refs)
    }
  }
  spec
}

#' Refuse a nonlinear body that names its OWN parameter.
#'
#' `nl_dpar()` excludes a parameter's own name from `nl_dpar_refs` -
#' a body cannot read the value it is itself computing - so the name
#' stays in `datavars` and the combined model frame is asked for a
#' column of that name. With no such column that surfaced as R's own
#' "object 'mu' not found" from `eval(predvars, data, env)`, naming
#' neither the parameter nor the reason.
#'
#' A real column of that name still wins, exactly as it does for a dpar
#' reference: `bf(I ~ mu - chi * logw, chi ~ 1, nl = TRUE)` on data
#' carrying a `mu` column is a body reading that column, and is left
#' alone. The refusal is therefore made HERE, where the data is known,
#' rather than at parse time. `parse_one_response()` catches the other
#' half of the collision - a name given both a formula and a body - and
#' needs no data to do it.
#'
#' @noRd
check_nl_self_reference <- function(spec, data) {
  dn <- names(data)
  for (resp in spec$responses) {
    for (nm in names(resp$dpars)) {
      dp <- resp$dpars[[nm]]
      if (is.null(dp[["nl_body"]])) next
      if (!nm %in% (dp[["datavars"]] %||% character(0))) next
      if (nm %in% dn) next
      reserved <- resp$family[["dpars"]] %||% character(0)
      frm_stop("The body of '", nm, "' refers to '", nm, "' itself, and ",
               "`data` has no column of that name. A nonlinear body is ",
               "computed FROM its parameters, so it cannot read the ",
               "parameter it computes.",
               if (nm %in% reserved) {
                 paste0(" '", nm, "' is a distributional parameter of family '",
                        resp$family[["family"]], "': a nonlinear parameter ",
                        "cannot be named after one, so rename it. This ",
                        "family reserves: ",
                        paste(reserved, collapse = ", "), ".")
               },
               " Declare the parameter under another name with ",
               "bf(..., a ~ 1, nl = TRUE), or add the column to `data`",
               call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Re-raise a nonlinear-body failure with the lexical names attached.
#'
#' @noRd
nl_body_error <- function(e, lp) {
  lex <- lp[["nl_lexical"]] %||% character(0)
  extra <- if (length(lex)) {
    paste0(" These names in the body are not columns of `data` and were ",
           "resolved outside the data, in the formula environment: ",
           paste(lex, collapse = ", "),
           ". A misspelled column name that happens to match an object ",
           "there - a function such as t, c or df - fails exactly this ",
           "way.")
  } else {
    ""
  }
  frm_stop("The nonlinear formula body could not be evaluated: ",
           conditionMessage(e), extra, call. = FALSE)
}

#' The language objects a structured family needs in the model frame:
#' a grouping column, a time column, a sequence id. Read off the family
#' alone, before any data is seen.
#'
#' @noRd
structure_frame_vars <- function(fam) {
  st <- fam_structure(fam)
  fv <- st[["frame_vars"]]
  if (is.null(fv)) return(list())
  out <- fv(fam)
  if (is.null(out)) list() else Filter(Negate(is.null), as.list(out))
}

#' Model-frame columns that are not predictors: responses, and the
#' grouping variables of random-effect, structured-family, `car()` and
#' `spde()` terms.
#'
#' @noRd
nonpredictor_frame_vars <- function(spec) {
  out <- character(0)
  for (resp in spec$responses) {
    out <- c(out, deparse1(resp$resp_expr))
    # both spellings: a bare name is its own column, and a compound
    # expression reaches the frame under its deparsed form
    for (ex in structure_frame_vars(resp$family)) {
      out <- c(out, all.vars(ex), deparse1(ex))
    }
    out <- c(out, all.vars(resp$autocor$time_expr),
             all.vars(resp$autocor$gr_expr))
    for (dp in resp$dpars) {
      for (rt in dp[["re"]] %||% list()) {
        out <- c(out, if (is.null(rt$mm)) deparse1(rt$bar[[3L]]) else
                        rt$mm$gvars, by_term_vars(rt))
      }
      for (ft in dp[["fieldterms"]] %||% list()) {
        out <- c(out, all.vars(ft[["gr"]]))
      }
    }
  }
  unique(out)
}

#' Report date and time columns, which reach the design as a number.
#'
#' `model.matrix()` reduces a `Date`, a `POSIXct` or a `difftime` to its
#' underlying number, so the model that is fitted is the right one, but
#' it is expressed in an origin and a unit the user did not choose. The
#' coefficient is per day (`Date`) or per second (`POSIXct`), and the
#' intercept is the fitted value at 1970-01-01, tens of thousands of
#' units away from any modern data. That extrapolated intercept is what
#' breaks the fit: a `Date` predictor of about 18000 makes the objective
#' badly conditioned, and the same model on days-since-the-first-day
#' converges where the raw column reports false convergence.
#'
#' Only predictors are reported. The combined model frame also holds the
#' responses and the grouping factors, and neither has the problem the
#' message describes: a response is converted by an explicit
#' `as.numeric()` and a location shift of it is absorbed by the
#' intercept, and a grouping variable is used for its distinct levels,
#' where a `Date` behaves exactly like a factor. Advice about
#' coefficients and intercepts on either of those would be wrong.
#'
#' It is a `message()`, not a warning: the coercion is deliberate and
#' correct in meaning, and `suppressMessages()` silences it for a caller
#' who has already centered the column or wants the epoch origin.
#'
#' @srrstats {G2.5} `Date`, `POSIXct` and `difftime` predictors are
#'   accepted, and the class they are silently reduced to is surfaced
#'   rather than left to be discovered: frame assembly names each such
#'   column, states the unit and the origin its coefficient will be in,
#'   and points at centering. `vignette("inputs")` documents the same in
#'   its "Predictor classes" table.
#' @srrstats {G2.9} This is the package's diagnostic for a conversion
#'   that loses information. `Date`, `POSIXct` and `difftime` are the
#'   only predictor classes `model.matrix()` reduces to a bare number,
#'   dropping the class, the calendar and the unit; the number that
#'   survives is measured from an origin (1970-01-01) that the user did
#'   not choose and that is far outside modern data. Rather than let
#'   that be discovered through a non-converging fit, assembly emits one
#'   message per fit naming each affected column, the unit and origin
#'   its coefficient and intercept will be expressed in, and the
#'   centering that avoids the loss of conditioning. No other accepted
#'   class is reduced this way: factors keep their contrasts, matrix
#'   terms keep their frozen basis, and a response is converted by an
#'   explicit documented `as.numeric()`.
#' @srrstats {G2.4d} Conversion to `factor` happens in two places, both
#'   deliberate, both documented and both tested. A grouping variable
#'   that is not already a factor is converted so that its level set can
#'   be read, which is why an integer, a character and a factor spelling
#'   of the same grouping variable give the same fit
#'   (`tests/testthat/test-edgecases.R`); and the `cluster` argument of
#'   [vcov_cluster()] is converted and dropped of empty levels. No
#'   predictor is converted to build a design matrix: factor structure
#'   there belongs to the user's data and is resolved by
#'   `stats::model.frame()` and `stats::model.matrix()` with the stored
#'   contrasts, and creating one silently would change the model.
#' @noRd
report_datetime_columns <- function(mf, exclude = character(0)) {
  kind <- function(v) {
    if (inherits(v, "Date")) "Date, days since 1970-01-01"
    else if (inherits(v, "POSIXt")) "POSIXct, seconds since 1970-01-01"
    else if (inherits(v, "difftime")) {
      paste0("difftime, ", attr(v, "units") %||% "unknown units")
    } else NA_character_
  }
  mf <- mf[setdiff(names(mf), exclude)]
  if (!length(mf)) return(invisible(NULL))
  hits <- vapply(mf, kind, "")
  hits <- hits[!is.na(hits)]
  if (!length(hits)) return(invisible(NULL))
  frm_message(
    "Date/time column", if (length(hits) > 1L) "s" else "",
    " used as ", if (length(hits) > 1L) "numbers" else "a number", ": ",
    paste0(names(hits), " (", hits, ")", collapse = ", "),
    ". The coefficient is per unit of that origin and the intercept is ",
    "the value at it, which is far outside the data and can stop the ",
    "optimizer converging. Center the column, for example ",
    "as.numeric(x - min(x)), to put the intercept back in range."
  )
  invisible(NULL)
}

#' Column permutation taking the smooth's own basis to the
#' `smooth2random()` layout, for smooths that have no `trans.U`.
#'
#' `smooth2random(type = 2)` reports the split of a t2 basis as
#' `pen.ind` (which penalty each original column belongs to, 0 = the
#' unpenalized null space) instead of a `trans.U` rotation, so the
#' mapping is a scaling by `trans.D` followed by a stable sort that puts
#' penalty 1, penalty 2, ... first and the null-space columns last. The
#' identity is verified here on a few rows rather than asserted, so a
#' smooth class that reaches this path with some other meaning of
#' `pen.ind` returns NULL and prediction refuses instead of quietly
#' returning wrong numbers.
#'
#' @noRd
smooth_pen_order <- function(sm, re2) {
  if (!is.null(re2$trans.U)) return(NULL)
  pen <- re2$pen.ind
  if (is.null(pen) || is.null(re2$trans.D) ||
      length(pen) != ncol(sm$X) || length(re2$trans.D) != ncol(sm$X)) {
    return(NULL)
  }
  ord <- order(ifelse(pen == 0L, max(pen) + 1L, pen), seq_along(pen))
  rows <- seq_len(min(nrow(sm$X), 50L))
  Z <- cbind(do.call(cbind, re2$rand), re2$Xf)[rows, , drop = FALSE]
  if (ncol(Z) != ncol(sm$X)) return(NULL)
  rec <- sweep(sm$X[rows, , drop = FALSE], 2, re2$trans.D, `*`)
  if (max(abs(rec[, ord, drop = FALSE] - Z)) > 1e-8 * max(1, max(abs(Z)))) {
    return(NULL)
  }
  ord
}

#' The smooths of a fitted frame by linear predictor, the `smooth_map`
#' of `assemble_frame()`.
#'
#' @noRd
smooth_map_of <- function(frame) {
  out <- lapply(frame[["linpreds"]], function(lp) lp[["smooths"]])
  out[!vapply(out, is.null, NA)]
}

#' The `gp()` scales of a fitted frame by linear predictor, the `gp_map`
#' of `assemble_frame()`: each sub-GP's largest distance and, for the
#' approximate form, its center and boundary, keyed by the term's place in
#' its predictor and the sub-GP's label (a factor `by` makes one per level).
#'
#' @noRd
gp_map_of <- function(frame) {
  out <- lapply(frame[["linpreds"]], function(lp) {
    gis <- Filter(function(gi) !is.null(gi[["dmax"]]) &&
                    !is.null(gi[["gp_k"]]), lp[["gps"]] %||% list())
    if (!length(gis)) return(NULL)
    lapply(gis, function(gi) {
      list(gp_k = gi[["gp_k"]], label = gi[["label"]], dmax = gi[["dmax"]],
           center = gi[["center"]], L = gi[["L"]])
    })
  })
  out[!vapply(out, is.null, NA)]
}

#' The held scale of one sub-GP (gp_map_of()), or `NULL` for none: the
#' frame then computes it from its own rows. The label names the form
#' (an approximate term's carries its `k`), so a held scale never reaches
#' a term of the other form.
#'
#' @noRd
gp_held_of <- function(gp_map, lp_key, k, label) {
  for (h in gp_map[[lp_key]] %||% list()) {
    if (identical(h[["gp_k"]], k) && identical(h[["label"]], label)) {
      return(h)
    }
  }
  NULL
}

#' The fitted smooths that one smooth term of one linear predictor built,
#' when a refit can rebuild them on its own rows: `NULL` for a fit made
#' before they recorded their term (`spec_k`), and for a `t2()` basis
#' whose split prediction cannot invert (`smooth_basis_at()`), so that
#' such a refit computes its basis again, as it did before.
#'
#' @noRd
smooth_frozen_of <- function(smooth_map, lp_key, k) {
  sis <- smooth_map[[lp_key]]
  if (!length(sis)) return(NULL)
  sis <- Filter(function(si) identical(si[["spec_k"]], k), sis)
  ok <- vapply(sis, function(si) {
    !is.null(si[["U"]]) || !is.null(si[["ord"]])
  }, NA)
  if (!length(sis) || !all(ok)) return(NULL)
  sis
}

#' `mgcv::smooth2random()`'s split of a fitted smooth, at the rows of
#' `mf`: the fitted basis evaluated there, in the fitted
#' parameterization (`smooth_basis_at()`), cut into the wiggly blocks and
#' the null-space columns the fit had.
#'
#' @noRd
smooth_random_frozen <- function(si, mf) {
  M <- smooth_basis_at(si, mf)
  rand <- list()
  at <- 0L
  for (k in si$nr) {
    rand[[length(rand) + 1L]] <- M[, at + seq_len(k), drop = FALSE]
    at <- at + k
  }
  list(rand = rand,
       Xf = if (si$nf > 0L) M[, at + seq_len(si$nf), drop = FALSE],
       trans.U = si$U, trans.D = si$D, fixed = FALSE)
}

#' Move the intercept column of a `0 + Intercept` design to where brms
#' puts it: after the columns of the `pos` terms written before
#' `Intercept`. model.matrix() orders columns by term, and the rewritten
#' formula keeps the other terms in their written order, so `assign`
#' says which columns those are. See rsv_intercept_fixed().
#'
#' @noRd
rsv_intercept_order <- function(X, pos) {
  asg <- attr(X, "assign")
  contr <- attr(X, "contrasts")
  j <- match("(Intercept)", colnames(X))
  if (pos < 1L || is.na(j) || is.null(asg)) return(X)
  before <- setdiff(which(asg >= 1L & asg <= pos), j)
  ord <- c(before, j, setdiff(seq_len(ncol(X)), c(before, j)))
  out <- X[, ord, drop = FALSE]
  attr(out, "assign") <- asg[ord]
  attr(out, "contrasts") <- contr
  out
}

#' brms's deprecated lower-case `intercept` in a formula without an
#' intercept is a data column of ones (`data_rsv_intercept()`), filled
#' in here, and in newdata by `pred_design()`. A column the data already
#' carry must be all ones, as brms requires.
#'
#' @noRd
rsv_lower_fill <- function(spec, data) {
  lower <- any(vapply(spec$responses, function(r) {
    any(vapply(r$dpars, function(dp) isTRUE(dp[["rsv_lower"]]), NA))
  }, NA))
  if (!lower || is.environment(data) || !length(data)) return(data)
  x <- data[["intercept"]]
  if (!is.null(x) && (!(is.numeric(x) || is.logical(x)) || anyNA(x) ||
                        any(x != 1))) {
    frm_stop("Variable name 'intercept' is reserved in models without a ",
             "population-level intercept.", call. = FALSE)
  }
  data[["intercept"]] <- rep(1, NROW(data[[1L]]))
  data
}

#' Refuse a `0 + Intercept` model whose data carry an `Intercept` (or
#' `intercept`) column that is not all ones.
#'
#' brms fills both names with ones in such a model and refuses data that
#' say otherwise ("Variable name 'Intercept' is reserved in models
#' without a population-level intercept", `data_rsv_intercept()`), so a
#' column the user meant as a covariate is never silently replaced by
#' the intercept. frmtmb never reads the column; the refusal is kept so
#' that a model brms refuses is not quietly given a meaning here.
#'
#' @noRd
check_rsv_intercept_data <- function(spec, data) {
  rsv <- any(vapply(spec$responses, function(r) {
    any(vapply(r$dpars, function(dp) !is.null(dp[["rsv_intercept"]]), NA))
  }, NA))
  if (!rsv || is.environment(data)) return(invisible(NULL))
  for (v in intersect(c("Intercept", "intercept"), names(data))) {
    x <- data[[v]]
    if (!(is.numeric(x) || is.logical(x)) || anyNA(x) || any(x != 1)) {
      frm_stop("`data` has a column `", v, "` that is not all ones, and ",
               "the model writes 0 + Intercept, where `", v, "` is the ",
               "reserved name of the intercept's column of ones; brms ",
               "refuses it too. Rename the column", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Whether `v` is a variable of `data`: a column of a data frame or a
#' named list, or an object of an environment passed as data.
#'
#' @noRd
in_data_var <- function(v, data) {
  if (is.environment(data)) exists(v, envir = data) else v %in% names(data)
}

#' Refuse, by name, an addition-term variable that is not in `data`, as
#' brms's `validate_data()` refuses it ("can neither be found in 'data'
#' nor in 'data2'"). A value from the formula environment would be read
#' again by every prediction on newdata and every refit, and after
#' saveRDS() and readRDS() in another session it is missing or changed;
#' on the response side, as `trials(k)`, the change is silent. Function
#' calls stay allowed: only the free variables are checked.
#'
#' @noRd
check_aterm_data_vars <- function(resp, data) {
  for (nm_at in names(resp$aterms)) {
    a <- resp$aterms[[nm_at]]
    if (is.numeric(a) || is.logical(a) || is.character(a)) next
    miss <- Filter(function(v) !in_data_var(v, data), all.vars(a))
    if (!length(miss)) next
    v <- miss[[1L]]
    env <- resp$formula_env %||% globalenv()
    fn_hint <- if (is.function(tryCatch(get(v, envir = env),
                                        error = function(e) NULL))) {
      paste0(" (R finds only the function ", v, "() from the formula)")
    } else ""
    frm_stop("Addition term ", aterm_label(nm_at, a), " of response '",
             resp$resp_name, "' reads `", v, "`, which is not a column of ",
             "`data`", fn_hint, ". An addition term reads its variables ",
             "from the data alone, as brms does: a value from the ",
             "formula environment would be read again, possibly changed, ",
             "by predictions and refits. Put `", v, "` in the data",
             call. = FALSE)
  }
  invisible(NULL)
}

#' The variables of an expression that belong in the model frame when
#' the expression itself cannot be a frame column: a column of `data`,
#' or an object of the formula environment with one value per row. `a`
#' is the expression or the names of its variables.
#'
#' @noRd
expr_frame_vars <- function(a, data, env) {
  vars <- if (is.character(a)) a else all.vars(a)
  n <- if (is.data.frame(data)) nrow(data)
  env <- env %||% globalenv()
  Filter(function(v) {
    if (if (is.environment(data)) exists(v, envir = data)
        else v %in% names(data)) {
      return(TRUE)
    }
    x <- tryCatch(get(v, envir = env), error = function(e) NULL)
    if (is.function(x)) {
      # weights(t * 2) without a column t found base::t(), and the
      # arithmetic then failed without naming the variable
      frm_stop("The model uses `", v, "`, which is not a column of ",
               "`data`; R finds only the function ", v, "() from the ",
               "formula. Add the column to `data` or correct the name",
               call. = FALSE)
    }
    # an object that is not found goes to the frame so that the frame's
    # own check names it; a constant such as `k` in weights(wt * k) is
    # read when the term is evaluated, since it has no row to drop
    is.null(x) || (!is.null(n) && (is.atomic(x) || is.factor(x)) &&
                     NROW(x) == n)
  }, vars)
}

#' Refuse, by name, the variables stats::model.frame() would refuse in
#' its own words: a name that neither `data` nor the formula
#' environment holds, a list used as a variable, and an object from the
#' environment whose length is not the number of rows.
#'
#' The lookup is model.frame()'s: `data` first, then `env` and its
#' parents. An environment `data` is where model.frame() evaluates, so
#' there the parents of `data` are searched and `env` is not. Only a
#' whole term is tested for type and length, because a list or a scalar
#' inside a call such as `I(x / k)` is legitimate.
#'
#' @noRd
check_frame_variables <- function(rhs, data, env) {
  data_env <- is.environment(data)
  in_data <- function(v) {
    if (data_env) exists(v, envir = data) else v %in% names(data)
  }
  if ("." %in% all.vars(rhs)) {
    # frm() expands `.` against a data frame before the formula is
    # parsed (expand_dot_bform()), so one that reaches here had no
    # columns to stand for
    frm_stop("The formula has a `.`, which stands for the columns of ",
             "`data` that the formula does not otherwise use, and this ",
             "`data` has no columns to expand it into. Pass a data frame ",
             "as `data`, or write the predictors out, e.g. y ~ x1 + x2",
             call. = FALSE)
  }
  for (v in all.vars(rhs)) {
    if (!in_data(v) && (data_env || !exists(v, envir = env))) {
      # brms's reserved name reaches here only where it is not reserved,
      # so say where it is
      hint <- if (v %in% c("Intercept", "intercept")) {
        paste0(". `Intercept` is the reserved name of the intercept only ",
               "in a population-level formula without one, as in ",
               "y ~ 0 + Intercept + x; elsewhere it is an ordinary ",
               "variable. A group-level intercept is (1 | g)")
      } else ""
      frm_stop("The model uses `", v, "`, which is not a column of `data` ",
               "and not an object that R finds from the formula. Add the ",
               "column to `data` or correct the name", hint, call. = FALSE)
    }
  }
  leaves <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      c(leaves(e[[2L]]), leaves(e[[3L]]))
    } else if (is.name(e)) {
      as.character(e)
    }
  }
  n <- if (is.data.frame(data)) nrow(data)
  for (v in unique(leaves(rhs))) {
    from_data <- in_data(v)
    x <- if (!from_data) {
      get(v, envir = env)
    } else if (data_env) {
      get(v, envir = data)
    } else {
      data[[v]]
    }
    if (is.list(x)) {
      where <- if (from_data) "a column of `data`" else {
        "found from the formula"
      }
      frm_stop("`", v, "` is a list, ", where, ", and a model variable ",
               "must be a vector, a factor or a matrix", call. = FALSE)
    }
    if (!from_data && !is.null(n) && (is.atomic(x) || is.factor(x)) &&
          NROW(x) != n) {
      frm_stop("`", v, "` is not a column of `data`; the object R finds ",
               "from the formula has ", NROW(x), " rows and `data` has ", n,
               ". Add the column to `data` or correct the name",
               call. = FALSE)
    }
  }
  invisible(NULL)
}

#' The raw variables the model reads through a transform, such as `x` in
#' `poly(x, 2)` or `z` in `log(abs(z) + 1)`, on the rows of the model
#' frame. The model frame keeps the transformed columns only; brms's
#' keeps the variables, and `conditional_effects()` varies a variable,
#' not a basis matrix. Together with the model frame they are the data
#' a refit reads (`fit_refit_data()`), so `rhs` also carries what the
#' frame leaves out on purpose, such as the upper bound of an interval
#' `cens()`. A variable read only inside `offset()` is left out: the
#' offset has its own handling in the display. A data frame with no
#' columns when the model frame already holds every variable; `NULL`
#' when its rows cannot be matched to the data's.
#'
#' @noRd
frame_raw_vars <- function(mf, data, rhs, env = NULL) {
  n_data <- if (is.data.frame(data)) {
    nrow(data)
  } else if (is.list(data) && length(data)) {
    NROW(data[[1L]])
  }
  if (is.null(n_data)) return(NULL)
  rn_mf <- attr(mf, "row.names")
  none <- structure(list(), class = "data.frame", row.names = rn_mf)
  if (is.null(rhs)) return(none)
  seen <- new.env(parent = emptyenv())
  seen$off_only <- character(0)
  seen$other <- character(0)
  walk <- function(e, in_off) {
    if (is.name(e)) {
      nm <- as.character(e)
      if (in_off) {
        seen$off_only <- c(seen$off_only, nm)
      } else {
        seen$other <- c(seen$other, nm)
      }
    } else if (is.call(e)) {
      off <- in_off || identical(e[[1L]], as.name("offset"))
      for (a in as.list(e)[-1L]) walk(a, off)
    }
  }
  walk(rhs, FALSE)
  v <- setdiff(unique(seen$other), names(mf))
  # model.frame() names the rows of a list, a tibble or a data.table
  # 1 to n, as rownames() reads those of the last two
  rn_data <- if (is.data.frame(data)) {
    rownames(data)
  } else {
    as.character(seq_len(n_data))
  }
  rows <- match(rownames(mf), rn_data)
  if (anyNA(rows)) return(NULL)
  pick <- function(x) if (is.null(dim(x))) x[rows] else x[rows, , drop = FALSE]
  # a predictor keeps R's lookup in the formula environment, as lm()
  # does, so a variable found there, one value per
  # row of the data, is a raw variable as a column is; a function or a
  # constant of another length is not
  out <- list()
  for (w in v) {
    if (w %in% names(data)) {
      out[[w]] <- pick(data[[w]])
      next
    }
    if (is.null(env)) next
    x <- tryCatch(get(w, envir = env), error = function(e) NULL)
    if ((is.numeric(x) || is.factor(x) || is.character(x) ||
           is.logical(x)) && is.null(dim(x)) && length(x) == n_data) {
      out[[w]] <- x[rows]
    }
  }
  # built column by column: `[` on a data.table reads a column vector
  # differently, and setting row names on a tibble warns
  if (!length(out)) return(none)
  structure(out, class = "data.frame", row.names = rn_mf)
}

#' The rows a univariate `subset()` cut from the model frame, kept so
#' that a refit on the fit's data (`fit_refit_data(rows = "data")`)
#' sees every row the fit read, as brms's stored data does: `nobs()`
#' counts them. `NULL` without a cut. `keep` indexes the uncut frame's
#' rows the fit uses, `n` is their count, and `data` holds the others,
#' with the frame's columns and the raw variables.
#'
#' @noRd
subset_cut_data <- function(mf_uncut, keep, data, rhs, env) {
  if (is.null(mf_uncut) || is.null(keep)) return(NULL)
  out <- setdiff(seq_len(nrow(mf_uncut)), keep)
  if (!length(out)) return(NULL)
  cut <- mf_uncut[out, , drop = FALSE]
  raw <- frame_raw_vars(cut, data, rhs, env)
  if (is.null(raw)) return(NULL)
  cols <- as.list(cut)
  for (v in setdiff(names(raw), names(cols))) cols[[v]] <- raw[[v]]
  list(keep = keep, n = nrow(mf_uncut),
       data = structure(cols, class = "data.frame",
                        row.names = attr(cut, "row.names")))
}

#' The rows a fit's `na.action` removed, for a refit on the fit's own
#' rows, classed by the refit's `na.action`: `na.exclude` pads the
#' residuals and fitted values to the data's rows, `na.omit` does not.
#'
#' @noRd
refit_na_rows <- function(rows, na.action) {
  if (is.null(rows)) return(NULL)
  ex <- identical(na.action, stats::na.exclude) ||
    identical(na.action, "na.exclude")
  class(rows) <- if (ex) "exclude" else "omit"
  rows
}

#' The combined frame's right-hand side plus what a refit reads from the
#' data although the frame leaves it out: the upper bound of an interval
#' `cens()`, which may be `NA` on rows that are not intervals and so
#' cannot be a frame column without `na.action` dropping those rows.
#'
#' @noRd
raw_rhs <- function(spec, rhs) {
  for (r in spec$responses) {
    y2 <- r$aterms[["cens_y2"]]
    if (!is.language(y2)) next
    rhs <- if (is.null(rhs)) y2 else call("+", rhs, y2)
  }
  rhs
}

#' Turn a parsed spec plus data into the numeric `frmtmb_frame` the
#' objective is built from. This is the second and last stage of the
#' formula-to-design-matrix pipeline: `parse_spec()` reads the formulas,
#' `assemble_frame()` reads the data.
#'
#' It builds one combined model frame over every response, every dpar
#' variable and every addition-term variable, so `na.action` drops rows
#' from all of them together. It then evaluates the responses and the
#' addition terms, builds the fixed-effect design of each linear
#' predictor (dropping aliased columns the way `lm()` does), and turns
#' every random-effect, smooth, Gaussian-process, spatial, monotonic,
#' missing-data and category-specific term into a component. Components
#' sharing an `|ID|` key merge into one block, blocks are laid out in
#' the flat `b` and `theta` vectors, and each linear predictor gets a
#' sparse `Z` over the whole `b` vector.
#'
#' The returned object carries the designs (`linpreds`), the
#' random-effect blocks (`re_blocks`), the response and addition-term
#' values, the `par_template` with the MakeADFun `map`, and everything
#' prediction needs to reproduce the designs on newdata: terms,
#' xlevels, contrasts, frozen predvars, and the model frame itself.
#' Structural matrices (adjacency, precision, covariance, FEM triples)
#' resolve through `lookup_structural()`: data2 first, then data, then
#' the formula environment.
#'
#' `check_response = FALSE` is for the prior table and its validator
#' alone. brms's `get_prior()` and `validate_prior()` never read the
#' response's values, because no prior slot depends on them: they answer
#' for a binomial-type response whatever its trials say, and for a
#' `Beta()` response outside (0, 1) (`tests.priors.R`, "auxiliary
#' parameters", draws `rnorm()`). So the table skips the trials refusal
#' and `valid_y()`, except on an ordinal family, whose threshold count
#' is read off the response. A fit never passes it.
#'
#' `thres_pin` is for a refit INSIDE the package that reassembles the
#' frame from a subset or a replacement of the fitted data
#' (`influence()`). It carries the fitted model's ordinal threshold
#' counts and category labels, from `thres_pin_of_fit()`. A factor
#' response is recoded against the fitted categories first
#' (`thres_pin_recode()`), because `drop.unused.levels = TRUE` renumbers
#' them when a subset leaves a level empty; the count is then written
#' into the addition-term values as if `thres(x = )` had been in the
#' formula (`thres_pin_apply()`), so that a subset whose top category is
#' absent refits the FITTED model rather than a shorter one. A count the
#' user wrote wins over the pinned count, but not over the recoding.
#'
#' `predvar_map` is for refits from a fit's own rows: `influence()`,
#' and `update()` and `drop1()` through `frm()`. It is the fitted
#' frame's `predvar_map`, so that a data-dependent basis (`poly()`,
#' `ns()`, `scale()`) keeps the knots, coefficients or center the fit
#' computed from every row before `na.action`, instead of computing
#' them again from fewer rows. lme4's `influence.merMod()` keeps them
#' the same way, by refitting with `subset =`. The frame's column
#' names, and so the coefficient names, do not change.
#'
#' `refit_na_action` is the fitted frame's `na_action`, for a refit on
#' the fit's rows: those rows have no missing value left to drop, and
#' the refit pads its residuals and fitted values as the fit does.
#'
#' `smooth_map` is for `influence()`'s deletion refits: the fitted
#' frame's smooths by linear predictor (`smooth_map_of()`), so that an
#' `s(x)` term keeps the knots and the reparameterization the fit
#' computed from every row, as `predvar_map` keeps a `poly()` basis.
#' `gp_map` (`gp_map_of()`) does the same for a `gp()` term's scale: the
#' largest distance between its positions, and the approximate form's
#' center and boundary. `aterm_held` is the fitted frame's
#' `aterm_values`, for a family that builds data from the response
#' (`aterm_data`): the family gets what it built at the fit, as in
#' `refit()`, so a `cox()` baseline keeps its knots.
#'
#' @noRd
assemble_frame <- function(spec, data, na.action = stats::na.omit,
                           sparse_x = FALSE, data2 = list(),
                           check_response = TRUE, thres_pin = NULL,
                           drop_unused_levels = TRUE, predvar_map = NULL,
                           refit_na_action = NULL, smooth_map = NULL,
                           gp_map = NULL, aterm_held = NULL) {
  # a saved fit's family from a package this session lacks
  require_model_packages(spec)
  # every fit, refit and newdata frame passes here, whichever way its
  # family arrived (a bf() list built by hand skips as_frmtmb_family())
  for (resp in spec$responses) check_cdf_slot_name(resp$family)
  # `data = NULL` is not "no data": model.frame() falls back to the
  # formula environment and reports the first variable it cannot find
  # there ("object 'y' not found"), which sends the reader looking for a
  # typo in the formula rather than for the missing argument. A
  # data.frame, a tibble, a data.table and a plain named list all reach
  # model.frame() unchanged and are all supported.
  if (is.null(data)) {
    frm_stop("`data` is NULL: frm() needs the data frame holding the model ",
             "variables, e.g. frm(bf(y ~ x) + gaussian(), data = d)",
             call. = FALSE)
  }
  if (!is.data.frame(data) && !is.environment(data) &&
        !(is.list(data) && !is.null(names(data)))) {
    frm_stop("`data` must be a data frame holding the model variables, ",
             "not ", arg_desc(data), call. = FALSE)
  }
  data2 <- validate_data2(data2)
  # the variables the data supply, before the fill below adds one: a
  # refit reads a new variable only from data that still hold these
  # (refit_data_matches())
  data_names <- if (is.environment(data)) character(0) else names(data)
  data <- rsv_lower_fill(spec, data)
  check_nl_self_reference(spec, data)
  spec <- resolve_nl_dpar_refs(spec, data)
  spec <- drop_nl_lexical_datavars(spec, data)
  # One combined model frame holds every response, every variable of every
  # dpar of every response, and the aterm variables, so na.omit keeps rows
  # aligned. Responses go on the RHS of the frame formula (a multivariate
  # LHS is not a valid model.frame response) and are extracted by name.
  rhs_acc <- new.env(parent = emptyenv())
  rhs_acc$comb <- NULL
  # what each response adds, for subset()'s NA rule (R/subset.R)
  rhs_acc$resp <- list()
  add_part <- function(part) {
    rhs_acc$comb <- if (is.null(rhs_acc$comb)) part else
      call("+", rhs_acc$comb, part)
    rhs_acc$resp[[cur_resp]] <- if (is.null(rhs_acc$resp[[cur_resp]])) {
      part
    } else call("+", rhs_acc$resp[[cur_resp]], part)
  }
  subset_check_spec(spec, na.action)
  for (resp in spec$responses) {
    cur_resp <- resp$resp_name
    add_part(resp$resp_expr)
    for (dp in resp$dpars) {
      add_part(dpar_frame_rhs(dp))
      # an offset(log(time)) column alone leaves `time` out of the
      # frame, and the conditional-effects and emmeans grids are built
      # from the frame's columns, where brms's grid holds `time` itself
      for (v in expr_frame_vars(offset_vars(dp[["fixed"]]), data,
                                resp$formula_env)) {
        add_part(as.name(v))
      }
    }
    # the time and grouping variables of a residual correlation term
    # live on the RESPONSE (the term is not part of any dpar's design),
    # so they are added here rather than in dpar_frame_rhs()
    for (v in c(all.vars(resp$autocor$time_expr),
                all.vars(resp$autocor$gr_expr))) {
      add_part(as.name(v))
    }
    # a structured family's own frame variables (a class grouping, the
    # time and grouping variables that define an HMM's sequences)
    # belong to the RESPONSE and to no dpar's design
    for (ex in structure_frame_vars(resp$family)) add_part(ex)
    for (nm_at in names(resp$aterms)) {
      # literal constants (e.g. trials(10)) are not frame variables, and
      # interval bounds (cens_y2) may be NA on non-interval rows, so they
      # stay out of the na.omit frame (brms#1070)
      a <- resp$aterms[[nm_at]]
      if (nm_at == "cens_y2" || is.numeric(a) || is.logical(a)) next
      # brms evaluates an addition term's expression on the data rows
      # (get_ad_values()), so `weights(wt * 2)` is `wt` times 2. Only
      # its variables enter the frame, never the expression: in a
      # formula `wt * 2` is an interaction and `s / 2` a nesting, and a
      # summary such as `min(y)` has one value where a frame column
      # needs one per row. A variable that is not a column of `data` is
      # refused below (check_aterm_data_vars())
      for (v in all.vars(a)) {
        if (in_data_var(v, data)) add_part(as.name(v))
      }
    }
  }
  rhs_comb <- rhs_acc$comb
  rhs_resp <- rhs_acc$resp
  # Whether a family takes se() is a fact about the formula, and brms
  # refuses it from the formula alone, so a missing se() column must not
  # hide that refusal behind "not a column of data". Only then is it
  # raised here: with the column present the order is the one below, in
  # which a structured family's own refusal of se() speaks first
  # (frmtmb.latent's hmm() says why it cannot take the term).
  for (resp in spec$responses) {
    se_expr <- resp$aterms[["se"]]
    if (!is.null(se_expr) &&
          !all(vapply(all.vars(se_expr), function(v) {
            v %in% names(data) ||
              exists(v, envir = resp$formula_env %||% globalenv())
          }, NA))) {
      check_se_declared(resp)
    }
    check_cs_in_bar(resp)
    check_aterm_data_vars(resp, data)
  }
  env <- spec$responses[[1]]$formula_env
  fr_formula <- stats::as.formula(call("~", rhs_comb), env = env)
  if (length(predvar_map)) {
    # model.frame() evaluates a terms object's predvars, and names the
    # columns after its variables
    fr_formula <- patch_predvars(stats::terms(fr_formula), predvar_map)
  }
  check_frame_variables(rhs_comb, data, env)
  check_rsv_intercept_data(spec, data)
  # x | mi() responses may carry NAs (they become latent parameters);
  # rows are dropped only for NAs in every OTHER variable. A structured
  # family that declares `keep_na` reads the NAs itself and takes the
  # same exemption: an hmm() NA is a time point the chain passes through
  # without emitting, and an lca(na.rm = FALSE) NA masks one item out of
  # that subject's likelihood. Either way the row must survive, because
  # dropping it changes the estimand rather than the sample.
  mi_cols <- vapply(
    Filter(function(r) {
      isTRUE(r$aterms[["mi"]]) ||
        isTRUE(fam_structure(r$family)[["keep_na"]])
    }, spec$responses),
    function(r) deparse1(r$resp_expr), ""
  )
  has_sub <- spec_has_subset(spec)
  if (length(mi_cols) || has_sub) {
    mf <- stats::model.frame(fr_formula, data = data,
                             drop.unused.levels = drop_unused_levels,
                             na.action = stats::na.pass)
    bad <- if (has_sub) {
      # brms's na_omit(): an NA is harmless on a row that every
      # response using the variable leaves out
      subset_na_rows(spec, mf, lapply(rhs_resp, frame_rhs_columns), mi_cols)
    } else {
      Reduce(`|`, lapply(setdiff(names(mf), mi_cols), function(cn) {
        v <- mf[[cn]]
        if (is.matrix(v)) rowSums(is.na(v)) > 0 else is.na(v)
      }), rep(FALSE, nrow(mf)))
    }
    if (any(bad)) {
      dropped <- which(bad)
      mf <- mf[!bad, , drop = FALSE]
      attr(mf, "na.action") <- structure(
        dropped,
        class = if (identical(na.action, stats::na.exclude)) "exclude"
                else "omit"
      )
    }
  } else {
    mf <- stats::model.frame(fr_formula, data = data,
                             drop.unused.levels = drop_unused_levels,
                             na.action = na.action)
  }
  # Dropping rows changes the estimand and the n every later standard
  # error is built on, so the loss is reported instead of being inferred
  # from nobs(). One message per fit; suppressMessages() silences it.
  n_dropped <- length(attr(mf, "na.action"))
  if (n_dropped > 0L) {
    frm_message(n_dropped, if (n_dropped == 1L) " row" else " rows",
                " removed because of missing values (na.action)")
  }
  n <- nrow(mf)
  if (n == 0L) {
    # zero rows in and zero rows left are different faults, and the
    # generic "after removing NAs" wording sends the second one hunting
    # for missing values that were never there
    frm_stop(if (n_dropped > 0L) {
               "No complete observations after removing NAs"
             } else {
               "`data` has no rows; nothing to fit"
             }, call. = FALSE)
  }
  # subset(): the rows each response uses. A univariate model has one
  # set of rows, so the frame itself is cut to them and every later
  # stage sees an ordinary frame.
  sub_rows <- if (has_sub) subset_rows_of(spec, mf) else list()
  # brms's nobs(): the rows of the data, before any subset() cut
  n_data <- nrow(mf)
  uni_rows <- NULL
  mf_uncut <- NULL
  if (has_sub && length(spec$responses) == 1L) {
    uni_rows <- sub_rows[[1L]]
    mf_uncut <- mf
    mf <- frame_rows(mf, uni_rows)
    n <- nrow(mf)
    sub_rows <- list()
  }
  if (!has_sub && anyNA(mf[setdiff(names(mf), mi_cols)])) {
    frm_stop("NA values remain in the model variables after applying ",
             "na.action; use na.omit (default) or na.exclude", call. = FALSE)
  }
  report_datetime_columns(mf, exclude = nonpredictor_frame_vars(spec))
  # freeze data-dependent bases: map deparsed variable -> predvar call
  predvar_map <- local({
    tt_all <- attr(mf, "terms")
    vars <- as.list(attr(tt_all, "variables"))[-1]
    pv <- as.list(attr(tt_all, "predvars") %||%
                    attr(tt_all, "variables"))[-1]
    stats::setNames(pv, vapply(vars, deparse1, ""))
  })

  y <- list()
  y_levels <- list()
  aterm_values <- list()
  extras <- list()
  extra_map <- list()  # per response: family extra name -> template name
  mi_map <- list()   # per mi() response: missing rows + miss indices
  n_miss <- 0L
  miss_init <- numeric(0)
  blocks <- list()   # per response: the structured family's data block
  autocor <- list()  # per response: R-side residual correlation block
  n_thetaac <- 0L
  latent_terms <- list()
  index_vals <- list()   # per index() response: its rows' index values
  mf_all <- mf
  n_all <- n
  for (resp in spec$responses) {
    # a subset() response sees only its own rows from here on
    mf <- frame_rows(mf_all, sub_rows[[resp$resp_name]])
    n <- nrow(mf)
    if (!is.null(resp$aterms[["index"]])) {
      index_vals[[resp$resp_name]] <- index_eval(resp, mf)
    }
    # A name that is both a nonlinear parameter and a data column is
    # ambiguous, and the nonlinear body resolves it to the PARAMETER,
    # silently ignoring the column - the fit runs and reports numbers
    # for a model the user did not write. Refuse rather than document a
    # precedence nobody would remember. [brms#391, #734]
    if (length(resp$nlpars)) {
      clash <- intersect(resp$nlpars, names(data))
      if (length(clash)) {
        frm_stop("Nonlinear parameter(s) ",
                 paste0("'", clash, "'", collapse = ", "),
                 " also name columns of the data. The nonlinear formula ",
                 "would use the parameter and ignore the column; rename ",
                 "one of them", call. = FALSE)
      }
    }
    yv0 <- extract_y(resp, mf)
    lv0 <- attr(yv0, "y_levels")
    attr(yv0, "y_levels") <- NULL   # nothing on the tape carries labels
    bin_lv <- attr(yv0, "bin_levels")
    attr(yv0, "bin_levels") <- NULL
    if (!is.null(bin_lv) && is.null(resp$family[["bin_levels"]])) {
      # brms stores the coding with the fit (frame$basis$resp_levels), so
      # a refit on a subset holding one of the two values, and a response
      # read from newdata, are coded as the fit was; the family is what
      # the fit's spec carries to both
      resp$family[["bin_levels"]] <- bin_lv
      spec$responses[[resp$resp_name]] <- resp
    }
    # FIRST, before anything reads the codes: a refit inside the package
    # codes its response against the FITTED model's categories, because
    # `drop.unused.levels = TRUE` above renumbers them when a subset
    # leaves a level empty
    rc <- thres_pin_recode(thres_pin, resp, yv0, lv0)
    y_levels[[resp$resp_name]] <- rc$levels
    y[[resp$resp_name]] <- rc$y
    at_names <- setdiff(names(resp$aterms),
                        c("cens_y2", "se_sigma", "mi", row_aterms))
    codes_acc <- new.env(parent = emptyenv())
    codes_acc$tab <- list()
    av <- stats::setNames(lapply(at_names, function(nm_at) {
      a <- resp$aterms[[nm_at]]
      v <- mf[[deparse1(a)]]
      if (is.null(v)) {
        v <- eval(a, mf, resp$formula_env)
        # brms recycles a single value, as in trunc(lb = min(y) - 1); a
        # literal such as trunc(lb = -5) stays one value, as it always has
        if (is.call(a) && length(all.vars(a))) {
          if (length(v) == 1L) v <- rep(v, n)
          if (anyNA(v)) {
            # the variables are complete by here, so the expression made
            # the NA; brms refuses it at standata(), and a row dropped
            # for it would change the sample in silence
            frm_stop("Addition term ", aterm_label(nm_at, a), " of ",
                     "response '", resp$resp_name, "' is NA on ",
                     sum(is.na(v)), " of ", n, " rows, where its ",
                     "variables are not. Give every row a value",
                     call. = FALSE)
          }
          if (!is.matrix(v) && length(v) != n) {
            frm_stop("Addition term ", aterm_label(nm_at, a), " of ",
                     "response '", resp$resp_name, "' has ", length(v),
                     " values where the data have ", n, " rows; it takes ",
                     "one value per row, or a single value", call. = FALSE)
          }
        }
      }
      if (nm_at == "cens") return(decode_cens(v))
      if (nm_at == "thres_gr") return(thres_group_codes(v))
      # a registered term brings its own coercion, which is the point of
      # registering one: the spelling a literature uses (a factor, a
      # two-level character) becomes the numbers the density indexes
      reg_at <- registered_aterm_of(nm_at)
      # a refit codes a term as the fit coded it, whatever levels its
      # rows hold (a subset may hold one of a dec() factor's two)
      tab <- resp[["aterm_codes"]][[nm_at]]
      if (!is.null(tab) && aterm_is_labelled(v)) {
        return(aterm_code_lookup(v, tab, aterm_label(nm_at, a)))
      }
      raw <- v
      v <- if (is.null(reg_at)) as.numeric(v) else reg_at$coerce(v)
      if (!is.numeric(v)) {
        frm_stop("The coercion registered for `", reg_at$name,
                 "()` returned ", arg_desc(v), "; an addition term's value ",
                 "is baked into the tape as data and must be numeric",
                 call. = FALSE)
      }
      if (aterm_level_coded(raw, reg_at)) {
        codes_acc$tab[[nm_at]] <- aterm_code_table(raw, v)
      }
      as.numeric(v)
    }), at_names)
    codes_new <- codes_acc$tab
    if (length(codes_new) && is.null(resp[["aterm_codes"]])) {
      # newdata and refits are coded against these, as a bernoulli
      # response is against its bin_levels
      resp[["aterm_codes"]] <- codes_new
      spec$responses[[resp$resp_name]] <- resp
    }
    if (!is.null(resp$aterms[["se_sigma"]])) {
      av[["se_sigma"]] <- resp$aterms[["se_sigma"]]   # logical flag, not data
    }
    # before every guard and before family_finalize(), which is what
    # reads the count: an in-package refit's threshold count comes from
    # the fitted model, never from the refit's own response
    av <- thres_pin_apply(thres_pin, resp, av)
    if (check_response) check_trials_given(resp, av)
    # Before EVERY other guard, including the structured one, because
    # each of them is handed `av`: a declared term that is absent leaves
    # a hole in it, and a hole reads as NULL rather than as an error.
    # The failure this replaces is silent - NULL in the density's
    # arithmetic gives numeric(0), the log-likelihood sums over nothing,
    # and the fit RETURNS, with a log-likelihood of zero.
    have_at <- unique(c(names(av), names(resp$aterms)))
    # Each group is a set of spellings the density reads ANY of, and a
    # plain character vector makes every entry a group of one, so the
    # conjunction the argument has always meant is unchanged.
    miss_at <- Filter(
      function(g) !any(g %in% have_at),
      required_aterm_groups(resp$family[["required_aterms"]]))
    # Plain requirements first, so a message carrying both reads
    # "`vreal1`, one of `dec` or `vint1`" rather than trailing a bare
    # name off the end of a choice. A message of plain ones only is
    # unaffected, which is what every family declaring the old spelling
    # gets.
    miss_at <- miss_at[order(lengths(miss_at) > 1L)]
    if (length(miss_at)) {
      needs <- vapply(miss_at, function(g) {
        if (length(g) == 1L) paste0("`", g, "`")
        else paste0("one of ", paste0("`", g, "`", collapse = " or "))
      }, "")
      # The example writes the FIRST alternative of each unmet group.
      # Which others there are is in the sentence above it; a formula
      # has to pick one spelling to be a formula at all.
      spell <- vapply(miss_at, function(g) aterm_spelling(g[[1L]]), "")
      frm_stop(resp$family[["family"]], ": the density needs ",
               paste(needs, collapse = ", "),
               ", which nothing on this response supplies. Write the ",
               "addition term: ", resp$resp_name, " | ",
               paste(spell, collapse = " + "),
               " ~ ...", call. = FALSE,
               package = frm_family_package(resp$family))
    }
    # The same declaration read the other way round: the check above
    # asks whether the datum arrived, this one whether two spellings of
    # it arrived together. An allow-list cannot catch that, because both
    # spellings are legitimately on it.
    check_exclusive_aterms_supplied(resp, av)
    # before the generic aterm guards, so a structured response is
    # refused for the shape of its likelihood rather than for its
    # family's missing CDF further down
    st_ <- fam_structure(resp$family)
    if (!is.null(st_[["check_spec"]])) st_[["check_spec"]](resp, spec, av)
    if (any(c("thres", "thres_gr") %in% names(resp$aterms)) &&
          !identical(resp$family[["type"]], "ordinal")) {
      # brms's own sentence: the term is refused for any family without
      # thresholds, and a custom family that declares no allow-list
      # would otherwise read nothing and fit as if it were absent
      frm_stop("thres() is not a valid addition term for family '",
               resp$family[["family"]], "': it sets the number of ",
               "thresholds of an ordinal family, and this family has ",
               "none. The ordinal families are cumulative(), sratio(), ",
               "cratio() and acat()", call. = FALSE)
    }
    if (isTRUE(resp$aterms[["mi"]])) {
      # brms's own sentence. The families that take the term declare it
      # (brms's list: the continuous families with one density on the
      # line, the half line or the unit interval)
      if (!"mi" %in% accepted_aterm_names(resp$family)) {
        frm_stop("Argument 'mi' is not supported for family '",
                 resp$family[["family"]], "', as in brms: a missing value ",
                 "of the response is a latent parameter here, so the family ",
                 "needs a continuous density it can be integrated over. A ",
                 "family of your own declares it with ",
                 "frmtmb_family(accepts_aterms = )", call. = FALSE)
      }
      mi_chart <- resp$family[["mi_chart"]] %||% "identity"
      if (spec$rescor) {
        frm_stop("mi() cannot be combined with rescor = TRUE", call. = FALSE)
      }
      yv <- y[[resp$resp_name]]
      if (is.matrix(yv)) {
        frm_stop("mi() responses must be numeric vectors", call. = FALSE)
      }
      if (all(is.na(yv))) {
        frm_stop("mi(): the response `", resp$resp_name, "` has no observed ",
                 "value, so the family's parameters have no data",
                 call. = FALSE)
      }
      # with nothing latent the term asks for nothing these two conflict
      # with; brms keeps every draw there
      if (anyNA(yv) || !is.null(av[["mi_sd"]])) {
        if ("cens" %in% names(resp$aterms)) {
          # brms 2.23.0 builds this and reads no latent value: its density
          # is taken at the data, where a missing value is Inf
          frm_stop("mi() cannot be combined with cens() on the same response ",
                   "when a value is latent: a missing value's own censoring ",
                   "code has no meaning, and brms 2.24.0's program for this ",
                   "pair takes the density at the placeholder of the missing ",
                   "value, not at the latent one, so there is no model to ",
                   "match", call. = FALSE)
        }
        if (any(c("trunc_lb", "trunc_ub") %in% names(resp$aterms))) {
          frm_stop("mi() cannot be combined with trunc() on the same response ",
                   "when a value is latent, yet: a missing value would need ",
                   "a chart inside the truncation window of its row. brms ",
                   "2.24.0 fits this pair", call. = FALSE)
        }
      }
      if (!is.null(av[["mi_sd"]])) {
        # measurement error (brms me()): every true value is latent;
        # observed values get a N(latent, sd) term in the objective
        if (any(av[["mi_sd"]] <= 0)) {
          frm_stop("mi(sd): measurement SDs must be positive", call. = FALSE)
        }
        obs <- which(!is.na(yv))
        if (!length(obs)) {
          frm_stop("mi(sd): the response has no observed values",
                   call. = FALSE)
        }
        rows <- seq_along(yv)
        mi_map[[resp$resp_name]] <- list(
          rows = rows, idx = n_miss + rows,
          se = av[["mi_sd"]], obs = obs, chart = mi_chart,
          no_laplace = resp$family[["mi_no_laplace"]]
        )
        n_miss <- n_miss + length(rows)
        miss_init <- c(miss_init,
                       mi_chart_fun(ifelse(is.na(yv), mean(yv[obs]), yv),
                                    mi_chart))
        yv[is.na(yv)] <- mi_placeholder(yv[obs])
        y[[resp$resp_name]] <- yv
      } else {
        rows <- which(is.na(yv))
        if (length(rows)) {
          mi_map[[resp$resp_name]] <- list(rows = rows,
                                           idx = n_miss + seq_along(rows),
                                           chart = mi_chart,
                                           no_laplace = resp$family[[
                                             "mi_no_laplace"]])
          n_miss <- n_miss + length(rows)
          miss_init <- c(miss_init,
                         rep(mi_chart_fun(mean(yv[-rows]), mi_chart),
                             length(rows)))
          yv[rows] <- mi_placeholder(yv[-rows])
          y[[resp$resp_name]] <- yv
        }
      }
    }
    if (!is.null(resp$aterms[["cens_y2"]])) {
      v <- as.numeric(eval(resp$aterms[["cens_y2"]], data, resp$formula_env))
      nd_ <- if (is.data.frame(data)) nrow(data) else if (is.list(data)) {
        NROW(data[[1L]])
      }
      if (!is.null(nd_) && length(v) != nd_) {
        # brms: "Argument 'y2' needs to have length equal to the number
        # of data rows"; it is not recycled, unlike the censoring code
        frm_stop("cens(", deparse1(resp$aterms[["cens"]]), ", ",
                 deparse1(resp$aterms[["cens_y2"]]), "): the interval ",
                 "upper bound has ", length(v), " value(s) where the data ",
                 "have ", nd_, " rows. It takes one value per row, as ",
                 "brms requires", call. = FALSE)
      }
      if (!is.null(attr(mf, "na.action"))) {
        v <- v[-attr(mf, "na.action")]
      }
      # the rows this response reads, under subset()
      rows_ <- sub_rows[[resp$resp_name]] %||% uni_rows
      if (!is.null(rows_)) v <- v[rows_]
      av[["cens_y2"]] <- v
    }
    for (vn in grep("^vint", names(av), value = TRUE)) {
      if (any(av[[vn]] != round(av[[vn]]))) {
        frm_stop(vn, " values must be integers (use vreal() for reals)",
                 call. = FALSE)
      }
    }
    if (!is.null(av[["rate"]]) && (anyNA(av[["rate"]]) ||
                                     any(av[["rate"]] <= 0))) {
      # brms's own check, "Rate denomiators should be positive": the
      # exposure enters as log(denom)
      frm_stop("rate(", deparse1(resp$aterms[["rate"]]), "): rate ",
               "denominators should be positive", call. = FALSE)
    }
    if (!is.null(av[["weights"]])) {
      if (any(av[["weights"]] < 0)) {
        frm_stop("weights() must be non-negative", call. = FALSE)
      }
      if (spec$rescor) {
        frm_stop("weights() cannot be combined with rescor = TRUE",
                 call. = FALSE)
      }
    }
    # the joint-gaussian rescor likelihood has no censoring,
    # truncation, or known-se machinery; without this guard those
    # terms were silently dropped (wrong likelihood, no warning)
    if (spec$rescor &&
        (!is.null(av[["cens"]]) || !is.null(av[["trunc_lb"]]) ||
         !is.null(av[["trunc_ub"]]) || !is.null(av[["se"]]))) {
      frm_stop("cens()/trunc()/se() cannot be combined with rescor = TRUE",
               call. = FALSE)
    }
    if (!is.null(av[["cens"]]) || !is.null(av[["trunc_lb"]]) ||
        !is.null(av[["trunc_ub"]])) {
      # A family that declares only `lccdf` scores a RIGHT-censored row
      # exactly and has nothing to say about a left bound, so it is
      # admitted for right censoring alone. Everything else here still
      # needs `cdf`.
      right_only <- is.null(av[["trunc_lb"]]) && is.null(av[["trunc_ub"]]) &&
        !is.null(av[["cens"]]) && all(av[["cens"]] %in% c(0, 1))
      if (is.null(fam_cdf_slot(resp$family)) &&
          !(right_only && !is.null(resp$family[["lccdf"]]))) {
        # the families that have one are a registry query, not a list
        # this message has to keep current; it names the term the model
        # used
        term <- if (is.null(av[["cens"]])) "trunc()" else "cens()"
        frm_stop("cens()/trunc() need a family with a CDF, and '",
                 resp$family[["family"]], "' supplies none; ",
                 "frm_compat(\"", term, "\") lists the families that do. A ",
                 "family supplies one through the cdf argument of ",
                 "frmtmb_family(), and a family that only ever sees RIGHT ",
                 "censoring may supply the log survivor function through ",
                 "lccdf instead", call. = FALSE,
                 package = frm_family_package(resp$family))
      }
      if (!is.null(resp$family[["mix"]]) &&
            (!is.null(av[["trunc_lb"]]) || !is.null(av[["trunc_ub"]]))) {
        # the tails above would truncate the mixture as one density, a
        # different model from brms's, which truncates each component
        # and then mixes them
        frm_stop("trunc() on a mixture() is not available: brms 2.24.0 ",
                 "truncates each component and then mixes them, and frmtmb ",
                 "has no per-component window in its density", call. = FALSE)
      }
      if (!is.null(resp$family[["mix_groups"]]) && !is.null(av[["cens"]])) {
        # a class is read off the whole group, whose density is summed
        # before the mixing and has no censored row
        frm_stop("cens() on a group-level mixture(groups = ) is not ",
                 "available", call. = FALSE)
      }
      # brms's own two checks. A response outside its window is a row the
      # truncated likelihood says could not have been observed; scored
      # anyway it is a density divided by a window it lies outside, and
      # on a hurdle family the zeros below trunc(lb = 1) drove hu to one
      # and the fit to a NaN gradient instead of a refusal
      if (!is.null(av[["trunc_lb"]]) || !is.null(av[["trunc_ub"]])) {
        lbv <- av[["trunc_lb"]] %||% -Inf
        ubv <- av[["trunc_ub"]] %||% Inf
        if (any(lbv >= ubv)) {
          frm_stop("Truncation bounds are invalid: lb >= ub", call. = FALSE)
        }
        yv <- y[[resp$resp_name]]
        if (isTRUE(any(yv < lbv | yv > ubv))) {
          frm_stop("Some responses are outside of the truncation bounds: ",
                   sum(yv < lbv | yv > ubv, na.rm = TRUE), " of ",
                   length(yv), " rows", call. = FALSE)
        }
      }
      if (!is.null(av[["cens"]]) && !all(av[["cens"]] %in% c(-1, 0, 1, 2))) {
        frm_stop("cens() codes must be -1 (left), 0 (observed), 1 (right), ",
                 "or 2 (interval), or the matching names \"left\", \"none\", ",
                 "\"right\", \"interval\"; got: ",
                 paste(unique(av[["cens"]][!av[["cens"]] %in% c(-1, 0, 1, 2)]),
                       collapse = ", "), call. = FALSE)
      }
      # A discrete bound is read on the integer lattice, as brms reads
      # it: right censoring at k is P(Y > k) = 1 - F(k), an interval is
      # P(k < Y <= k2), and trunc(lb = k) is P(Y >= k) through F(k - 1).
      # A fractional bound is refused here, as brms's Stan data declares
      # an integer response's bounds integer. A fractional trunc() bound
      # in newdata admits the counts inside it (trunc_edges()).
      if (identical(resp$family[["type"]], "discrete")) {
        yv <- y[[resp$resp_name]]
        edges <- c(if (!is.null(av[["cens"]])) {
                     c(yv[av[["cens"]] != 0],
                       if (!is.null(av[["cens_y2"]])) {
                         av[["cens_y2"]][av[["cens"]] == 2]
                       })
                   },
                   av[["trunc_lb"]], av[["trunc_ub"]])
        edges <- edges[is.finite(edges)]
        if (length(edges) && any(edges != round(edges))) {
          frm_stop("cens() and trunc() on a discrete family read every ",
                   "bound as a count, so a bound must be a whole number; ",
                   "got ",
                   paste(utils::head(unique(edges[edges != round(edges)]), 3),
                         collapse = ", "), call. = FALSE)
        }
        # a count out of n trials has nothing above n, so a row censored
        # right (or the bottom of an interval) at its trials is an event
        # of probability zero. brms 2.23.0 accepts it, its log density is
        # -Inf, and no draw is made; here it is
        # refused by name instead of fitted at -Inf
        tr <- av[["trials"]]
        if (!is.null(av[["cens"]]) && !is.null(tr)) {
          top <- av[["cens"]] %in% c(1, 2) & yv >= rep_len(tr, length(yv))
          if (any(top, na.rm = TRUE)) {
            frm_stop("cens(): ", sum(top, na.rm = TRUE), " right- or ",
                     "interval-censored row(s) lie at or above their ",
                     "trials. A count out of n trials cannot exceed n, so ",
                     "the event Y > y has probability zero there and the ",
                     "likelihood would be -Inf, as it is in brms. A row ",
                     "recorded at its trials is an observed count (code 0)",
                     call. = FALSE)
          }
        }
      }
      if (!is.null(av[["cens"]]) && any(av[["cens"]] == 2)) {
        i2 <- av[["cens"]] == 2
        if (is.null(av[["cens_y2"]])) {
          frm_stop("Interval censoring (code 2) needs upper bounds: ",
                   "cens(c, y2)", call. = FALSE)
        }
        if (anyNA(av[["cens_y2"]][i2])) {
          frm_stop("cens() upper bounds must not be NA on interval-censored ",
                   "rows", call. = FALSE)
        }
        yv <- y[[resp$resp_name]]
        # an interval (y, y2] whose ends agree is an event of probability
        # zero, on a count as on a continuous response
        if (any(av[["cens_y2"]][i2] <= yv[i2])) {
          frm_stop("Interval upper bounds (y2) must exceed the lower bounds ",
                   "(the response)", call. = FALSE)
        }
        # NA bounds on non-interval rows are legal and unused; make them
        # harmless for the taped CDF evaluation
        av[["cens_y2"]][!i2 | is.na(av[["cens_y2"]])] <-
          yv[!i2 | is.na(av[["cens_y2"]])]
      }
    }
    if (!is.null(av[["se"]])) {
      check_se_declared(resp)
      if (any(av[["se"]] <= 0)) {
        frm_stop("se() values must be positive", call. = FALSE)
      }
    }
    # cbind(successes, failures) reaches here already rewritten to
    # successes + trials(successes + failures); a fractional failure
    # count would otherwise surface as the generic "response must be
    # integer counts in [0, trials]" message, which names neither
    # column. [glmmTMB#1319]
    if (isTRUE(resp$cbind_resp)) {
      fails <- av[["trials"]] - y[[resp$resp_name]]
      if (any(fails < 0) || any(fails != round(fails))) {
        frm_stop("cbind(successes, failures): the failure column must hold ",
                 "non-negative integer counts", call. = FALSE)
      }
    }
    # glm/glmer compatibility: a proportion response with trials()
    # becomes integer counts before validation
    if (resp$family[["family"]] %in% c("binomial", "beta_binomial") &&
        !is.null(av[["trials"]])) {
      yv <- y[[resp$resp_name]]
      if (is.numeric(yv) && !is.matrix(yv) && any(yv != round(yv))) {
        yc <- yv * av[["trials"]]
        if (max(abs(yc - round(yc))) > 1e-6) {
          frm_stop(resp$family[["family"]], ": a proportion response times ",
                   "trials() must give integer counts", call. = FALSE,
                   package = frm_family_package(resp$family))
        }
        y[[resp$resp_name]] <- round(yc)
      }
    }
    # A structured family assembles its own data block here, once, with
    # the response coerced and the random-effect blocks not yet built.
    # `block[["y"]]` is how a family that keeps NA rows substitutes the
    # masked placeholder every later stage sees.
    if (!is.null(st_[["frame_block"]])) {
      blk <- st_[["frame_block"]](resp, spec, av, mf,
                                  y[[resp$resp_name]], n)
      if (!is.null(blk[["y"]])) y[[resp$resp_name]] <- blk[["y"]]
      blocks[[resp$resp_name]] <- blk
    }
    # The reserved names a factorization slot rests on, checked where a
    # refusal can still name the family and the response rather than
    # surfacing as a length mismatch inside the correction.
    check_structure_block(st_, blocks[[resp$resp_name]], resp$family,
                          resp$resp_name, n)
    if (!is.null(resp$autocor)) {
      ac <- check_autocor_response(resp, spec, av, y[[resp$resp_name]])
      if (isTRUE(ac[["latent"]])) {
        # brms's latent residual on a family with no residual: a field of
        # the mu predictor, built in the component loop below, and not a
        # term that replaces the response's density
        ac[["on_response"]] <- latres_on_response(resp$family, av)
        ac[["mu_range"]] <- latres_mu_range(resp$family,
                                            ac[["on_response"]])
        ac[["block_label"]] <- if (length(spec$responses) > 1L) {
          paste0(resp$resp_name, " ", ac[["label"]])
        } else ac[["label"]]
        latent_terms[[resp$resp_name]] <- autocor_block(
          ac, resp$resp_name, mf, resp$formula_env, n)
      } else {
        ac <- if (autocor_is_seam(ac)) {
          autocor_seam_block(
            ac, resp$resp_name,
            autocor_seam_rows(ac, nrow(data), mf_uncut %||% mf, uni_rows,
                              sub_rows, n),
            nrow(data), local({
              env_ <- resp$formula_env
              function(expr, what) {
                lookup_structural(expr, data2, data, env_, what)
              }
            }))
        } else {
          autocor_block(ac, resp$resp_name, mf, resp$formula_env, n)
        }
        ac[["theta_idx"]] <- n_thetaac + seq_len(ac[["npar"]])
        ac[["block_label"]] <- if (length(spec$responses) > 1L) {
          paste0(resp$resp_name, " ", ac[["label"]])
        } else ac[["label"]]
        ac[["student"]] <- identical(resp$family[["family"]], "student")
        n_thetaac <- n_thetaac + ac[["npar"]]
        autocor[[resp$resp_name]] <- ac
      }
    }
    # the prior table skips the response check (check_response = FALSE),
    # except on an ordinal family, whose threshold rows are counted from
    # the response: brms's extract_nthres() refuses there too, "Could
    # not extract the number of thresholds"
    if (!is.null(resp$family[["valid_y"]]) &&
          (check_response || identical(resp$family[["type"]], "ordinal"))) {
      resp$family[["valid_y"]](y[[resp$resp_name]], av)
    }
    # The allow-list, LAST of the addition-term guards and after
    # valid_y, so that a family refusing a term in its own words still
    # gets to say them: this one has only the declaration to go on.
    # What it catches is what nothing else does - a term the density
    # never reads and the core never acts on, parsed, stored on the
    # fit, and silently ignored.
    check_accepted_aterms(resp, av)
    # A family that is not fully determined until the response is in
    # hand - a link bounded above by min(y), a default only the data can
    # supply - gets its one chance here, after the response is coerced
    # and checked and before any link function has run. The order is
    # documented in ?frmtmb_family, because an extension that derives a
    # link this way is betting on it. Whatever comes back becomes the
    # family every later stage reads, so the per-dpar link copies the
    # parse made from the ORIGINAL family are refreshed with it.
    if (!is.null(resp$family[["family_finalize"]])) {
      fam_fin <- resp$family[["family_finalize"]](resp$family,
                                             y[[resp$resp_name]], av)
      if (!inherits(fam_fin, "frmtmb_family")) {
        frm_stop(resp$family[["family"]], ": family_finalize() must return a ",
                 "family object, not ", arg_desc(fam_fin),
                 ". Modify the family it is given and return it",
                 call. = FALSE)
      }
      check_cdf_slot_name(fam_fin)
      fam_fin$links <- Map(function(lk, dp) get_link(lk, dpar = dp),
                           fam_fin$links, names(fam_fin$links))
      resp$family <- fam_fin
      for (i_dp in seq_along(resp$dpars)) {
        lk_dp <- fam_fin$links[[resp$dpars[[i_dp]]$name]]
        if (!is.null(lk_dp)) resp$dpars[[i_dp]]$link <- lk_dp
      }
      spec$responses[[resp$resp_name]] <- resp
    }
    # an ordered factor names its categories, and simulate() hands draws
    # back as that factor, so thres(x = ) may not ask for more categories
    # than it has levels; brms returns bare codes there instead
    th_ <- resp$family[["thres"]]
    lv_ <- y_levels[[resp$resp_name]]
    # a hurdle family's category 0 is one level more
    ncat_ <- if (!is.null(th_)) {
      max(th_[["nthres"]]) + 2L - ord_code0(resp$family)
    }
    if (!is.null(th_) && !is.null(lv_) && ncat_ > length(lv_)) {
      frm_stop("thres(x = ", max(th_[["nthres"]]), ") asks for ",
               ncat_, " categories, and the response ",
               "is an ordered factor with ", length(lv_), " levels in the ",
               "data: a level no row takes is dropped with the model ",
               "frame, as brms drops it. frmtmb returns simulated ",
               "responses as that factor, so it cannot hold more ",
               "categories than levels. Code the response as integers ",
               ord_code0(resp$family), "..", max(th_[["nthres"]]) + 1L,
               " to fit the categories nobody chose, or lower the count",
               call. = FALSE)
    }
    # Family-level DATA a likelihood needs but no addition term supplies
    # (the Cox baseline's spline bases). It is a function of the
    # validated response, so it is built here, once, and rides with the
    # addition-term values the objective already bakes into the tape.
    if (!is.null(resp$family[["aterm_data"]])) {
      held <- aterm_held[[resp$resp_name]]
      held <- held[setdiff(names(held), names(av))]
      av <- c(av, resp$family[["aterm_data"]](y[[resp$resp_name]],
                                              c(av, held)))
    }
    if (!is.null(resp$family[["extra_pars"]])) {
      ex_r <- resp$family[["extra_pars"]](y[[resp$resp_name]], av)
      check_simplex_extra(resp$family, ex_r)
      if (length(spec$responses) > 1L) {
        # Every response's extras live in one parameter list, so each
        # response's block is namespaced by the response and handed
        # back to its own density under the family's own names.
        check_mv_extra_family(resp$family)
        tpl_nm <- mv_extra_name(resp$resp_name, names(ex_r))
        extra_map[[resp$resp_name]] <- stats::setNames(tpl_nm, names(ex_r))
        names(ex_r) <- tpl_nm
      }
      extras <- c(extras, ex_r)
    }
    aterm_values[[resp$resp_name]] <- av
  }
  mf <- mf_all
  n <- n_all

  # me() latent values: after every mi() response, so the mi() slots
  # of `miss` keep the positions they have always had
  me_fr <- me_build_frame(spec, mf, env, n, n_miss,
                          check_noise = check_response)
  if (!is.null(me_fr)) {
    n_miss <- n_miss + me_fr$n_latent
    miss_init <- c(miss_init, me_fr$latent_init)
  }

  ## Phase 1: per-linpred design matrices and random-effect components.
  linpreds <- list()
  components <- list()
  beta_names <- character(0)
  betad_names <- character(0)
  betad_fixed_idx <- integer(0)

  for (resp in spec$responses) {
    # a subset() response's designs are built on its own rows
    mf <- frame_rows(mf_all, sub_rows[[resp$resp_name]])
    n <- nrow(mf)
    # the threshold count, not max(y): thres(x = ) may name categories
    # above the highest one observed. A multivariate frame holds this
    # response's thresholds under its own name, and a structure other
    # than flexible holds fewer parameters than thresholds, so its count
    # is the family's
    cs_nthres <- function() {
      tau_nm <- extra_map[[resp$resp_name]][["tau_raw"]] %||% "tau_raw"
      resp$family[["thres"]][["nthres"]] %||% length(extras[[tau_nm]])
    }
    for (dp in resp$dpars) {
      lp_key <- linpred_key(resp$resp_name, dp[["name"]])
      is_primary <- dp[["name"]] %in% resp$primary_dpars
      par_name <- if (is_primary) "beta" else "betad"
      dp_prefix <- if (identical(dp[["name"]], "mu")) "" else
        paste0(dp[["name"]], ": ")
      if (length(spec$responses) > 1) {
        dp_prefix <- paste0(resp$resp_name, " ", dp_prefix)
      }
      if (!is.null(dp[["equate"]])) {
        # filled in after this response's other dpars (below), keeping
        # this dpar's place in the order of the predictors
        linpreds[[lp_key]] <- list()
        next
      }

      if (!is.null(dp[["nl_body"]])) {
        # a nonlinear dpar has no design of its own: it is evaluated
        # from the nonlinear-parameter values and the raw data columns
        # inside the objective, after the parameters it names
        data_list <- lapply(stats::setNames(dp[["datavars"]], dp[["datavars"]]),
                            function(v) {
                              val <- mf[[v]]
                              if (is.null(val)) {
                                frm_stop("Variable '", v, "' from the ",
                                         "nonlinear formula not found",
                                         call. = FALSE)
                              }
                              val
                            })
        # ps() terms: the frozen knots and the eigensplit of the
        # second-difference penalty. The null space joins the fixed
        # coefficients here; the range space becomes a component below,
        # deliberately WITHOUT a comp_id, because a nonlinear body reads
        # the block through a closure rather than through `Z b` and
        # there is no Z column for it to occupy.
        ps_terms <- dp[["ps_terms"]] %||% list()
        if (length(ps_terms) && length(spec$responses) > 1L) {
          frm_stop("ps() is not supported in a multivariate model yet: its ",
                   "block reaches the body through the per-call evaluation ",
                   "frame, and which response's frame that is has not been ",
                   "measured", call. = FALSE)
        }
        for (ti in seq_along(ps_terms)) {
          pt <- ps_build(ps_terms[[ti]], mf, resp$nlpars %||% character(0),
                         resp$formula_env)
          cn <- paste0(dp_prefix, pt[["label"]], ".fx",
                       seq_len(pt[["n_fixed"]]))
          # The null space of the penalty is a FIXED coefficient of this
          # predictor, so it belongs with the location coefficients. An
          # nl `mu` is not "primary" (its own design is empty and core
          # sends it to `betad`), and following that rule here would
          # file a curve's unpenalized directions among the
          # distributional parameters.
          pt[["par"]] <- if (is_primary ||
              dp[["name"]] %in% (resp$family[["primary_dpars"]] %||% "mu")) {
            "beta"
          } else {
            "betad"
          }
          if (pt[["par"]] == "beta") {
            pt[["beta_idx"]] <- length(beta_names) + seq_len(pt[["n_fixed"]])
            beta_names <- c(beta_names, cn)
          } else {
            pt[["beta_idx"]] <- length(betad_names) + seq_len(pt[["n_fixed"]])
            betad_names <- c(betad_names, cn)
          }
          components[[length(components) + 1L]] <- list(
            lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
            covstruct = "smooth", id = NULL,
            dim = pt[["n_pen"]], n_levels = 1L,
            levels = NULL,
            cnms = paste0(pt[["label"]], ".", seq_len(pt[["n_pen"]])),
            bar = NULL,
            Zlocal = methods::as(Matrix::Matrix(0, n, pt[["n_pen"]],
                                                sparse = TRUE),
                                 "CsparseMatrix"),
            group_name = pt[["label"]],
            label = paste0(dp_prefix, pt[["label"]])
          )
          pt[["comp_id"]] <- length(components)
          ps_terms[[ti]] <- pt
        }
        linpreds[[lp_key]] <- list(
          resp = resp$resp_name, dpar = dp[["name"]], X = NULL,
          n_param_cols = 0L, Z = NULL, par = par_name, idx = integer(0),
          offset = NULL, link = dp[["link"]], terms = NULL, xlevels = NULL,
          contrasts = NULL, smooths = list(), comp_ids = integer(0),
          constant = NULL, nl_body = dp[["nl_body"]], data_list = data_list,
          nl_env = dp[["nl_env"]], nl_lexical = dp[["nl_lexical"]],
          nl_pars = dp[["nl_pars"]] %||% character(0),
          nl_dpar_refs = dp[["nl_dpar_refs"]] %||% character(0),
          ps_terms = ps_terms
        )
        next
      }

      tt <- stats::terms(dp[["fixed"]])
      # bf(cmc = FALSE): R codes a factor by its cell means when the
      # formula has no intercept, and brms's cmc = FALSE keeps the
      # treatment contrasts and removes only the intercept column
      # (brms:::validate_terms()). The terms keep the intercept, so a
      # prediction builds the same columns and selects param_colnames.
      cmc_drop <- isFALSE(dp[["cmc"]]) && attr(tt, "intercept") == 0L
      if (cmc_drop) attr(tt, "intercept") <- 1L
      X <- if (sparse_x) sparse_mm(tt, mf) else stats::model.matrix(tt, mf)
      contr <- attr(X, "contrasts")   # subsetting X below drops the attr
      if (cmc_drop) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
      # the family's own location only: `is_primary` also holds for the
      # nonlinear parameters a location's body reaches, and through
      # 0.78.0 this took the intercept of `b1 ~ 1`, which left b1 = 0 and
      # the body 0 on every row, without a word
      if (isTRUE(resp$family[["drop_intercept"]]) &&
            dp[["name"]] %in% (resp$family[["primary_dpars"]] %||% "mu")) {
        # thresholds replace the intercept; a threshold-only model
        # (y ~ 1) leaves X with zero columns, which is fine
        X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
      }
      if (!is.null(dp[["rsv_intercept"]])) {
        X <- rsv_intercept_order(X, dp[["rsv_intercept"]])
      }
      # rank-deficient designs: drop aliased columns (lme4#144), at
      # glm()'s tolerance (design_alias_tol). Sparse X densifies a copy
      # only when the cheap screen flags a possible deficiency, so the
      # dropped-column set never differs from the dense path.
      alias_null <- NULL
      dropped_colnames <- NULL
      if (ncol(X) > 1L) {
        Xq <- if (!sparse_x) X
              else if (sparse_maybe_deficient(X)) as.matrix(X)
              else NULL
        if (!is.null(Xq)) {
          Xq <- as.matrix(Xq)
          kept <- design_kappa_keep(Xq)
          capped <- attr(kept, "capped")
          aliased <- attr(kept, "aliased")
          kept <- as.character(kept)
          if (length(kept) < ncol(X)) {
            dropped <- setdiff(colnames(X), kept)
            if (length(aliased)) {
              frm_message("Fixed-effect design of '", lp_key,
                          "' is rank deficient; dropping column(s): ",
                          paste(aliased, collapse = ", "))
            }
            if (length(capped)) design_cap_warn(lp_key, capped)
            # Directions the data could not identify: null(X) is the
            # orthogonal complement of the row space, so the trailing
            # columns of the complete Q of t(X) span it. Frozen here so
            # prediction can refuse rows that load on them. [lme4#303]
            # A column dropped for the condition number leaves no exact
            # null space; its directions are the scaled design's smallest
            # right singular vectors (design_kappa_keep())
            alias_null <- if (!length(capped)) {
              qr.Q(qr(t(Xq)), complete = TRUE)[
                , (length(kept) + 1L):ncol(Xq), drop = FALSE]
            } else {
              design_near_null(Xq, ncol(Xq) - length(kept))
            }
            rownames(alias_null) <- colnames(X)
            dropped_colnames <- dropped
            X <- X[, kept, drop = FALSE]
          }
        }
      }
      param_colnames <- colnames(X)
      n_param_cols <- ncol(X)
      off <- extract_offset(tt, mf, resp$formula_env)
      xlev <- stats::.getXlevels(stats::terms(mf), mf)
      comp_ids <- integer(0)

      if (length(dp[["re"]])) {
        bars <- lapply(dp[["re"]], `[[`, "bar")
        # mm() bars never reach mkReTrms: their grouping expression is a
        # call reformulas cannot evaluate, and their design row loads
        # several levels at once. They are built below instead, into a
        # component of exactly the same shape, so everything downstream
        # (blocks, theta, ranef, VarCorr, simulate) is unchanged.
        is_mm <- vapply(dp[["re"]], function(z) !is.null(z$mm), TRUE)
        plain_k <- which(!is_mm)
        rt_pos <- integer(length(bars))
        rt_pos[plain_k] <- seq_along(plain_k)
        rt <- NULL
        fassign <- integer(0)
        cmc_re <- logical(length(bars))
        if (length(plain_k)) {
          # bars keeps the user's expressions (labels, prediction); only
          # the copy handed to reformulas is name-resolved
          rt_bars <- bars[plain_k]
          # cmc = FALSE reaches the group-level terms too, as in brms:
          # the term gets an intercept here, which goes again below
          if (isFALSE(dp[["cmc"]])) {
            for (j in seq_along(rt_bars)) {
              wi <- bar_with_intercept(rt_bars[[j]])
              # a term whose columns cmc = FALSE leaves as they are
              # (numeric slopes, f:x without f) needs no rewrite, and
              # is no reason to refuse a structure
              if (!is.null(wi) &&
                    !cmc_changes_columns(rt_bars[[j]], mf,
                                         resp$formula_env)) {
                wi <- NULL
              }
              cs_j <- dp[["re"]][[plain_k[j]]]$covstruct
              # these read one coefficient per level of the factor
              # (a time, a position), which contrasts are not, treatment
              # and polynomial alike; brms has none of them, so there is
              # no brms reading
              if (!is.null(wi) &&
                    cs_j %in% c("ar1", "hetar1", "cs", "homcs", "toep",
                                "homtoep", "ou", "exp", "gau", "mat")) {
                cc <- cmc_bar_columns(rt_bars[[j]], mf, resp$formula_env)
                frm_stop("cmc = FALSE does not apply to ", cs_j, "(",
                         deparse1(bars[[plain_k[j]]]), "): the structure ",
                         "reads one coefficient per level",
                         if (!is.null(cc)) {
                           paste0(" (", cmc_col_list(cc$cell), ")")
                         },
                         ", and cmc = FALSE would code the term by its ",
                         "contrasts",
                         if (!is.null(cc)) {
                           paste0(" (", cmc_col_list(cc$contrast), ")")
                         },
                         ", which are not coefficients of single levels. ",
                         "Drop cmc = FALSE from this formula", call. = FALSE)
              }
              if (!is.null(wi)) {
                rt_bars[[j]] <- wi
                cmc_re[plain_k[j]] <- TRUE
              }
            }
          }
          # a group-level mo() term reads a placeholder column of ones,
          # which the objective scales by the term's monotonic transform
          # (mo_bar_rewrite())
          for (ph in names(dp[["mo_re"]])) mf[[ph]] <- rep(1, nrow(mf))
          grp <- resolve_group_calls(rt_bars, mf, resp$formula_env)
          # drop_unused_levels = FALSE keeps a grouping factor's unused
          # level as a level of the term, as brms's standata has it (N_1
          # counts it); its effect is then its prior alone
          rt <- reformulas::mkReTrms(grp$bars, fr = grp$fr,
                                     drop.unused.levels = drop_unused_levels,
                                     reorder.terms = FALSE)
          fassign <- attr(rt$flist, "assign")
        }
        dup_cps <- list()
        for (k in seq_along(bars)) {
          cs_name <- dp[["re"]][[k]]$covstruct
          k_mo <- intersect(names(dp[["mo_re"]]), all.vars(bars[[k]][[2]]))
          if (length(k_mo) &&
                (is_mm[k] || !cs_name %in% c("us", "diag") ||
                   !is.null(dp[["re"]][[k]]$dist_nu) ||
                   !is.null(dp[["re"]][[k]]$cov_expr) ||
                   !is.null(dp[["re"]][[k]]$by))) {
            # each of these reads its design in a way of its own (member
            # weights, a level structure, a by-level split) that the
            # monotonic scaling of a column has not been built into
            frm_stop("A group-level mo() term is supported in a plain ",
                     "(... | g) or (... || g) term; ",
                     deparse1(mo_ph_unwrite(dp[["re"]][[k]]$written %||%
                                              bars[[k]], dp[["mo_re"]])),
                     " uses a structure, gr() option or mm() grouping it ",
                     "is not built for", call. = FALSE)
          }
          if (is_mm[k]) {
            mms <- dp[["re"]][[k]]$mm
            # cmc = FALSE rides on the spec, which the component keeps,
            # so a prediction builds the members' designs the same way
            if (isFALSE(dp[["cmc"]])) mms[["cmc"]] <- FALSE
            # and the fit's contrasts ride on it too (re_term_contrasts())
            mms[["contrasts"]] <- re_term_contrasts(mms$lhs, mf,
                                                    resp$formula_env)
            gvals <- mm_member_values(mms, mf, resp$formula_env)
            levs <- mm_pooled_levels(gvals)
            iw <- mm_index_weights(mms, mf, resp$formula_env, levs)
            md <- mm_member_designs(mms, mf, resp$formula_env,
                                    iw$n_members)
            Zk <- mm_local_Z(iw$J, iw$W, md$designs, length(levs))
            aux_A <- NULL
            aux_kron <- NULL
            if (cs_name == "gr_cov") {
              gr_cov_check_within(dp[["re"]][[k]], md$cnms)
              aux_A <- gr_cov_matrix(dp[["re"]][[k]]$cov_expr, data2, data,
                                     resp$formula_env, levs, "mm(cov = )")
              if (length(md$cnms) > 1L) {
                aux_kron <- kron_cov_index(length(md$cnms), length(levs))
              }
            }
            components[[length(components) + 1L]] <- list(
              lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
              covstruct = cs_name, id = dp[["re"]][[k]]$id, rank = NULL,
              dim = length(md$cnms), n_levels = length(levs),
              levels = levs, cnms = md$cnms,
              bar = bars[[k]], Zlocal = methods::as(Zk, "CsparseMatrix"),
              aux_A = aux_A, aux_kron = aux_kron,
              mm = mms,
              # compared with the other terms under its key, then dropped
              mm_W = if (!is.null(dp[["re"]][[k]]$id)) iw$W,
              written = dp[["re"]][[k]]$written,
              written_text = dp[["re"]][[k]][["written_text"]],
              # brms's name for the group, by its members alone, which
              # its prior rows, parameter names and ranef() all carry
              group_name = mm_group_name(mms),
              label = paste0(dp_prefix, deparse1(bars[[k]]))
            )
            comp_ids <- c(comp_ids, length(components))
            dup_cps[[length(dup_cps) + 1L]] <- components[[length(components)]]
            if (identical(dp[["re"]][[k]][["within_struct"]], "diag") &&
                  cs_name == "gr_cov" && length(md$cnms) > 1L) {
              subs <- gr_known_split(components[[length(components)]])
              components[[length(components)]] <- subs[[1L]]
              for (s in subs[-1L]) {
                components[[length(components) + 1L]] <- s
                comp_ids <- c(comp_ids, length(components))
              }
            }
            if (!is.null(mms$by)) {
              # mm(g1, g2, by = cbind(f1, f2)): brms maps each POOLED
              # level to one by-level, read across every member column
              cp <- components[[length(components)]]
              byv <- by_eval(mms$by, mf, resp$formula_env, n, "in the data",
                             members = iw$n_members)
              lev_by <- by_level_map(iw$J, byv, length(levs), mms$gvars,
                                     mms$by)
              subs <- by_split_component(cp, mms$by, lev_by,
                                         by_extract_levels(byv))
              components[[length(components)]] <- subs[[1L]]
              for (s in subs[-1L]) {
                components[[length(components) + 1L]] <- s
                comp_ids <- c(comp_ids, length(components))
              }
            }
            next
          }
          kk <- rt_pos[k]
          zrows <- rt$Gp[kk] + seq_len(rt$Gp[kk + 1L] - rt$Gp[kk])
          if (cmc_re[k]) {
            # the intercept added for cmc = FALSE goes, and the treatment
            # contrasts stay; Zt is level-major within a term
            keep <- rt$cnms[[kk]] != "(Intercept)"
            zrows <- zrows[rep(keep, length(zrows) %/% length(keep))]
            rt$cnms[[kk]] <- rt$cnms[[kk]][keep]
          }
          d_k <- length(rt$cnms[[kk]])
          gr_cov_check_within(dp[["re"]][[k]], rt$cnms[[kk]])
          len_k <- length(zrows)
          dist_cs <- c("ou", "exp", "gau", "mat")
          if (cs_name %in% c("ar1", "hetar1", "cs", "homcs", "toep",
                             "homtoep", "rr", dist_cs) && d_k < 2L) {
            frm_stop(cs_name, "() needs at least 2 terms per level",
                     call. = FALSE)
          }
          if (cs_name %in% c("ar1", "hetar1", dist_cs) &&
              "(Intercept)" %in% rt$cnms[[kk]]) {
            frm_stop(cs_name, "() requires a factor without intercept on ",
                     "the left of the bar, e.g. ", cs_name,
                     "(times + 0 | g)", call. = FALSE)
          }
          if (cs_name %in% c("ar1", "hetar1")) {
            warn_ar1_level_gaps(bars[[k]], mf, cs_name)
          }
          fac <- rt$flist[[fassign[kk]]]
          cs_lhs <- dp[["re"]][[k]][["cs_lhs"]]
          aux_A <- NULL
          aux_D <- NULL
          aux_kron <- NULL
          if (cs_name %in% dist_cs) {
            v <- all.vars(bars[[k]][[2]])
            if (length(v) != 1L || !is.factor(mf[[v]])) {
              frm_stop(cs_name, "() needs a single factor built with ",
                       "num_factor(): ", cs_name, "(pos + 0 | g)",
                       call. = FALSE)
            }
            coords <- parse_num_levels(levels(mf[[v]]))
            if (is.matrix(coords)) {
              aux_D <- as.matrix(stats::dist(coords))
            } else {
              aux_D <- abs(outer(coords, coords, "-"))
            }
          }
          aux_Q <- NULL
          aux_Qk <- NULL
          if (cs_name == "gr_prec") {
            Q <- lookup_structural(dp[["re"]][[k]]$cov_expr, data2, data,
                                   resp$formula_env, "gr(prec = )")
            if (is.null(rownames(Q)) ||
                !all(levels(fac) %in% rownames(Q))) {
              frm_stop("gr(prec=): prec needs dimnames covering all ",
                       "grouping levels", call. = FALSE)
            }
            lv <- levels(fac)
            aux_Q <- methods::as(Matrix::Matrix(Q[lv, lv], sparse = TRUE),
                                 "generalMatrix")
            if (d_k > 1L) aux_Qk <- kron_prec_parts(aux_Q, d_k)
          }
          if (cs_name == "gr_cov") {
            aux_A <- gr_cov_matrix(dp[["re"]][[k]]$cov_expr, data2, data,
                                   resp$formula_env, levels(fac),
                                   "gr(cov = )")
            if (d_k > 1L) {
              aux_kron <- kron_cov_index(d_k, len_k %/% d_k)
            }
          }
          if (cs_name == "equalto") {
            V <- lookup_structural(dp[["re"]][[k]]$cov_expr, data2, data,
                                   resp$formula_env, "equalto()")
            if (!is.matrix(V) || nrow(V) != d_k || ncol(V) != d_k) {
              frm_stop("equalto(): V must be a ", d_k, " x ", d_k,
                       " matrix", call. = FALSE)
            }
            aux_A <- unname(V)
          }
          Zk <- Matrix::t(rt$Zt[zrows, , drop = FALSE])
          components[[length(components) + 1L]] <- list(
            lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
            covstruct = cs_name, id = dp[["re"]][[k]]$id,
            rank = dp[["re"]][[k]]$rank,
            # gr(dist = "student"): the FIXED degrees of freedom of the
            # t latent, NULL on every gaussian block
            dist_nu = dp[["re"]][[k]]$dist_nu,
            written = dp[["re"]][[k]]$written,
            written_text = dp[["re"]][[k]][["written_text"]],
            dim = d_k, n_levels = len_k %/% d_k,
            levels = levels(fac), cnms = rt$cnms[[kk]],
            # brms's names of the levels of an interaction group
            brms_levels = brms_level_map(bars[[k]][[3L]], levels(fac), mf,
                                         resp$formula_env),
            bar = bars[[k]], Zlocal = Zk, aux_A = aux_A,
            aux_D = aux_D, aux_kron = aux_kron, aux_Q = aux_Q,
            aux_Qk = aux_Qk,
            group_name = names(rt$flist)[fassign[kk]],
            # the coding mkReTrms() gave the term's factors, for a
            # prediction made after options(contrasts = ) changed
            contrasts = re_term_contrasts(bars[[k]][[2L]], mf,
                                          resp$formula_env),
            label = paste0(dp_prefix, deparse1(
              if (is.null(cs_lhs)) mo_ph_unwrite(bars[[k]], dp[["mo_re"]]) else
                call("|", cs_lhs, bars[[k]][[3L]])))
          )
          if (length(k_mo)) {
            # the placeholder columns take brms's names (mox, mox:z),
            # which the population-level column they vary must carry
            # (mo_re_link(), phase 3)
            cp <- components[[length(components)]]
            rn <- mo_ph_rename(cp$cnms, dp[["mo_re"]])
            cp$mo_re <- list(cf = which(rn != cp$cnms),
                             raw = cp$cnms[rn != cp$cnms])
            cp$cnms <- rn
            components[[length(components)]] <- cp
          }
          if (cmc_re[k]) {
            # cmc = FALSE: a prediction rebuilds the term with the
            # intercept and drops it, as the fit did
            components[[length(components)]][["cmc_intercept"]] <- TRUE
          }
          comp_ids <- c(comp_ids, length(components))
          # gr(g, by = f): the term as written is what the duplicate
          # check reads, and one block per by-level is what is fitted
          dup_cps[[length(dup_cps) + 1L]] <- components[[length(components)]]
          if (!is.null(cs_lhs)) {
            cp <- components[[length(components)]]
            dup_cps[[length(dup_cps)]]$cnms <- paste0("cs ", cp$cnms)
            subs <- cs_component_split(cp, cs_nthres())
            split <- identical(dp[["re"]][[k]][["within_struct"]], "diag") &&
              cs_name %in% c("gr_cov", "gr_prec")
            at <- length(components) - 1L + seq_along(subs)
            if (is.null(cp$id) && !split) {
              # the term is one block of its own, under a key that no
              # |ID| label can spell
              subs <- lapply(subs, function(s) {
                s$id <- paste0(cs_group_id, at[1L])
                s
              })
            }
            components <- c(components[-at[1L]], subs)
            comp_ids <- c(comp_ids, at[-1L])
            next
          }
          if (identical(dp[["re"]][[k]][["within_struct"]], "diag") &&
                cs_name %in% c("gr_cov", "gr_prec") && d_k > 1L) {
            subs <- gr_known_split(components[[length(components)]])
            components[[length(components)]] <- subs[[1L]]
            for (s in subs[-1L]) {
              components[[length(components) + 1L]] <- s
              comp_ids <- c(comp_ids, length(components))
            }
          }
          by_k <- dp[["re"]][[k]]$by
          if (!is.null(by_k)) {
            cp <- components[[length(components)]]
            byv <- by_eval(by_k, mf, resp$formula_env, n, "in the data")
            lev_by <- by_level_map(as.integer(fac), byv, length(cp$levels),
                                   cp$group_name, by_k)
            subs <- by_split_component(cp, by_k, lev_by,
                                       by_extract_levels(byv))
            components[[length(components)]] <- subs[[1L]]
            for (s in subs[-1L]) {
              components[[length(components) + 1L]] <- s
              comp_ids <- c(comp_ids, length(components))
            }
          }
        }
        refuse_duplicated_re(dup_cps)
      }

      # Smooths: fixed (null-space) part into X, wiggly part as an
      # iid-Gaussian component whose variance is the inverse smoothing
      # parameter.
      sm_info <- list()
      sk <- 0L
      for (sspec in dp[["smooth"]] %||% list()) {
        sk <- sk + 1L
        # a deletion refit keeps the fit's basis (smooth_map)
        frozen <- smooth_frozen_of(smooth_map, lp_key, sk)
        # modCon = 3 ("set fit and predict constraint to fit constraint").
        # A t2 smooth carries two identifiability constraints: `C`, absorbed
        # into `X`/`S` for fitting, and `Cp`, absorbed into `Xp`/`Sp` and
        # honored by PredictMat. Left at the default the two differ, so
        # PredictMat does not rebuild the fitted basis and newdata
        # prediction is impossible. gamm4 keeps both and maps the fitted
        # coefficients into the predict parameterization afterwards (its
        # `G$P`, "important for t2 smooths, where fit constraint is not
        # good for component wise prediction s.e.s"); we have no component
        # wise s.e. to protect, so dropping `Cp` is simpler. This does not
        # change the fit: for t2 `X` and `S` are bit-identical either way
        # (`modCon >= 3` only sets `sm$Cp <- NULL`), and for s() `Cp` is
        # already NULL so the argument is inert.
        #
        # diagonal.penalty = TRUE is brms's (data_sm(), frame_basis_sm()
        # since brms 2.8.7). It reparameterizes a single-penalty smooth
        # so the penalty is the identity on its range, which fixes the
        # scale of the null-space column: without it frmtmb's `sx_1` was
        # brms's coefficient times a data-dependent factor (5.0 to 7.7
        # on gamSim data, of either sign), so a prior or a hypothesis on
        # it meant another parameter. The random part, and so the fit,
        # does not change. mgcv ignores the flag for a smooth with
        # several penalties (t2()), as it does in brms's call.
        scl <- if (is.null(frozen)) {
          mgcv::smoothCon(sspec, data = mf, absorb.cons = TRUE,
                          modCon = 3, diagonal.penalty = TRUE)
        } else {
          lapply(frozen, `[[`, "sm")
        }
        for (sm in scl) {
          si0 <- if (!is.null(frozen)) {
            frozen[[match(sm$label, vapply(frozen, `[[`, "", "label"))]]
          }
          re2 <- if (is.null(si0)) {
            mgcv::smooth2random(sm, names(mf), type = 2)
          } else {
            smooth_random_frozen(si0, mf)
          }
          if (isTRUE(re2$fixed)) {
            frm_stop("Fixed (fx = TRUE) smooths are not supported: ", sm$label,
                     call. = FALSE)
          }
          nr <- integer(0)
          sm_comp_ids <- integer(0)
          for (r in seq_along(re2$rand)) {
            Xr <- re2$rand[[r]]
            k_r <- ncol(Xr)
            components[[length(components) + 1L]] <- list(
              lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
              covstruct = "smooth", id = NULL,
              dim = k_r, n_levels = 1L,
              levels = NULL, cnms = paste0(sm$label, ".", seq_len(k_r)),
              bar = NULL, Zlocal = methods::as(Xr, "CsparseMatrix"),
              group_name = sm$label,
              # brms's coef of class "sds": one row for every penalty and
              # by-level of the term
              sm_term = attr(sspec, "frm_term_brms") %||% sm$label,
              label = paste0(dp_prefix, sm$label)
            )
            sm_comp_ids <- c(sm_comp_ids, length(components))
            nr <- c(nr, k_r)
          }
          comp_ids <- c(comp_ids, sm_comp_ids)
          nf <- if (is.null(re2$Xf)) 0L else ncol(re2$Xf)
          xf_idx <- integer(0)
          if (nf > 0L) {
            Xf <- re2$Xf
            colnames(Xf) <- paste0(sm$label, ".fx", seq_len(nf))
            xf_idx <- ncol(X) + seq_len(nf)
            X <- cbind(X, Xf)
          }
          sm_info[[length(sm_info) + 1L]] <- list(
            sm = sm, U = re2$trans.U, D = re2$trans.D,
            ord = if (is.null(si0)) smooth_pen_order(sm, re2) else si0$ord,
            nr = nr, nf = nf, xf_idx = xf_idx,
            comp_ids = sm_comp_ids, block_ids = NULL,
            # the grouping factor this basis is indexed by, if any: what
            # separates a per-level curve (which re_formula = NA drops)
            # from a population smooth (which it keeps). Read off the
            # smooth object here, where the model frame is still around
            # to say which of its terms are factors.
            group_var = smooth_group_var(sm, mf),
            # the fitted levels of that factor: fs smooths carry them as
            # sm$flev, but a factor bs = "re" smooth does not, and an
            # unseen level would otherwise die inside PredictMat with a
            # non-conformable-arguments error instead of the named
            # new-levels refusal
            group_levels = if (!is.null(si0)) si0$group_levels else local({
              gv <- smooth_group_var(sm, mf)
              if (is.null(gv) || is.null(mf[[gv]])) NULL else
                levels(as.factor(mf[[gv]]))
            }),
            label = sm$label,
            # the written term this basis came from: a factor `by`
            # splits one term into a basis per level, and
            # conditional_smooths() draws the term, not the level
            term = attr(sspec, "frm_term") %||% sm$label,
            # which of the parameter's smooth terms it came from, for a
            # refit that keeps this basis (smooth_frozen_of())
            spec_k = sk
          )
        }
      }

      # Gaussian-process terms: gp(x1, ...) is exact (a dense SE-kernel
      # block over the unique coordinate rows); gp(..., k=) is the
      # Hilbert-space approximation (tensor-product sine basis in Z,
      # spectral-density prior SDs). D up to 3; iso shares one
      # lengthscale, brms's default; iso = FALSE gives one per
      # dimension. A factor `by` is one independent GP per contrast
      # column (one per level under brms's cmc = TRUE), each over its own
      # rows with its own scaling and its own sd and lengthscales, as
      # brms:::data_gp() builds them; a numeric `by` multiplies one GP.
      gp_info <- list()
      gk <- 0L
      for (ge in dp[["gpterms"]] %||% list()) {
        gk <- gk + 1L
        Xc <- do.call(cbind, lapply(ge$exprs, function(ex) {
          as.numeric(eval(ex, mf, resp$formula_env))
        }))
        Dg <- ncol(Xc)
        iso <- isTRUE(ge$iso) || Dg == 1L
        vnames <- vapply(ge$exprs, deparse1, "")
        lab0 <- gp_term_label(ge, vnames)
        cvec <- ge$c
        if (!is.null(ge$k)) {
          if (length(cvec) == 1L) cvec <- rep(cvec, Dg)
          if (length(cvec) != Dg) {
            frm_stop("gp(): c = must be length 1 or the number of ",
                     "variables (", Dg, ")", call. = FALSE)
          }
        }
        byv <- if (!is.null(ge$by)) {
          eval(ge$by, mf, resp$formula_env)
        }
        subs <- gp_sub_terms(ge, byv, vnames, iso, nrow(Xc))
        for (sb in subs) {
          rows <- sb$rows
          Xs <- Xc[rows, , drop = FALSE]
          lab <- paste0(lab0, sb$lab_sfx)
          # brms's gr = TRUE keeps one latent value per distinct
          # position; gr = FALSE one per observation
          uq <- if (isTRUE(ge$gr)) {
            Xs[!duplicated(pos_rowkey(Xs)), , drop = FALSE]
          } else {
            Xs
          }
          # brms's scale = TRUE divides by the largest pairwise distance
          # over those rows (brms:::.data_gp), level by level. A deletion
          # refit keeps the fit's (gp_map): from the kept rows the scale
          # moved, and an approximate field's basis with it
          held <- gp_held_of(gp_map, lp_key, gk, lab)
          dmax <- if (!is.null(held)) {
            held[["dmax"]]
          } else if (isTRUE(ge$scale)) gp_max_dist(uq) else 1
          if (isTRUE(ge$scale) && !isTRUE(dmax > 0)) {
            frm_stop("gp(", paste(vnames, collapse = ", "), "): the ",
                     "coordinates have no spread",
                     if (nzchar(sb$lab_sfx)) paste0(" in", sb$lab_sfx),
                     ", so they cannot be scaled. brms says: Could not ",
                     "scale GP covariates. Please set 'scale' to FALSE ",
                     "in 'gp'", call. = FALSE)
          }
          # which written term this sub-GP belongs to: brms names and
          # orders a term's parameters together, levels innermost. By its
          # place too: gp(x) + gp(x, cov = "matern32") share a label
          brms_meta <- list(sfx1 = sb$sfx1, sfx2 = sb$sfx2,
                            term = paste0(lp_key, "\r", gk, "\r", lab0))
          if (is.null(ge$k)) {
            # every distance of one position is 0, so the likelihood does
            # not read the length scale; the start runs it to -Inf and
            # the fit stops there without fitting the other levels
            if (sum(!duplicated(pos_rowkey(Xs))) < 2L) {
              frm_stop("gp(", paste(vnames, collapse = ", "), "): ",
                       if (nzchar(sb$lab_sfx)) {
                         paste0("the level", sb$lab_sfx, " has")
                       } else "the data have",
                       " one distinct position, so it has no length scale ",
                       "to estimate, and frmtmb cannot fit the term. brms ",
                       "2.24.0 fits it from the length scale's prior. ",
                       "Give the level two or more distinct positions, ",
                       "or leave its rows out", call. = FALSE)
            }
            if (isTRUE(ge$gr)) {
              posdf <- as.data.frame(uq)
              posdf <- posdf[do.call(order, posdf), , drop = FALSE]
              pos <- unname(as.matrix(posdf))
              jpos <- match(pos_rowkey(Xs), pos_rowkey(pos))
            } else {
              pos <- unname(Xs)
              jpos <- seq_len(nrow(Xs))
            }
            npos <- nrow(pos)
            if (npos > 500L) {
              frm_stop("gp() without k= builds a dense ", npos,
                       "-point covariance; use k= for the Hilbert-space ",
                       "approximation", call. = FALSE)
            }
            Zg <- Matrix::sparseMatrix(i = rows, j = jpos, x = sb$mult,
                                       dims = c(nrow(Xc), npos))
            gp_d2 <- lapply(seq_len(Dg), function(j) {
              outer(pos[, j], pos[, j], "-")^2
            })
            components[[length(components) + 1L]] <- list(
              lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
              covstruct = "gp", id = NULL,
              dim = npos, n_levels = 1L,
              levels = NULL, cnms = paste0(lab, ".", seq_len(npos)),
              bar = NULL, Zlocal = methods::as(Zg, "CsparseMatrix"),
              aux_D2 = gp_d2,
              gp_order = gp_farthest_first(list(aux_D2 = gp_d2)),
              gp_D = Dg, gp_iso = iso, gp_vars = vnames,
              gp_cov = ge$cov,
              # the exact form keeps data units inside; brms reports
              # its lengthscale on the scaled inputs
              gp_lscale_div = dmax, gp_brms = brms_meta,
              group_name = lab,
              label = paste0(dp_prefix, lab)
            )
            gp_info[[length(gp_info) + 1L]] <- list(
              exprs = ge$exprs, type = "exact", positions = pos,
              prior_x = uq / dmax,
              by = sb$by, comp_id = length(components), block_id = NULL,
              label = lab, dmax = dmax, gp_k = gk
            )
          } else {
            # brms's input convention (brms:::.data_gp): rescale by the
            # largest pairwise distance, center on that scale, then take
            # a shared boundary L_j = c_j * max(1, range of the whole
            # centered matrix). The same gp(x, k, c) call is then the
            # same approximation here and in brms. The rows are the
            # distinct positions under gr = TRUE, because brms collapses
            # duplicates before computing the scale, so ties would
            # otherwise shift the center.
            ctr <- held[["center"]] %||% colMeans(uq / dmax)
            Lb <- held[["L"]] %||% gp_choose_L(sweep(uq / dmax, 2, ctr), cvec)
            m <- ge$k
            if (m^Dg > 1000) {
              frm_stop("gp(): k = ", m, " over ", Dg, " dimensions gives ",
                       m^Dg, " basis columns (cap 1000); lower k=",
                       call. = FALSE)
            }
            idx <- as.matrix(do.call(expand.grid,
                                     rep(list(seq_len(m)), Dg)))
            omega <- sweep(idx * pi, 2, 2 * Lb, "/")
            Phi <- matrix(0, nrow(Xc), nrow(omega))
            Phi[rows, ] <- sb$mult *
              hsgp_basis(sweep(Xs / dmax, 2, ctr), omega, Lb)
            M_b <- nrow(omega)
            components[[length(components) + 1L]] <- list(
              lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
              covstruct = "hsgp", id = NULL,
              dim = M_b, n_levels = 1L,
              levels = NULL, cnms = paste0(lab, ".", seq_len(M_b)),
              bar = NULL, Zlocal = methods::as(Phi, "CsparseMatrix"),
              aux_omega = omega,
              gp_D = Dg, gp_iso = iso, gp_vars = vnames,
              gp_cov = ge$cov,
              # the basis's half wavelength at its top frequency, per
              # dimension, in the length scale's units: the finest
              # detail it can resolve (gp_basis_message())
              gp_spacing = 2 * Lb / m,
              gp_span = gp_max_dist(uq) / dmax,
              gp_dmax = dmax, gp_lscale_div = 1, gp_brms = brms_meta,
              group_name = lab,
              label = paste0(dp_prefix, lab)
            )
            gp_info[[length(gp_info) + 1L]] <- list(
              exprs = ge$exprs, type = "hsgp", center = ctr, L = Lb,
              dmax = dmax, omega = omega, by = sb$by, prior_x = uq / dmax,
              comp_id = length(components), block_id = NULL, label = lab,
              gp_k = gk
            )
          }
          comp_ids <- c(comp_ids, length(components))
        }
      }

      # Field terms, the predictor specials of registered structures:
      # car(M, gr = g) over an adjacency matrix, spde(fem, gr = node)
      # over a mesh. Each is one intercept per location, so the block
      # looks like (1 | g) with a structured covariance or precision; a
      # synthetic bar keeps the prediction, ranef() and VarCorr() paths
      # unchanged. The structure's term slot builds the levels, the row
      # map and the fixed data; the frame builds the design.
      for (ft in dp[["fieldterms"]] %||% list()) {
        fn <- ft[["special"]]
        gv <- eval(ft[["gr"]], mf, resp$formula_env)
        if (anyNA(gv)) {
          frm_stop(fn, "(): the grouping variable '", deparse1(ft[["gr"]]),
                   "' has missing values", call. = FALSE)
        }
        built <- field_term_build(ft, gv, data2, data, resp$formula_env,
                                  nrow(mf))
        locs <- built[["levels"]]
        j_loc <- built[["index"]]
        Zc <- Matrix::sparseMatrix(i = seq_along(j_loc), j = j_loc, x = 1,
                                   dims = c(length(j_loc), length(locs)))
        components[[length(components) + 1L]] <- list(
          lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
          covstruct = fn, id = NULL,
          dim = 1L, n_levels = length(locs),
          levels = locs, cnms = "(Intercept)",
          bar = call("|", 1, ft[["gr"]]),
          Zlocal = methods::as(Zc, "CsparseMatrix"),
          aux = built[["aux"]], expands = isTRUE(built[["expands"]]),
          group_name = deparse1(ft[["gr"]]),
          label = paste0(dp_prefix, ft[["label"]])
        )
        comp_ids <- c(comp_ids, length(components))
      }

      # brms's latent residual: one coefficient per row, whatever the
      # latents behind them, so the design is the identity on the rows and
      # the block's expansion is where the term's structure lives
      lat_t <- latent_terms[[resp$resp_name]]
      if (!is.null(lat_t) && identical(dp[["name"]], "mu")) {
        n_lat <- nrow(mf)
        components[[length(components) + 1L]] <- list(
          lp_key = lp_key, dpar = dp[["name"]], resp = resp$resp_name,
          covstruct = "latres", id = NULL,
          dim = 1L, n_levels = n_lat,
          levels = as.character(seq_len(n_lat)), cnms = "(Intercept)",
          bar = call("|", 1, lat_t[["gr_expr"]] %||% as.name("(rows)")),
          Zlocal = methods::as(Matrix::sparseMatrix(
            i = seq_len(n_lat), j = seq_len(n_lat), x = 1,
            dims = c(n_lat, n_lat)), "CsparseMatrix"),
          aux = lat_t[["aux"]], expands = TRUE,
          group_name = paste(lat_t[["gr_vars"]], collapse = ":"),
          label = paste0(dp_prefix, lat_t[["label"]])
        )
        comp_ids <- c(comp_ids, length(components))
      }

      # Monotonic terms: one scale coefficient in beta (a zero column in
      # the stored X keeps the bookkeeping - names, idx, vcov - while
      # the objective and the numeric prediction paths supply the
      # simplex-weighted values); the simplex parameters join `extras`.
      mo_info <- list()
      # brms gives every special TERM its own simplex and enumerates the
      # terms in terms() order, which puts every main effect ahead of
      # every interaction. The parser emits them in written order and
      # puts mo(x):z ahead of the mo(x) that mo(x) * z implies, so the
      # list is sorted here: the j-th entry below has to be brms's j-th
      # special term, or no prior or parameter map could line the two
      # up. It is the POSITION that carries that, not the zeta number,
      # which starts past whatever the family already put in `extras`.
      mo_ents <- mo_terms_in_brms_order(dp[["mo"]] %||% list())
      # the columns each term codes: one for mo(x) and mo(x):z, one per
      # coded column of a factor or a multi-column multiplier (brms's sp
      # model matrix, mo_sp_design())
      mo_sp <- mo_sp_design(mo_ents, mf, resp$formula_env)
      for (ei in seq_along(mo_ents)) {
        ent <- mo_ents[[ei]]
        mexpr <- ent$expr
        if (any(c("mi", "me") %in% mo_call_heads(mexpr))) {
          # a latent variable has no categories; brms 2.23.0 refuses it
          # too ("Monotonic predictors must be integers or ordered
          # factors"), where an eval here said only that mi() is no
          # function
          frm_stop("mo(", deparse1(mexpr), "): mo() takes an ordered ",
                   "factor or integers, not the latent variable of ",
                   "mi() or me()", call. = FALSE)
        }
        v <- eval(mexpr, mf, resp$formula_env)
        if (is.factor(v)) {
          if (!is.ordered(v)) {
            frm_stop("mo(): factor variables must be ordered factors",
                     call. = FALSE)
          }
          codes <- as.integer(v) - 1L
          D_mo <- nlevels(v) - 1L
          mo_levels <- levels(v)
          mo_lo <- 0L
        } else {
          if (!is.numeric(v) || any(!is.finite(v)) || any(v != round(v))) {
            frm_stop("mo(): variable must be an ordered factor or ",
                     "integers", call. = FALSE)
          }
          # brms's get_mo_values() codes from the minimum. A code from 0
          # on 1..k adds a category that no row is in, and then neither
          # its simplex cell nor the coefficient is identified (frmtmb
          # did that up to 0.75.0). New data are coded from the fitted
          # data's minimum, as brms's validate_newdata() codes them.
          mo_lo <- min(v)
          # brms's get_mo_values() takes the lowest category from
          # attr(x, "min") when the data carry it, so a category below
          # every observed value can be declared. The frame keeps it, so
          # new data are coded from it too (brms recodes them from the
          # observed minimum, its own inconsistency, brms-40)
          amin <- if (is.name(mexpr)) attr(data[[as.character(mexpr)]], "min")
          if (!is.null(amin)) {
            if (!is.numeric(amin) || length(amin) != 1L || !is.finite(amin) ||
                amin != round(amin) || amin > mo_lo) {
              frm_stop("mo(", deparse1(mexpr), "): attr(", deparse1(mexpr),
                       ", \"min\") must be one whole number no larger than ",
                       "the smallest value, ", mo_lo, call. = FALSE)
            }
            mo_lo <- amin
          }
          codes <- as.integer(v - mo_lo)
          D_mo <- max(codes)
          mo_levels <- NULL
        }
        # Two categories (D = 1) are brms's Jmo = 1: a simplex of one
        # weight, fixed at 1, so the term is its coefficient times the
        # code and has no free coordinate. One category (D = 0) is Jmo =
        # 0: the term is 0 on every row, and the data do not determine
        # its coefficient.
        sp <- mo_sp[[ei]]
        for (cj in seq_along(sp$labels)) {
          # one simplex per COLUMN, never shared between a main effect
          # and an interaction on the same variable, nor between the
          # levels of a factor it is crossed with: brms fits each column
          # of its sp model matrix with its own simplex and coefficient
          zname <- paste0("zeta", length(extras) + 1L)
          extras[[zname]] <- numeric(max(D_mo - 1L, 0L))
          lab <- sp$labels[[cj]]
          X <- cbind(X, matrix(0, nrow(X), 1,
                               dimnames = list(NULL, lab)))
          mo_info[[length(mo_info) + 1L]] <- list(
            expr = mexpr, codes = codes, D = D_mo, levels = mo_levels,
            min = mo_lo, zeta = zname, col = ncol(X), label = lab,
            mult = sp$mult[[cj]], mult_expr = ent$mult,
            mm_col = sp$mm_col[[cj]]
          )
        }
      }

      # mi(x) predictor terms: one coefficient (zero placeholder column,
      # as with mo); the values are observed-or-latent, supplied by the
      # objective and the numeric prediction paths
      mi_info <- list()
      # brms enumerates mi() terms in terms() order too, so `mi(x) * z`
      # gives the main effect a column before its interaction and
      # `variables()` reads bsp_<resp>_mi<x> before bsp_<resp>_mi<x>:z,
      # which is brms's order
      for (ent in mo_terms_in_brms_order(dp[["miterms"]] %||% list())) {
        vn <- deparse1(ent$expr)
        tgt <- spec$responses[[vn]]
        if (is.null(tgt) || !isTRUE(tgt$aterms[["mi"]])) {
          frm_stop("mi(", vn, ") needs a matching imputation model: ",
                   "add bf(", vn, " | mi() ~ ...)", call. = FALSE)
        }
        if (identical(vn, resp$resp_name)) {
          frm_stop("mi(", vn, ") cannot appear in its own model",
                   call. = FALSE)
        }
        mult <- NULL
        if (!is.null(ent$mult)) {
          mult <- check_special_mult(eval(ent$mult, mf, resp$formula_env),
                                     ent$mult, "mi")
        }
        # brms's name for mi(x, idx = g) is its rename(), "mixidxEQg"
        lab <- paste0("mi", vn,
                      if (!is.null(ent$idx)) {
                        paste0("idxEQ", deparse1(ent$idx))
                      },
                      if (!is.null(ent$mult)) {
                        paste0(":", deparse1(ent$mult))
                      } else "")
        X <- cbind(X, matrix(0, nrow(X), 1, dimnames = list(NULL, lab)))
        mi_info[[length(mi_info) + 1L]] <- list(
          var = vn, col = ncol(X), label = lab,
          mult = mult, mult_expr = ent$mult,
          # brms's idxl: the row of `vn` each row here reads, when the
          # two responses do not share their rows (R/subset.R)
          idx_expr = ent$idx,
          idxl = mi_idx_rows(ent, vn, resp, tgt, mf, index_vals, sub_rows)
        )
      }

      # me() terms: zero placeholder columns, filled from the latent
      # values by the objective and the post-fit paths (R/me.R)
      mec <- me_lp_columns(dp, me_fr, X, mf, resp$formula_env)
      X <- mec$X
      me_info <- mec$info

      # Category-specific ordinal effects cs(x): K-1 coefficients per
      # design COLUMN (extras), entering the threshold-specific
      # predictors. A factor or character term is several columns, as it
      # is in brms, so the term's model matrix is kept beside the
      # columns for the newdata paths to recode against.
      cs_info <- list()
      cs_mm <- list()
      if (length(dp[["csterms"]] %||% list())) {
        check_cs_target(resp$family, dp[["name"]],
                        paste0("cs(", deparse1(dp[["csterms"]][[1L]]), ")"))
        for (ti in seq_along(dp[["csterms"]])) {
          cexpr <- dp[["csterms"]][[ti]]
          cd <- cs_term_design(cexpr, mf, resp$formula_env)
          cs_mm[[ti]] <- cd[setdiff(names(cd), "X")]
          for (j in seq_len(ncol(cd[["X"]]))) {
            csname <- paste0("bcs", length(extras) + 1L)
            extras[[csname]] <- numeric(cs_nthres())
            cs_info[[length(cs_info) + 1L]] <- list(
              vals = as.numeric(cd[["X"]][, j]), par = csname,
              label = paste0("cs", cd[["colnames"]][j]),
              expr = cexpr, tid = ti, col = j
            )
          }
        }
        check_cs_identified(X, cs_info, lp_key, mo_info)
      }
      cs_re <- any(vapply(dp[["re"]] %||% list(),
                          function(z) !is.null(z[["cs_lhs"]]), NA))
      if (length(cs_info) || cs_re) {
        cs_fam <- cs_target_family(resp$family, dp[["name"]])
        # brms 2.23.0 fits cs() on the two families with ordered
        # thresholds and warns in these words (brms:::check_cs(), once
        # per predictor). The reason is that a
        # row's thresholds can cross, which the second sentence says. It
        # comes after the refusals, so that a model refused for another
        # reason does not also warn
        if (cs_fam[["family"]] %in% ord_ordered_families) {
          frm_warning("Category specific effects for this family should ",
                      "be considered experimental and there may be convergence ",
                      "issues. cs() moves each threshold of a row by its ",
                      "own amount, so under ", cs_fam[["family"]], "() a ",
                      "row's thresholds can cross; such a row has no ",
                      "category distribution: its density and fitted() ",
                      "probabilities are NaN, and simulate() gives NA",
                      call. = FALSE)
        }
      }

      # `paste()` recycles to the LONGEST argument, so a design with no
      # columns at all - `b ~ 0 + (1 | g)`, a parameter that is purely a
      # random effect - used to come back from these two lines as the
      # single name "b_". The parameter template then carried a
      # coefficient no linear predictor indexed (`idx` stayed empty), it
      # entered no likelihood, and the outer Hessian was singular in
      # exactly that direction: `vcov()` and every standard error came
      # back NaN with "the model is probably overparameterized".
      cn <- colnames(X)
      # brms's get_model_matrix() renames the columns with check_dup, so
      # `y ~ Intercept + x` is refused there: `(Intercept)` and the
      # covariate `Intercept` would share the parameter name b_Intercept
      if (length(cn)) brms_rename(cn, check_dup = TRUE)
      if (length(cn)) {
        if (!identical(dp[["name"]], "mu")) {
          cn <- paste(dp[["name"]], cn, sep = "_")
        }
        # the shared nu of a Student-t rescor model belongs to no one
        # response, so it is named as in a univariate model
        if (length(spec$responses) > 1 && !isTRUE(dp[["shared"]])) {
          cn <- paste(resp$resp_name, cn, sep = "_")
        }
      } else {
        cn <- character(0)
      }
      if (par_name == "beta") {
        idx <- length(beta_names) + seq_len(ncol(X))
        beta_names <- c(beta_names, cn)
      } else {
        idx <- length(betad_names) + seq_len(ncol(X))
        betad_names <- c(betad_names, cn)
        if (!is.null(dp[["constant"]])) {
          betad_fixed_idx <- c(betad_fixed_idx, idx)
        }
      }

      linpreds[[lp_key]] <- list(
        resp = resp$resp_name,
        dpar = dp[["name"]],
        X = X,
        n_param_cols = n_param_cols,
        param_colnames = param_colnames,
        alias_null = alias_null,
        dropped_colnames = dropped_colnames,
        Z = NULL,               # filled in phase 3
        par = par_name,
        idx = idx,
        offset = if (!is.null(off)) as.numeric(off),
        link = dp[["link"]],
        terms = tt,
        xlevels = xlev,
        contrasts = contr,
        smooths = sm_info,
        gps = gp_info,
        mo = mo_info,
        # what a newdata row's mo() multipliers are rebuilt from
        mo_mm = attr(mo_sp, "mm"),
        mi = mi_info,
        me = me_info,
        cs = cs_info,
        cs_mm = cs_mm,
        comp_ids = comp_ids,
        constant = dp[["constant"]],
        # FALSE: the intercept is class "b" and not centered (brms's
        # `0 + Intercept` and `center = FALSE`); see rsv_intercept_fixed()
        center = !isFALSE(dp[["center"]]),
        shared = isTRUE(dp[["shared"]]),
        # newdata gets brms's column of ones too; see rsv_lower_fill()
        rsv_lower = isTRUE(dp[["rsv_lower"]])
      )
      if (cs_re) {
        for (k in seq_len(cs_nthres())) {
          lp <- cs_group_lp(linpreds[[lp_key]], k, resp$formula_env)
          key_k <- linpred_key(resp$resp_name, lp[["dpar"]])
          at_k <- vapply(components[comp_ids], function(cp) {
            identical(cp$lp_key, key_k)
          }, NA)
          lp[["comp_ids"]] <- comp_ids[at_k]
          linpreds[[key_k]] <- lp
        }
        linpreds[[lp_key]][["comp_ids"]] <-
          comp_ids[vapply(components[comp_ids], function(cp) {
            identical(cp$lp_key, lp_key)
          }, NA)]
      }
    }
    # bf(sigma1 = "sigma2"): the equated dpar is its target's predictor
    # under its own name, so it reads the target's coefficients and adds
    # none. The target may come later in the family's order, hence the
    # second pass.
    for (dp in resp$dpars) {
      if (is.null(dp[["equate"]])) next
      lp <- linpreds[[linpred_key(resp$resp_name, dp[["equate"]])]]
      lp[["dpar"]] <- dp[["name"]]
      lp[["link"]] <- dp[["link"]]
      lp[["equate"]] <- dp[["equate"]]
      linpreds[[linpred_key(resp$resp_name, dp[["name"]])]] <- lp
    }
  }
  mf <- mf_all
  n <- n_all

  ## Phase 2: components -> blocks. Components sharing an |ID| key merge
  ## into one block - unstructured by default, or one gr_cov/gr_prec
  ## Kronecker block when every linked term carries the same known
  ## covariance; everything else gets its own block.
  comp_group <- integer(length(components))
  id_keys <- vapply(components, function(cp) cp$id %||% "", "")
  group_defs <- list()
  for (ci in seq_along(components)) {
    key <- id_keys[ci]
    if (key != "" && key %in% names(group_defs)) {
      group_defs[[key]] <- c(group_defs[[key]], ci)
    } else if (key != "") {
      group_defs[[key]] <- ci
    } else {
      group_defs[[paste0(".solo", ci)]] <- ci
    }
  }

  re_blocks <- list()
  comp_block <- integer(length(components))   # component -> block index
  comp_offset <- integer(length(components))  # coef offset within level
  n_b <- 0L      # parameter space (rr blocks hold factors here)
  n_c <- 0L      # coefficient space (the Z columns)
  n_theta <- 0L
  has_rr <- FALSE
  has_expand <- FALSE

  for (gd in group_defs) {
    cps <- components[gd]
    mrg_kron <- NULL   # rebuilt at the MERGED dimension, not cps[[1]]'s
    mrg_Qk <- NULL
    if (length(cps) > 1L) {
      cs_set <- unique(vapply(cps, `[[`, "", "covstruct"))
      if ("rr" %in% cs_set) {
        frm_stop("rr() terms cannot share an |ID| key", call. = FALSE)
      }
      lv <- cps[[1]]$levels
      for (cp in cps) {
        if (!identical(cp$levels, lv)) {
          frm_stop("|ID|-linked terms must share identical grouping-factor ",
                   "levels (", cps[[1]]$label, " vs ", cp$label, ")",
                   if (length(sub_rows)) {
                     paste0(". A response with subset() has the levels ",
                            "its own rows carry, and brms's levels of the ",
                            "whole data are not followed here")
                   }, call. = FALSE)
        }
      }
      check_id_mm_weights(cps)
      D <- sum(vapply(cps, `[[`, 0L, "dim"))
      n_levels <- cps[[1]]$n_levels
      # A merged group of gr(cov =) / gr(prec =) terms is ONE Kronecker
      # block of the total merged dimension: b ~ N(0, A (x) Sigma) with
      # Sigma unstructured across the merged coefficients. That is the
      # same joint density as writing the traits long with a single
      # (0 + trait | gr(id, cov = A)) term, so the two spellings agree.
      # check_id_covstructs() already refused a key that mixes
      # structures; what is left to verify is that the cov = expressions
      # RESOLVE to the same matrix, which per-formula environments can
      # make them not do.
      if (length(cs_set) == 1L && cs_set %in% c("gr_cov", "gr_prec")) {
        cs_name <- cs_set
        akey <- if (cs_name == "gr_cov") "aux_A" else "aux_Q"
        for (cp in cps[-1]) {
          if (!same_structural_matrix(cps[[1]][[akey]], cp[[akey]])) {
            frm_stop("|ID|-linked ",
                     if (cs_name == "gr_cov") "gr(cov = )" else "gr(prec = )",
                     " terms must resolve to the same matrix (",
                     cps[[1]]$label, " vs ", cp$label,
                     "). The terms merge into one Kronecker block, which ",
                     "carries a single relationship matrix; put it in ",
                     "data2 so every formula resolves the same object.",
                     call. = FALSE)
          }
        }
        if (cs_name == "gr_cov") {
          mrg_kron <- kron_cov_index(D, n_levels)
        } else {
          mrg_Qk <- kron_prec_parts(cps[[1]]$aux_Q, D)
        }
      } else if (all(cs_set == "us")) {
        cs_name <- "us"
      } else if (length(cs_set) == 1L &&
                   startsWith(cps[[1L]]$id, cs_group_id)) {
        # the thresholds of one group-level cs() term
        cs_name <- cs_set
      } else {
        # Unreachable through parse_spec(), which refuses a mixed key
        # up front. Kept because the failure mode it guards is silent:
        # falling through to "us" here would drop a relationship matrix
        # into a density that never reads it.
        frm_stop("|ID|-linked terms mix covariance structures (",
                 paste(cs_set, collapse = ", "),
                 "), which a single merged block cannot carry",
                 call. = FALSE)
      }
      cnms <- unlist(lapply(cps, function(cp) {
        nm <- cs_coef_name(cp$cnms, cp$cs_k)
        if (startsWith(cp$id, cs_group_id)) return(nm)
        paste0(if (is.null(cp$cs_k)) cp$lp_key else
          linpred_key(cp$resp, cp$dpar), ":", nm)
      }))
      labs <- unique(vapply(cps, `[[`, "", "label"))
      label <- paste0(paste(labs, collapse = " + "),
                      if (!startsWith(cps[[1L]]$id, cs_group_id)) " [ID]")
      rank_k <- NULL
    } else {
      cp <- cps[[1]]
      D <- cp$dim
      cs_name <- cp$covstruct
      cnms <- cp$cnms
      label <- cp$label
      n_levels <- cp$n_levels
      rank_k <- cp$rank
    }
    # what the structure reads to count its parameters: the block's
    # size, and for a gp() its input dimension count, for an rr() its
    # rank, for a field its fixed data (the car() type decides whether
    # there is a mixing parameter)
    proto <- list(covstruct = cs_name, dim = D, rank = rank_k,
                  n_levels = n_levels, gp_D = cps[[1]]$gp_D,
                  gp_iso = cps[[1]]$gp_iso, aux = cps[[1]]$aux,
                  expands = cps[[1]]$expands)
    if (cs_name == "rr") {
      if (is.null(rank_k) || rank_k > D) {
        frm_stop("rr(): the rank d must not exceed the term dimension (",
                 D, ")", call. = FALSE)
      }
      has_rr <- TRUE
      nb_k <- rank_k * n_levels
    } else if (cs_name == "latres") {
      # a chain with a state before each group's first row has more
      # latents than rows
      nb_k <- cps[[1]]$aux[["m"]]
    } else {
      nb_k <- D * n_levels
    }
    npar_k <- cs_block_npar(cs_name, proto)
    # a block whose coefficients are its parameters mapped (esicar's,
    # centered) tells the frame that expand_b() must run
    has_expand <- has_expand || isTRUE(cps[[1]]$expands) ||
      identical(cs_name, "gp")
    blk_i <- length(re_blocks) + 1L
    ofs <- 0L
    for (k in seq_along(gd)) {
      comp_block[gd[k]] <- blk_i
      comp_offset[gd[k]] <- ofs
      ofs <- ofs + cps[[k]]$dim
    }
    re_blocks[[blk_i]] <- list(
      covstruct = cs_name,
      dim = D,
      rank = rank_k,
      dist_nu = cps[[1]]$dist_nu,
      # gr(g, by = f): which by-level this block is (R/gr-by.R)
      by = cps[[1]]$by,
      n_levels = n_levels,
      b_idx = n_b + seq_len(nb_k),
      c_idx = n_c + seq_len(D * n_levels),
      theta_idx = n_theta + seq_len(npar_k),
      levels = cps[[1]]$levels,
      brms_levels = cps[[1]]$brms_levels,
      aux_A = cps[[1]]$aux_A,
      aux_D = cps[[1]]$aux_D,
      aux_D2 = cps[[1]]$aux_D2,
      aux_kron = mrg_kron %||% cps[[1]]$aux_kron,
      aux_Q = cps[[1]]$aux_Q,
      aux_Qk = mrg_Qk %||% cps[[1]]$aux_Qk,
      aux = cps[[1]]$aux,
      expands = cps[[1]]$expands,
      # the package that owns the structure, so that a fit read where it
      # is absent is refused by its name (require_structure_packages())
      covstruct_package = cs_entry(cs_name)[["package"]],
      aux_omega = cps[[1]]$aux_omega,
      gp_order = cps[[1]]$gp_order,
      gp_D = cps[[1]]$gp_D,
      gp_iso = cps[[1]]$gp_iso,
      gp_cov = cps[[1]]$gp_cov,
      gp_spacing = cps[[1]]$gp_spacing,
      gp_span = cps[[1]]$gp_span,
      gp_vars = cps[[1]]$gp_vars,
      gp_dmax = cps[[1]]$gp_dmax,
      gp_lscale_div = cps[[1]]$gp_lscale_div,
      gp_brms = cps[[1]]$gp_brms,
      cnms = cnms,
      group_name = cps[[1]]$group_name,
      sm_term = cps[[1]]$sm_term,
      term_label = label,
      dpar = cps[[1]]$dpar,
      components = lapply(seq_along(gd), function(k) {
        out <- list(lp_key = cps[[k]]$lp_key, offset = comp_offset[gd[k]],
                    dim = cps[[k]]$dim, bar = cps[[k]]$bar,
                    mm = cps[[k]]$mm, by = cps[[k]]$by,
                    cnms = cps[[k]]$cnms, label = cps[[k]]$label)
        # cmc = FALSE on this term, which a prediction has to repeat
        if (isTRUE(cps[[k]][["cmc_intercept"]])) {
          out[["cmc_intercept"]] <- TRUE
        }
        # and the contrasts it was coded with (re_term_contrasts())
        if (!is.null(cps[[k]][["contrasts"]])) {
          out[["contrasts"]] <- cps[[k]][["contrasts"]]
        }
        # a || or cor = FALSE term as written, which messages name it by
        # (block_written_label())
        if (!is.null(cps[[k]][["written_text"]])) {
          out[["written_text"]] <- cps[[k]][["written_text"]]
        }
        # its group-level mo() columns, which a prediction scales too
        if (!is.null(cps[[k]][["mo_re"]])) {
          out[["mo_re"]] <- cps[[k]][["mo_re"]]
        }
        # the threshold whose predictor it enters (cs_component_split())
        if (!is.null(cps[[k]][["cs_k"]])) out[["cs_k"]] <- cps[[k]][["cs_k"]]
        # one column of its bar's design (gr_known_split())
        if (!is.null(cps[[k]][["col_pick"]])) {
          out[["col_pick"]] <- cps[[k]][["col_pick"]]
        }
        out
      })
    )
    n_b <- n_b + nb_k
    n_c <- n_c + D * n_levels
    n_theta <- n_theta + npar_k
  }

  # brms's one Student-t latent scale per grouping factor
  re_blocks <- student_share_sets(re_blocks)

  ## Phase 3: per-linpred Z over the full b vector; resolve smooth block
  ## ids; assemble the parameter template.
  for (key in names(linpreds)) {
    lp <- linpreds[[key]]
    if (length(lp[["comp_ids"]])) {
      ii <- integer(0); jj <- integer(0); xx <- numeric(0)
      for (ci in lp[["comp_ids"]]) {
        cp <- components[[ci]]
        bk <- re_blocks[[comp_block[ci]]]
        Tk <- methods::as(cp$Zlocal, "TsparseMatrix")
        loc_col <- Tk@j + 1L
        lev <- (loc_col - 1L) %/% cp$dim + 1L
        cf <- (loc_col - 1L) %% cp$dim + 1L
        glob <- bk[["c_idx"]][(lev - 1L) * bk[["dim"]] + comp_offset[ci] + cf]
        ii <- c(ii, Tk@i + 1L)
        jj <- c(jj, glob)
        xx <- c(xx, Tk@x)
      }
      # a subset() response has its own number of rows
      lp[["Z"]] <- Matrix::sparseMatrix(
        i = ii, j = jj, x = xx,
        dims = c(nrow(components[[lp[["comp_ids"]][1L]]]$Zlocal), n_c))
      lp[["Z_mo"]] <- mo_re_link(lp, components, re_blocks, comp_block,
                                 comp_offset)
    }
    if (length(lp[["smooths"]])) {
      lp[["smooths"]] <- lapply(lp[["smooths"]], function(si) {
        si$block_ids <- comp_block[si$comp_ids]
        si
      })
    }
    if (length(lp[["ps_terms"]] %||% list())) {
      lp[["ps_terms"]] <- lapply(lp[["ps_terms"]], function(pt) {
        bk <- re_blocks[[comp_block[pt[["comp_id"]]]]]
        pt[["block_id"]] <- comp_block[pt[["comp_id"]]]
        # coefficient space, not parameter space: an rr block elsewhere
        # in the same model makes the two differ, and the closure reads
        # the expanded vector. `b_idx` is kept as well because the joint
        # covariance's rows are the PARAMETER vector.
        pt[["c_idx"]] <- bk[["c_idx"]]
        pt[["b_idx"]] <- bk[["b_idx"]]
        pt
      })
    }
    if (length(lp[["gps"]])) {
      lp[["gps"]] <- lapply(lp[["gps"]], function(gi) {
        gi$block_id <- comp_block[gi$comp_id]
        gi
      })
    }
    lp[["comp_ids"]] <- NULL
    linpreds[[key]] <- lp
  }

  for (bk in re_blocks) cs_check_block(bk)
  par_template <- list(beta = stats::setNames(numeric(length(beta_names)),
                                              beta_names))
  if (length(betad_names)) {
    par_template[["betad"]] <- stats::setNames(numeric(length(betad_names)),
                                          betad_names)
  }
  if (n_b) par_template[["b"]] <- numeric(n_b)
  if (n_theta) {
    th0 <- numeric(n_theta)
    for (bk in re_blocks) {
      th0[bk[["theta_idx"]]] <- cs_entry(bk[["covstruct"]])$start(bk)
    }
    par_template[["theta"]] <- th0
  }
  if (n_thetaac) {
    # R-side residual correlation parameters. They are covariance
    # parameters, so they stay OUTER under REML exactly as theta does:
    # REML integrates the mu fixed effects and nothing else.
    thac0 <- numeric(n_thetaac)
    for (ac in autocor) thac0[ac[["theta_idx"]]] <- autocor_start(ac)
    par_template[["thetaac"]] <- thac0
  }
  if (spec$rescor) {
    K <- length(spec$responses)
    par_template[["thetar"]] <- numeric(K * (K - 1L) / 2L)
  }
  if (n_miss) par_template[["miss"]] <- miss_init
  if (!is.null(me_fr)) {
    par_template[["meanme"]] <- me_fr$meanme
    par_template[["logsdme"]] <- me_fr$logsdme
    if (me_fr$n_thetame) {
      par_template[["thetame"]] <- numeric(me_fr$n_thetame)
    }
  }
  for (nm in names(extras)) {
    if (nm %in% names(par_template)) {
      frm_stop("Extra-parameter name collides with the template: ", nm,
               call. = FALSE)
    }
    par_template[[nm]] <- extras[[nm]]
  }

  # Constant dpars: fix their betad entries at link(constant) via map.
  map <- list()
  if (length(betad_fixed_idx)) {
    mp <- seq_along(par_template[["betad"]])
    mp[betad_fixed_idx] <- NA
    map$betad <- factor(mp)
    for (lp in linpreds) {
      if (!is.null(lp[["constant"]])) {
        par_template[["betad"]][lp[["idx"]]] <-
          lp[["link"]]$linkfun(lp[["constant"]])
      }
    }
  }

  # A refusal that depends on the DESIGN rather than on the response
  # cannot be stated from valid_y(): the predictors do not exist yet
  # when that runs. The frame handed over is the assembled one minus
  # the parameter template, which is built below this point.
  frame_so_far <- list(spec = spec, n_obs = n, y = y, y_levels = y_levels,
                       aterm_values = aterm_values, linpreds = linpreds,
                       re_blocks = re_blocks, blocks = blocks,
                       autocor = autocor, data_frame = mf,
                       # the supported way for a check outside this
                       # package to reach a linear predictor, so the key
                       # format of `linpreds` stays ours to change
                       linpred = function(resp_name, dpar) {
                         linpreds[[linpred_key(resp_name, dpar)]]
                       })

  # Checks contributed from another package run first: a feature that
  # adds its own syntax refuses its own data problems before a family
  # gets to speak about the response.
  run_frame_checks(spec, frame_so_far)

  for (resp_ in spec$responses) {
    cf_ <- fam_structure(resp_$family)[["check_frame"]]
    if (!is.null(cf_)) cf_(spec, frame_so_far)
  }

  out <- structure(
    list(spec = spec, n_obs = n, y = y, y_levels = y_levels,
         aterm_values = aterm_values,
         linpreds = linpreds, re_blocks = re_blocks,
         n_c = n_c, has_rr = has_rr, has_expand = has_rr || has_expand,
         mi_map = mi_map, me = me_fr, blocks = blocks,
         autocor = autocor,
         par_template = par_template, map = map,
         betad_fixed_idx = betad_fixed_idx,
         extra_names = names(extras),
         extra_map = if (length(extra_map)) extra_map,
         predvar_map = predvar_map,
         sparse_x = isTRUE(sparse_x),
         # a refit inside the package keeps the fit's choice
         drop_unused_levels = drop_unused_levels,
         data_frame = mf,
         raw_vars = frame_raw_vars(mf, data, raw_rhs(spec, rhs_comb), env),
         na_action = attr(mf, "na.action") %||%
           refit_na_rows(refit_na_action, na.action),
         # subset(): the rows of `data_frame` each such response uses,
         # and the rows before a univariate model's cut, for nobs()
         subset_rows = if (length(sub_rows)) sub_rows,
         nobs_data = if (!is.null(uni_rows)) n_data,
         subset_cut = subset_cut_data(mf_uncut, uni_rows, data,
                                      raw_rhs(spec, rhs_comb), env),
         data_vars = intersect(all.vars(raw_rhs(spec, rhs_comb)),
                               data_names)),
    class = "frmtmb_frame"
  )
  # brms refuses a group-level effect given twice (frame_re()), and the
  # two copies would share every name this package reports
  brms_check_re_dups(list(frame = out, spec = spec))
  out
}

#' @export
print.frmtmb_frame <- function(x, ...) {
  frm_check_dots(...)
  cat("<frmtmb frame> ", x$n_obs, " observations, ",
      length(x$spec$responses), " response(s)\n", sep = "")
  for (lp in x$linpreds) {
    cat("  ", lp[["resp"]], ".", cs_coef_name(lp_owner_dpar(lp), lp[["cs_k"]]),
        ": X[", nrow(lp[["X"]]), " x ", ncol(lp[["X"]]), "]", sep = "")
    if (!is.null(lp[["Z"]])) cat(", Z[",
                                 nrow(lp[["Z"]]), " x ", ncol(lp[["Z"]]), "]",
                            sep = "")
    # a design of no column has no coefficient to point at
    if (length(lp[["idx"]])) {
      cat(" -> ", lp[["par"]], "[", min(lp[["idx"]]), ":", max(lp[["idx"]]),
          "]", sep = "")
    }
    if (!is.null(lp[["constant"]])) cat("  (fixed at ",
                                        lp[["constant"]], ")", sep = "")
    cat("\n")
  }
  for (bk in x$re_blocks) {
    cat("  RE block: ", bk[["term_label"]], " [",
                           bk[["covstruct"]], "] dim=", bk[["dim"]],
        " levels=", bk[["n_levels"]], "\n", sep = "")
  }
  for (ac in x$autocor %||% list()) {
    cat("  R-side: ", ac[["block_label"]], " [",
                                     ac[["struct"]], "] times=", ac[["d"]],
        " groups=", ac[["n_groups"]], " patterns=", length(ac[["patterns"]]),
        "\n", sep = "")
  }
  cat("  parameters:",
      paste0(names(x$par_template), "(",
             lengths(x$par_template), ")", collapse = ", "), "\n")
  invisible(x)
}
