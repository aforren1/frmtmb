# brms's thres() addition term for the ordinal families, and brms's
# threshold structures.
#
# `y | thres(x, gr) ~ ...` does two things in brms. `x` sets the number
# of thresholds, for a response whose top categories are not all
# observed. `gr` gives every level of a factor a threshold vector of its
# own, merged into one parameter vector, with the number of thresholds
# allowed to differ by level ("grouped thresholds"). The linear
# predictor is shared.
#
# A count alone changes nothing but the length of the threshold vector,
# so it reaches the existing densities through `extra_pars`. Groups
# change the density: a row's thresholds are a slice of the merged
# vector, and the slice has a length of its own. Those densities are
# built here, once the response is in hand, by the ordinal families'
# `family_finalize()` slot, and the resolved layout rides on the family
# object as `fam[["thres"]]`, where prediction and simulation on new
# data read it back.
#
# The constructor's `threshold` argument picks how each threshold
# vector is parameterized, as in brms 2.23.0 (`brms:::stan_thres()`):
#
#   flexible     one parameter per threshold. The ordered families
#                (cumulative, hurdle_cumulative) hold them as the first
#                threshold and log increments, the others as the
#                thresholds themselves.
#   equidistant  two per vector, the first threshold and the distance
#                `delta` between neighbors: tau_k = tau_1 + (k - 1)
#                delta. brms bounds delta below by 0 for the ordered
#                families, so frmtmb holds log(delta) there.
#   sum_to_zero  thresholds that sum to zero. brms declares all nthres
#                of them and centers, which leaves one direction the
#                likelihood does not see and that only its prior
#                places; frmtmb estimates the nthres - 1 free
#                directions: log increments for an ordered vector, and
#                the first nthres - 1 thresholds otherwise, the last
#                being minus their sum.
#
# The two structures other than flexible need the threshold count to map
# the internal vector to the thresholds, and the count is a fact of the
# response. So the finalizer builds them too.

#' The group codes of a `thres(gr = )` factor, with the levels attached.
#'
#' brms reads the grouping variable through `factor()`, so a character
#' vector takes the sorted order and a factor keeps its own, and it
#' refuses a variable that is not factor-like. The levels are carried as
#' an attribute so that the family can name its thresholds; the tape
#' only ever sees the codes.
#'
#' @noRd
thres_group_codes <- function(v) {
  if (!(is.factor(v) || is.character(v) || is.logical(v))) {
    frm_stop("Variable 'gr' in 'thres' needs to be factor-like. ",
             "thres(gr = ) gives each level its own threshold vector, so ",
             "it takes a factor, a character or a logical variable, not ",
             arg_desc(v), call. = FALSE)
  }
  f <- factor(v)
  structure(as.numeric(f), thres_levels = levels(f))
}

#' The number of internal parameters one threshold vector of `k`
#' thresholds takes under a structure.
#'
#' @noRd
thres_raw_len <- function(type, k) {
  k <- as.integer(k)
  switch(type,
    flexible = k,
    equidistant = rep(2L, length(k)),
    sum_to_zero = k - 1L,
    frm_stop("Internal error: unknown threshold structure '", type, "'",
             call. = FALSE))
}

#' The layout of the merged threshold vector: per group, its count and
#' where its slice starts and ends, among the thresholds (`start`,
#' `end`) and among the internal parameters (`rstart`, `rend`), which
#' differ unless the structure is `"flexible"`.
#'
#' @noRd
thres_layout <- function(nthres, type = "flexible") {
  nthres <- as.integer(nthres)
  end <- cumsum(nthres)
  rlen <- thres_raw_len(type, nthres)
  rend <- cumsum(rlen)
  list(nthres = nthres, start = end - nthres + 1L, end = end,
       G = length(nthres), K1max = max(nthres), type = type,
       rlen = rlen, rstart = rend - rlen + 1L, rend = rend)
}

#' Whether a family carries grouped thresholds.
#'
#' @noRd
thres_grouped <- function(fam) {
  isTRUE(fam[["thres"]][["grouped"]])
}

#' The group code of every row, as the density indexes it.
#'
#' @noRd
thres_row_groups <- function(aterms, n) {
  gi <- aterms[["thres_gr"]]
  if (is.null(gi) || length(gi) != n) {
    frm_stop("This ordinal model has grouped thresholds, thres(gr = ), and ",
             "the rows reached the density without their group. Supply ",
             "the grouping variable in newdata", call. = FALSE)
  }
  as.integer(gi)
}

#' The merged internal vector mapped to the thresholds, one slice per
#' group, under the layout's structure. Under `"flexible"` cumulative
#' holds each slice as (first threshold, log increments) and sratio,
#' cratio and acat hold the thresholds themselves. The loop runs over
#' the parameter layout, not over rows, and works on the tape and on
#' plain doubles alike.
#'
#' @noRd
thres_tau <- function(raw, lay, ordered) {
  type <- lay$type %||% "flexible"
  if (identical(type, "flexible")) {
    if (!ordered) return(raw)
    "[<-" <- RTMB::ADoverload("[<-")
    tau <- raw
    for (g in seq_len(lay$G)) {
      s <- lay$start[g]
      e <- lay$end[g]
      if (e > s) for (k in (s + 1L):e) tau[k] <- tau[k - 1L] + exp(raw[k])
    }
    return(tau)
  }
  "c" <- RTMB::ADoverload("c")
  out <- NULL
  for (g in seq_len(lay$G)) {
    r <- if (lay$rlen[g] > 0L) raw[lay$rstart[g]:lay$rend[g]]
    tg <- thres_slice_tau(r, lay$nthres[g], type, ordered)
    out <- if (is.null(out)) tg else c(out, tg)
  }
  out
}

#' One threshold vector of `k` thresholds from its internal parameters
#' `r`, under `"equidistant"` or `"sum_to_zero"` (see the head of this
#' file). Written over arithmetic RTMB overloads, so it tapes.
#'
#' @noRd
thres_slice_tau <- function(r, k, type, ordered) {
  "c" <- RTMB::ADoverload("c")
  if (identical(type, "equidistant")) {
    d <- if (ordered) exp(r[2L]) else r[2L]
    return(r[1L] + (seq_len(k) - 1) * d)
  }
  # sum_to_zero: a vector of one threshold is that threshold at zero
  if (k == 1L) return(0)
  if (ordered) {
    u <- c(0, cumsum(exp(r)))
    return(u - sum(u) / k)
  }
  c(r, -sum(r))
}

#' The threshold block an ordinal linear predictor reads, or `NULL` for
#' any other predictor.
#'
#' An ordinal family's `mu` reads the response's `tau_raw`. Component
#' `k` of an ordinal mixture reads its own `tau_raw<k>` through its own
#' family, or, under `order = "mu"`, the `tau_raw` every component
#' shares through a view of its family whose maps start from the shared
#' vector (`mixture_build_ordinal()`). Every post-fit path that names,
#' maps or places a prior on thresholds goes through here, so that a
#' mixture's blocks are found where a plain family's one is.
#'
#' `comp` is the template name, `fam` the family whose `post` maps and
#' `thres` layout describe the block, `k` the component (`NULL` outside
#' a mixture), `shared` whether other components read the same block,
#' and `prior_dpar` the dpar brms's prior rows give it: `""` for a
#' plain family and for the shared vector, which brms's `fixed_Intercept`
#' carries at the top level, and `mu<k>` otherwise.
#'
#' @noRd
ord_lp_block <- function(frame, spec, lp) {
  rs <- spec$responses
  r <- if (is.null(lp[["resp"]])) rs[[1L]] else rs[[lp[["resp"]]]]
  fam <- r[["family"]]
  if (!identical(fam[["type"]], "ordinal")) return(NULL)
  rn <- r[["resp_name"]]
  mx <- fam[["mix"]][["ord"]]
  if (is.null(mx)) {
    if (!identical(lp[["dpar"]], "mu")) return(NULL)
    return(list(comp = extra_tpl_name(frame, rn, "tau_raw"), fam = fam,
                k = NULL, shared = FALSE, prior_dpar = "",
                ordered = fam[["family"]] %in% ord_ordered_families))
  }
  k <- match(lp[["dpar"]], paste0("mu", seq_len(mx$K)))
  if (is.na(k)) return(NULL)
  shared <- isTRUE(mx$shared)
  list(comp = extra_tpl_name(frame, rn, mx$tau_names[k]),
       fam = mx$views[[k]], k = k, shared = shared,
       prior_dpar = if (shared) "" else lp[["dpar"]],
       # the shared vector is ordered when any component's is, as brms
       # declares fixed_Intercept
       ordered = if (shared) isTRUE(mx$ordered_sh) else
         mx$comps[[k]][["family"]] %in% ord_ordered_families)
}

#' The threshold block a class `"Intercept"` or `"delta"` prior with
#' `dpar` addresses on one ordinal response, or `NULL` when none has
#' that `dpar`: `""` for a plain family and for the vector an
#' `order = "mu"` mixture shares (the first component's view of it),
#' `mu<k>` for component `k` of an `order = "none"` mixture, as brms
#' keys the rows.
#'
#' @noRd
ord_prior_block <- function(frame, spec, rspec, dpar) {
  for (b in ord_lp_blocks(frame, spec)) {
    if (!identical(b$lp[["resp"]] %||% rspec$resp_name, rspec$resp_name)) {
      next
    }
    if (identical(b$prior_dpar, dpar %||% "")) return(b)
  }
  NULL
}

#' Every ordinal linear predictor of a frame with its threshold block
#' (`ord_lp_block()`), in the frame's order, each as the block with the
#' predictor added as `lp`.
#'
#' @noRd
ord_lp_blocks <- function(frame, spec) {
  out <- list()
  for (lp in frame[["linpreds"]]) {
    b <- ord_lp_block(frame, spec, lp)
    if (!is.null(b)) out[[length(out) + 1L]] <- c(list(lp = lp), b)
  }
  out
}

#' Each slice of a merged threshold vector less its own mean, on the
#' tape and on plain doubles: what a sum-to-zero component of an
#' `order = "mu"` ordinal mixture does to the shared vector.
#'
#' @noRd
thres_center_slices <- function(tau, lay) {
  "c" <- RTMB::ADoverload("c")
  out <- NULL
  for (g in seq_len(lay$G)) {
    tg <- tau[lay$start[g]:lay$end[g]]
    tg <- tg - sum(tg) / lay$nthres[g]
    out <- if (is.null(out)) tg else c(out, tg)
  }
  out
}

#' The inverse of `thres_tau()`, from the merged thresholds back to the
#' internal vector, in plain doubles. A threshold vector that does not
#' have the layout's structure (equidistant thresholds that are not
#' equally spaced) is mapped by its first two thresholds, and one that
#' does not sum to zero by its free directions, so the result is only
#' meaningful for thresholds the structure can produce.
#'
#' @noRd
thres_raw_from_tau <- function(tau, lay, ordered) {
  type <- lay$type %||% "flexible"
  unlist(lapply(seq_len(lay$G), function(g) {
    tg <- tau[lay$start[g]:lay$end[g]]
    k <- lay$nthres[g]
    switch(type,
      flexible = ord_raw_from_tau(tg, ordered),
      equidistant = {
        d <- tg[2L] - tg[1L]
        c(tg[1L], if (ordered) log(d) else d)
      },
      sum_to_zero = if (ordered) log(diff(tg)) else tg[-k])
  }))
}

#' Start values for one threshold vector of `k` thresholds under a
#' structure, from the observed category frequencies `y` of its rows.
#'
#' @noRd
thres_start <- function(y, k, type, ordered, link) {
  if (identical(type, "flexible")) {
    return(ord_tau_init(y, ordered, link, K = k + 1L)$tau_raw)
  }
  # the thresholds the frequencies imply, then the structure's own
  # parameters closest to them
  tau0 <- ord_tau_init(y, ordered = FALSE, link, K = k + 1L)$tau_raw
  if (identical(type, "equidistant")) {
    d <- if (k > 1L) (tau0[k] - tau0[1L]) / (k - 1L) else 1
    return(c(tau0[1L], if (ordered) log(max(d, 0.05)) else d))
  }
  tc <- tau0 - mean(tau0)
  if (ordered) log(pmax(diff(tc), 0.05)) else tc[-k]
}

#' The number of thresholds on each group, from the data, following
#' brms's `extract_thres_names()`: the count `thres(x = )` gives, or the
#' highest category observed in the group less one. An ordered-factor
#' response counts the same way, because the levels no row takes are
#' dropped with the model frame, in brms as here (measured on brms
#' 2.23.0).
#'
#' @noRd
thres_counts <- function(y, x, gi, G, labels) {
  if (!is.null(x)) {
    if (any(!is.finite(x)) || any(x != round(x)) || any(x < 1)) {
      frm_stop("Number of thresholds must be a positive integer. ",
               "thres(x = ) takes the number of thresholds, one less than ",
               "the number of response categories", call. = FALSE)
    }
  }
  if (is.null(gi)) {
    if (is.null(x)) return(max(y) - 1L)
    if (length(x) > 1L) {
      frm_stop("Number of thresholds needs to be a single value. Without ",
               "gr = , one threshold vector serves every row, so thres() ",
               "takes one number; a per-row count needs thres(x, gr = )",
               call. = FALSE)
    }
    return(as.integer(x))
  }
  if (is.null(x)) {
    out <- vapply(seq_len(G), function(g) max(y[gi == g]) - 1, 0)
  } else if (length(x) == 1L) {
    out <- rep(x, G)
  } else {
    out <- vapply(seq_len(G), function(g) {
      v <- unique(x[gi == g])
      if (length(v) > 1L) {
        frm_stop("Number of thresholds should be unique for each group. ",
                 "Level '", labels[g], "' of thres(gr = ) has rows with ",
                 paste(sort(v), collapse = ", "), call. = FALSE)
      }
      v
    }, 0)
  }
  if (any(out < 1)) {
    frm_stop("Could not extract the number of thresholds for level(s) ",
             paste0("'", labels[out < 1], "'", collapse = ", "),
             " of thres(gr = ): every row there is in the first category, ",
             "so the level holds no threshold to estimate. Use ordered ",
             "factors or positive integers as your ordinal response and ",
             "ensure that more than one response category is present in ",
             "each group, or set the count with thres(x = , gr = )",
             call. = FALSE)
  }
  as.integer(out)
}

#' Refuse a threshold structure on a vector too short to carry it.
#'
#' `equidistant` on a vector of one threshold leaves `delta`, the
#' distance between two thresholds, with nothing to measure, so the
#' likelihood is flat in it; that is refused. `sum_to_zero` on one
#' threshold holds it at zero, a model with no threshold parameter at
#' all, and it is fitted: brms declares a grouped count `int<lower=1>`
#' and so runs it under `thres(gr = )` (all levels at one threshold
#' included), and frmtmb fits the ungrouped case too, which brms's
#' `int<lower=2> nthres` stops before sampling.
#'
#' @noRd
thres_structure_check <- function(type, nthres, grouped, labels, family) {
  if (!identical(type, "equidistant")) return(invisible(NULL))
  if (identical(type, "equidistant") && any(nthres < 2L)) {
    where <- if (grouped) {
      paste0(" level(s) ", paste0("'", labels[nthres < 2L], "'",
                                  collapse = ", "), " of thres(gr = ) have")
    } else " the response has"
    frm_stop(family, "(threshold = 'equidistant') needs at least two ",
             "thresholds per threshold vector, and", where,
             " one: delta, the distance between neighboring thresholds, ",
             "has no second threshold to measure. Use the default ",
             "threshold = 'flexible'", call. = FALSE)
  }
  invisible(NULL)
}

#' The ordinal families' `family_finalize()` slot: resolve `thres()`
#' and the threshold structure against the response and rebuild the
#' pieces of the family that read the thresholds.
#'
#' Without `thres()` and with flexible thresholds the family comes back
#' unchanged. A count alone only lengthens the threshold vector. Groups
#' replace the density, the simulator, the start values and the map
#' `variables()` reads the thresholds through, and so does a structure
#' other than `"flexible"`, through the factories the constructor left
#' on the family.
#'
#' @noRd
thres_finalizer <- function(family, ordered, link) {
  force(family)
  force(ordered)
  force(link)
  function(fam, y, aterms) {
    type <- fam[["threshold"]] %||% "flexible"
    x <- aterms[["thres"]]
    gi <- aterms[["thres_gr"]]
    if (is.null(x) && is.null(gi) && identical(type, "flexible")) {
      return(fam)
    }
    labels <- attr(gi, "thres_levels")
    G <- length(labels)
    if (!is.null(gi)) gi <- as.integer(gi)
    nthres <- thres_counts(y, x, gi, G, labels)
    g_all <- if (is.null(gi)) rep(1L, length(y)) else gi
    seen <- vapply(seq_along(nthres), function(g) max(y[g_all == g]), 0)
    short <- which(seen > nthres + 1)
    if (length(short)) {
      frm_stop("Number of thresholds is smaller than required by the ",
               "response. thres(x = ) counts thresholds, one less than ",
               "the number of categories, and the response reaches ",
               "category ", seen[short[1L]],
               if (!is.null(gi)) paste0(" in level '", labels[short[1L]],
                                        "' of thres(gr = )"),
               call. = FALSE)
    }
    thres_structure_check(type, nthres, !is.null(gi), labels,
                          fam[["family"]])
    lay <- thres_layout(nthres, type)
    # the thresholds above a group's highest observed category bound
    # categories nobody chose; see thres_fit_check(). Equidistant
    # thresholds place them from the first threshold and delta
    unident <- if (identical(type, "equidistant")) integer(0) else {
      unlist(lapply(seq_along(nthres), function(g) {
        if (seen[g] > nthres[g]) integer(0) else
          (lay$start[g] + seen[g] - 1L):lay$end[g]
      }))
    }
    fam[["thres"]] <- list(grouped = !is.null(gi), nthres = nthres,
                           levels = if (is.null(gi)) "" else labels,
                           groups = if (is.null(gi)) "" else
                             brms_rename(labels),
                           unident = unident, type = type)
    if (length(unident) && is.null(fam[["post"]][["fit_check"]])) {
      fam[["post"]][["fit_check"]] <- thres_fit_check
    }
    fam[["extra_pars"]] <- function(y, aterms) {
      g_row <- if (is.null(aterms[["thres_gr"]])) rep(1L, length(y)) else
        as.integer(aterms[["thres_gr"]])
      raw <- unlist(lapply(seq_len(lay$G), function(g) {
        thres_start(y[g_row == g], lay$nthres[g], type, ordered, link)
      }))
      list(tau_raw = raw)
    }
    if (is.null(gi) && identical(type, "flexible")) return(fam)
    tmap <- function(raw) thres_tau(raw, lay, ordered)
    if (!is.null(gi)) {
      # the family's own grouped factories when it has them: the hurdle
      # family's keep the hurdle, which thres_lpdf() has not
      glpdf <- fam[["ord_glpdf_make"]] %||% function(lay, ordered) {
        thres_lpdf(family, lay, ordered, link)
      }
      gsim <- fam[["ord_gsim_make"]] %||% function(lay, ordered) {
        thres_sim(family, lay, ordered, link)
      }
      fam[["lpdf"]] <- glpdf(lay, ordered)
      fam[["sim"]] <- gsim(lay, ordered)
    } else {
      fam[["lpdf"]] <- fam[["ord_lpdf_make"]](tmap)
      fam[["sim"]] <- fam[["ord_sim_make"]](tmap)
    }
    if (identical(type, "flexible")) {
      # grouped flexible thresholds report through the per-slice map
      # they always used, `raw[1] + cumsum(exp(raw[-1]))`: the running
      # sum of thres_tau() adds in another order, and its last-bit
      # differences reached the reported thresholds (7.1e-15) and their
      # delta-method covariance (1.2e-9)
      fam[["post"]][["ord_thresholds"]] <- function(raw) {
        unlist(lapply(seq_len(lay$G), function(g) {
          ord_tau_from_raw(raw[lay$start[g]:lay$end[g]], ordered)
        }))
      }
      fam[["post"]][["ord_thresholds_raw"]] <- function(tau) {
        unlist(lapply(seq_len(lay$G), function(g) {
          ord_raw_from_tau(tau[lay$start[g]:lay$end[g]], ordered)
        }))
      }
      return(fam)
    }
    fam[["post"]][["ord_thresholds"]] <- tmap
    fam[["post"]][["ord_thresholds_raw"]] <- function(tau) {
      thres_raw_from_tau(tau, lay, ordered)
    }
    fam
  }
}

# ---------------------------------------------------------------------
# Pinning a refit's threshold count to the FITTED model's
# ---------------------------------------------------------------------

#' The threshold layout of a fitted model, in the form the pin applies.
#'
#' A refit inside the package describes the SAME model as the fit it
#' came from, so its threshold count has to come from the fitted object
#' and never from the refit's own response. Recounting is what
#' `thres_counts()` does at frame assembly, and a data set whose top
#' category is absent then yields one threshold fewer, so the refit's
#' parameter vector has a different length and a different meaning.
#'
#' Returns `NULL` when no response can be pinned, and otherwise one
#' element per ordinal response: `nthres` (one count, or one per level
#' of `thres(gr = )`), `gr_levels` when grouped (the `thres(gr = )` level
#' labels the counts go with, because a row subset can drop a level and
#' `factor()` would then renumber the codes), and `levels_y`, the
#' RESPONSE's own category labels when it is a factor, for the same
#' reason.
#'
#' The gate is the family's own allow-list: `thres` is the declared
#' spelling of a pinned count, so a family that does not accept it
#' cannot be pinned this way and is left alone. No family in this package
#' makes that half false; an ordinal family from an extension can, and
#' `test-thres-refit.R` constructs one.
#'
#' @noRd
thres_pin_of_fit <- function(fit) {
  frame <- fit[["frame"]]
  spec <- fit[["spec"]]
  if (is.null(frame) || is.null(spec)) return(NULL)
  out <- list()
  for (resp in spec$responses) {
    fam <- resp$family
    if (!identical(fam[["type"]], "ordinal")) next
    if (!"thres" %in% (fam[["accepts_aterms"]] %||% character(0))) next
    lv_y <- frame[["y_levels"]][[resp$resp_name]]
    th <- fam[["thres"]]
    if (!is.null(th) && isTRUE(th[["grouped"]])) {
      out[[resp$resp_name]] <- list(grouped = TRUE,
                                    nthres = as.integer(th[["nthres"]]),
                                    gr_levels = th[["levels"]],
                                    levels_y = lv_y)
      next
    }
    # ungrouped: a flexible count IS the length of the threshold block,
    # whether it was counted from the data or written as thres(x = ); the
    # other structures record theirs on the family, and so does an
    # ordinal mixture, whose blocks are its components'
    comp <- extra_tpl_name(frame, resp$resp_name, "tau_raw")
    raw <- frame[["par_template"]][[comp]]
    if (!is.null(fam[["mix"]][["ord"]]) && !is.null(th[["nthres"]])) {
      raw <- numeric(th[["nthres"]])
    }
    if (is.null(raw) || !length(raw)) next
    out[[resp$resp_name]] <- list(grouped = FALSE,
                                  nthres = as.integer(th[["nthres"]] %||%
                                                        length(raw)),
                                  levels_y = lv_y)
  }
  if (!length(out)) NULL else out
}

#' Recode a factor response against the FITTED model's categories.
#'
#' `assemble_frame()` builds its model frame with
#' `drop.unused.levels = TRUE`, so a factor level that no row of a subset
#' takes disappears, and `extract_y()` then codes what is left as
#' `1..K'`. That renumbers every category above the one that went: with
#' four categories and an empty second, a row truly in the third is coded
#' 2. A refit on those codes is a different model, and the influence
#' table built from it reports one column's coefficient under another's
#' name, with nothing but a trailing NA to show it.
#'
#' So the codes are put back on the fitted model's scale before anything
#' reads them. An interior category then simply has no observations, and
#' the refit is the integer-coded one to the bit, which is what a
#' comparable influence table needs. A response holding a category the
#' FIT never saw cannot be placed at all and is refused by name.
#'
#' Runs whether or not the user wrote `thres()`: a hand-written count is
#' a statement about the model, not about how a subset happens to code
#' its rows.
#'
#' @noRd
thres_pin_recode <- function(pin, resp, y, levels) {
  if (is.null(pin) || is.null(levels)) return(list(y = y, levels = levels))
  p <- pin[[resp$resp_name]]
  if (is.null(p)) return(list(y = y, levels = levels))
  lv_fit <- p[["levels_y"]]
  if (is.null(lv_fit) || identical(levels, lv_fit)) {
    return(list(y = y, levels = levels))
  }
  m <- match(levels, lv_fit)
  if (anyNA(m)) {
    frm_stop("Refitting an ordinal model: the response holds categor",
             if (sum(is.na(m)) == 1L) "y " else "ies ",
             paste0("'", levels[is.na(m)], "'", collapse = ", "),
             " that the fitted model never saw, whose categories are ",
             paste0("'", lv_fit, "'", collapse = ", "),
             ". A refit carries the fitted model's categories, so it ",
             "cannot add one", call. = FALSE)
  }
  # a code is a level's position less one for a hurdle family, whose
  # first level is the category 0
  c0 <- ord_code0(resp$family)
  list(y = m[as.integer(y) + 1L - c0] - 1L + c0, levels = lv_fit)
}

#' Write the pinned count into one response's addition-term values, as
#' if `thres(x = )` or `thres(x = , gr = )` had been written.
#'
#' A count written by the user wins: the pin exists to replace a count
#' the refit would otherwise take from its own response, not to override
#' the model. `thres_pin_recode()` has already put the response's own
#' codes back on the fitted scale, so by here `max(y)` means what it
#' meant in the fit.
#'
#' A `thres(gr = )` level with no rows left is refused rather than
#' pinned. Its thresholds have no data at all, so they could only be
#' invented, and dropping them instead would slide every later level's
#' thresholds into the wrong columns. The caller turns this into an
#' all-NA row, which is honest.
#'
#' @noRd
thres_pin_apply <- function(pin, resp, av) {
  if (is.null(pin) || !is.null(av[["thres"]])) return(av)
  p <- pin[[resp$resp_name]]
  if (is.null(p)) return(av)
  gi <- av[["thres_gr"]]
  if (!isTRUE(p$grouped)) {
    # a pin from an ungrouped fit says nothing about a grouped layout
    if (!is.null(gi)) return(av)
    av[["thres"]] <- as.numeric(p$nthres)
    return(av)
  }
  if (is.null(gi)) return(av)
  lv <- attr(gi, "thres_levels")
  gone <- setdiff(p$gr_levels, lv)
  if (length(gone)) {
    frm_stop("Refitting an ordinal model with grouped thresholds: level(s) ",
             paste0("'", gone, "'", collapse = ", "),
             " of thres(gr = ) have no rows left, so the ",
             sum(p$nthres[match(gone, p$gr_levels)]),
             " threshold(s) the fitted model gives them cannot be ",
             "estimated. A refit carries the fitted model's threshold ",
             "counts, so it cannot drop a level", call. = FALSE)
  }
  k <- p$nthres[match(lv, p$gr_levels)]
  if (anyNA(k)) {
    frm_stop("Refitting an ordinal model with grouped thresholds: level(s) ",
             paste0("'", lv[is.na(k)], "'", collapse = ", "),
             " of thres(gr = ) are not in the fitted model, whose levels ",
             "are ", paste0("'", p$gr_levels, "'", collapse = ", "),
             ". A refit carries the fitted model's threshold counts, so it ",
             "cannot add a level", call. = FALSE)
  }
  av[["thres"]] <- as.numeric(k[as.integer(gi)])
  av
}

#' The grouped-threshold log-density of one ordinal family.
#'
#' Row `i` reads the slice of its group, `nthres[g_i]` thresholds long,
#' so the categories it can fall in are `1..nthres[g_i] + 1`; a row
#' asked about a category beyond that gets log probability `-Inf`,
#' which makes the density a proper pmf on `1..max(nthres) + 1` for
#' every row and lets `fitted()` read category probabilities straight
#' out of it. The indices are data, built once per tape.
#'
#' @noRd
thres_lpdf <- function(family, lay, ordered, link) {
  pc <- ord_cum_pieces(link)
  lg <- ord_log_cdf_pair(link)
  # the stopping and continuing log-probabilities as functions of the
  # `tau_j - eta` column, exactly as fam_sratio() and fam_cratio() form
  # them, in log space
  hz <- switch(family,
    sratio = list(stop = lg$lF, go = lg$l1mF),
    cratio = list(stop = function(x) lg$l1mF(-x),
                  go = function(x) lg$lF(-x)),
    NULL)
  function(y, dpars, aterms, extra) {
    "[<-" <- RTMB::ADoverload("[<-")
    if (!is.null(osa_unwrap(y))) {
      frm_stop("residuals(type = \"osa\") is not available with grouped ",
               "thresholds, thres(gr = ): the one-step density selects ",
               "the category arithmetically over one shared set of ",
               "categories, and here the set differs by group. ",
               "dharma_residuals() is the simulation-based check, and it ",
               "draws each row from its own group's thresholds",
               call. = FALSE)
    }
    n <- length(y)
    eta <- dpars[["mu"]]
    if (length(eta) < n) eta <- eta + numeric(n)
    disc <- dpars[["disc"]] %||% 1
    if (length(disc) < n) disc <- disc + numeric(n)
    tau <- thres_tau(extra$tau_raw, lay, ordered)
    gi <- thres_row_groups(aterms, n)
    s <- lay$start[gi]
    nk <- lay$nthres[gi]
    out <- switch(family,
      # `.gap_floor` is set by an ordinal mixture (ord_log_interior())
      cumulative = thres_lpdf_cumulative(y, eta, tau, s, nk, pc, disc,
                                         isTRUE(dpars[[".gap_floor"]])),
      acat = if (identical(link$name, "logit")) {
        thres_lpdf_acat(y, eta, tau, s, nk, gi, lay, disc)
      } else {
        thres_lpdf_acat_general(y, eta, tau, s, nk, lay$K1max, link, disc)
      },
      thres_lpdf_seq(y, eta, tau, s, nk, lay$K1max, hz, disc))
    off <- which(y > nk + 1)
    if (length(off)) out[off] <- -Inf
    out
  }
}

#' Grouped cumulative: `F(disc (tau_y - eta)) - F(disc (tau_{y-1} -
#' eta))` on the row's own slice, from the link's pieces `pc`
#' (`ord_cum_pieces()`), like `fam_cumulative()`.
#'
#' @noRd
thres_lpdf_cumulative <- function(y, eta, tau, s, nk, pc, disc,
                                  gap_floor = FALSE) {
  "[<-" <- RTMB::ADoverload("[<-")
  # each end category on its own rows, as ord_cumulative_logpmf() forms
  # them: a masked term that is not finite made the row NaN on doubles
  out <- 0 * eta
  r1 <- which(y == 1)
  if (length(r1)) {
    out[r1] <- pc$lF(disc[r1] * (tau[s[r1]] - eta[r1]))
  }
  rK <- which(y == nk + 1)
  if (length(rK)) {
    out[rK] <- pc$l1mF(disc[rK] * (tau[s[rK] + nk[rK] - 1L] - eta[rK]))
  }
  # the interior categories only on the rows that have one, so no row
  # evaluates a threshold pair outside its own slice
  rm <- which(y > 1 & y <= nk)
  if (length(rm)) {
    up <- tau[s[rm] + y[rm] - 1L]
    lo <- tau[s[rm] + y[rm] - 2L]
    out[rm] <- out[rm] + pc$mid(disc[rm] * (up - eta[rm]),
                                disc[rm] * (lo - eta[rm]),
                                disc[rm] * (up - lo), gap_floor, FALSE)
  }
  out
}

#' Grouped sratio and cratio: one pass per threshold position up to
#' the largest group, each term formed on the rows that read it, as
#' `ord_log_hazard_sum()` forms them, so a position past a row's own
#' slice is never read.
#'
#' @noRd
thres_lpdf_seq <- function(y, eta, tau, s, nk, K1max, hz, disc) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- 0 * eta
  for (j in seq_len(K1max)) {
    st <- which(j <= nk & y == j)
    if (length(st)) {
      out[st] <- out[st] + hz$stop(disc[st] * (tau[s[st] + j - 1L] - eta[st]))
    }
    go <- which(j <= nk & j < y)
    if (length(go)) {
      out[go] <- out[go] + hz$go(disc[go] * (tau[s[go] + j - 1L] - eta[go]))
    }
  }
  out
}

#' Grouped acat: `P(y = r)` proportional to
#' `exp(disc ((r - 1) eta - sum_{j < r} tau_j))` over the row's own
#' `1..K`, the normalizer folded in log space and frozen past the row's
#' top category.
#'
#' @noRd
thres_lpdf_acat <- function(y, eta, tau, s, nk, gi, lay, disc) {
  "[<-" <- RTMB::ADoverload("[<-")
  # c(0, cumsum(slice)) per group, merged: group g starts at s_g + g - 1
  ct <- numeric(lay$end[lay$G] + lay$G)
  for (g in seq_len(lay$G)) {
    o <- lay$start[g] + g - 1L
    for (k in seq_len(lay$nthres[g])) {
      ct[o + k] <- ct[o + k - 1L] + tau[lay$start[g] + k - 1L]
    }
  }
  s2 <- s + gi - 1L
  num <- 0
  den <- NULL
  for (r in seq_len(lay$K1max + 1L)) {
    Er <- disc * ((r - 1) * eta - ct[s2 + pmin(r, nk + 1L) - 1L])
    num <- num + as.numeric(y == r) * Er
    if (is.null(den)) {
      den <- Er
    } else {
      live <- as.numeric(r <= nk + 1L)
      den <- live * RTMB::logspace_add(den, Er) + (1 - live) * den
    }
  }
  num - den
}

#' Grouped acat off the logit: threshold positions up to the largest
#' group, a position past a row's own slice switched off, and each
#' category `acat_general_lp()` on its own rows, as `fam_acat()` forms
#' it, its normalizer frozen past the row's top category.
#'
#' @noRd
thres_lpdf_acat_general <- function(y, eta, tau, s, nk, K1max, link, disc) {
  xs <- lapply(seq_len(K1max), function(j) {
    disc * (eta - tau[s + pmin(j, nk) - 1L])
  })
  live <- lapply(seq_len(K1max), function(j) as.numeric(j <= nk))
  q <- ord_q(link)
  "[<-" <- RTMB::ADoverload("[<-")
  qs <- Map(function(x, l) q(x) * l, xs, live)
  out <- 0 * qs[[1L]]
  for (k in seq_len(K1max + 1L)) {
    rows <- which(y == k & k <= nk + 1L)
    if (!length(rows)) next
    out[rows] <- acat_general_lp(lapply(qs, function(v) v[rows]), k,
                                 top = nk[rows] + 1L)
  }
  out
}

#' The grouped-threshold simulator: each group's category distribution
#' from `ord_cat_probs()` on its own slice, padded with zeros.
#'
#' @noRd
thres_sim <- function(family, lay, ordered, link) {
  function(dpars, aterms, n, extra) {
    P <- thres_cat_probs(family, rep(dpars[["mu"]], length.out = n),
                         extra$tau_raw, thres_row_groups(aterms, n), lay,
                         ordered, link,
                         rep(dpars[["disc"]] %||% 1, length.out = n))
    cp <- t(apply(P, 1L, cumsum))
    if (n == 1L) cp <- matrix(cp, 1L, ncol(P))
    pmin(1L + rowSums(cp < stats::runif(n)), ncol(P))
  }
}

#' `n x (max(nthres) + 1)` category probabilities under grouped
#' thresholds, in plain doubles. A category past a group's own count
#' has probability zero, which is also what brms's `posterior_epred()`
#' reports there.
#'
#' @noRd
thres_cat_probs <- function(family, eta, raw, gi, lay, ordered, link,
                            disc = rep(1, length(eta))) {
  tau <- thres_tau(raw, lay, ordered)
  P <- matrix(0, length(eta), lay$K1max + 1L)
  for (g in seq_len(lay$G)) {
    rows <- which(gi == g)
    if (!length(rows)) next
    tg <- tau[lay$start[g]:lay$end[g]]
    P[rows, seq_len(lay$nthres[g] + 1L)] <-
      ord_cat_probs(family, eta[rows], tg, NULL, link, disc[rows])
  }
  P
}

#' The group codes of newdata's `thres(gr = )` variable, against the
#' levels the fit estimated thresholds for.
#'
#' @noRd
thres_newdata_codes <- function(fam, v) {
  lv <- fam[["thres"]][["levels"]]
  code <- match(as.character(v), lv)
  if (anyNA(code)) {
    frm_stop("newdata holds level(s) ",
             paste0("'", unique(as.character(v)[is.na(code)]), "'",
                    collapse = ", "),
             " of the thres(gr = ) variable, which the fit has no ",
             "thresholds for. Its levels are ",
             paste0("'", lv, "'", collapse = ", "), call. = FALSE)
  }
  as.numeric(code)
}

#' The number of categories of an ordinal family: the largest group's
#' under grouped thresholds, else one more than the thresholds.
#'
#' @noRd
thres_ncat <- function(fam, raw) {
  th <- fam[["thres"]]
  if (!is.null(th[["nthres"]])) return(max(th[["nthres"]]) + 1L)
  length(raw) + 1L
}

#' The index labels brms puts in a threshold's name: `k` in
#' `b_Intercept[k]`, or `g,k` in `b_Intercept[g,k]` under grouped
#' thresholds.
#'
#' @noRd
thres_labels <- function(fam, n) {
  th <- fam[["thres"]]
  if (!isTRUE(th[["grouped"]])) return(as.character(seq_len(n)))
  paste0(rep(th[["groups"]], th[["nthres"]]), ",",
         unlist(lapply(th[["nthres"]], seq_len)))
}

#' Warn when `thres(x = )` names categories above the highest one
#' observed and no prior holds the thresholds that bound them.
#'
#' Nothing in the data places such a threshold: the likelihood keeps
#' rising as it moves off to infinity, so the maximum likelihood
#' estimate is on the boundary and its standard error is meaningless.
#' brms never meets this, because its default student_t prior on class
#' "Intercept" holds every threshold. A prior here does the same, and
#' then the warning has nothing to say.
#'
#' @noRd
thres_fit_check <- function(fit, resp, fam = NULL, comp = NULL) {
  # an ordinal mixture checks each component's block through its own
  # family and template name (mixture_ord_fit_check())
  fam <- fam %||% fit$spec$responses[[resp]]$family
  th <- fam[["thres"]]
  ent <- if (!is.null(fit$prior)) {
    resolve_prior_input(list(frame = fit$frame, spec = fit$spec),
                        fit$prior)$entries
  }
  comp <- comp %||% extra_tpl_name(fit$frame, resp, "tau_raw")
  held <- unlist(lapply(ent, function(e) {
    if (identical(e$comp, comp)) e$idx
  }))
  # under sum_to_zero an internal index is a free direction, not a
  # threshold, so a prior on any of them holds the whole vector
  if (length(held) && !identical(th[["type"]] %||% "flexible", "flexible")) {
    held <- th[["unident"]]
  }
  free <- setdiff(th[["unident"]], held)
  if (!length(free)) return(invisible(NULL))
  lab <- thres_labels(fam, sum(th[["nthres"]]))[free]
  om <- outer_par_map(fit)
  blk <- om$names[om$comp == comp]
  pars <- thres_runoff_pars(th, free, blk)
  # under sum_to_zero with one empty category, at the top, the fits have
  # a maximum: standard errors of 0.09 to 0.17 at code 0 under
  # cumulative, acat and sratio
  if (!length(pars)) return(invisible(NULL))
  se_explain(fit, pars)
  # a verdict of the certificate, of level edge: the parameters run off
  # and have no standard error (the inverse of the Hessian gave one
  # threshold 9005), as a separated coefficient has none. A prediction
  # takes the relaxed test only under a link whose tail is known to fall
  # off at least exponentially (se_runoff_decay_links)
  # (the ordinal link is `ord_link`; `links$mu` is the latent predictor's
  # identity)
  lk <- fam[["ord_link"]][["name"]]
  se_runoff_lose(fit, pars, decay = isTRUE(lk %in% se_runoff_decay_links))
  cert_say("thres(): the threshold", if (length(free) > 1L) "s",
           " Intercept[", paste(lab, collapse = "], Intercept["), "] ",
           if (length(free) > 1L) "bound" else "bounds",
           " response categories that no row takes, so the data do ",
           "not place ", if (length(free) > 1L) "them" else "it",
           ": the maximum likelihood estimate runs off toward ",
           "infinity and has no standard error (NaN in summary(), ",
           "vcov() and confint()). brms ",
           "holds such thresholds with its default student_t(3, 0, ",
           "2.5) prior. Set a prior on class \"Intercept\" to do the ",
           "same, or lower the count in thres(x = )",
           cert = "thres_unplaced", pars = pars)
  invisible(NULL)
}

#' The internal parameters of a threshold block (outer names `blk`) that
#' run off when the thresholds `free` bound only categories no row takes.
#' A flexible block holds one parameter per threshold, each its own
#' direction. Under sum_to_zero parameter `j` of a group is the gap from
#' threshold `j` to `j + 1` (the threshold itself, unordered), and only
#' the gaps between two such thresholds run off: the thresholds sum to
#' zero, so the last cannot run off alone. On thres(4) over three
#' categories taken, the third parameter ran to -20.3 (cumulative) and
#' 21.2 and 23.4 (acat, sratio) with standard errors of 4627 to 7258,
#' and the first two kept 0.09 to 0.18.
#'
#' @noRd
thres_runoff_pars <- function(th, free, blk) {
  type <- th[["type"]] %||% "flexible"
  if (identical(type, "flexible")) return(blk[free[free <= length(blk)]])
  if (!identical(type, "sum_to_zero")) return(blk)
  lay <- thres_layout(th[["nthres"]], type)
  pos <- unlist(lapply(seq_len(lay$G), function(g) {
    j <- free[free >= lay$start[g] & free <= lay$end[g]] - lay$start[g] + 1L
    j <- j[j < lay$nthres[g]]
    lay$rstart[g] + j - 1L
  }))
  blk[pos[pos <= length(blk)]]
}
