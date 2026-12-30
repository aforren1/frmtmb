# The reference of each case: the highest maximum of the fit's own
# objective by a multi-start (route A), checked by a second route (an
# independent implementation where the case names one, else a second,
# independent multi-start), and the standard errors there by two
# Hessians. Writes dev/fitcorpus/data/refs/<id>.tsv (one row per
# parameter) and <id>.meta.tsv (one row).
#   Rscript dev/fitcorpus/reference.R <library> <subset>
# Run from the worktree root. <subset> as in run.R.
a <- commandArgs(TRUE)
lib <- a[1]
subset <- if (length(a) >= 2) a[2] else "all"
source("dev/fitcorpus/lib.R")
fc_setup(lib)
cases <- fc_load_cases(subset)
outdir <- file.path(fc_root(), "data", "refs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rel_ab <- function(x, y) {
  k <- intersect(names(x), names(y))
  k <- k[is.finite(x[k]) & is.finite(y[k]) & x[k] > 0]
  if (!length(k)) return(NA_real_)
  max(abs(y[k] / x[k] - 1))
}
lost_agree <- function(x, y) {
  k <- intersect(names(x), names(y))
  k <- k[!is.na(x[k]) & !is.na(y[k])]
  all(is.infinite(x[k]) == is.infinite(y[k]))
}

# A case whose package tape cannot evaluate the model at its maximum
# (d-nl-hill-step: x^h overflows past h 308, where the maximum is) names
# its own likelihood in ref$twin: list(fn = function(d) function(p) nll,
# keys, starts = function(d) matrix, nstart). Route A is the multi-start
# on that likelihood (numerical gradient); route B is the case's
# ref$indep. The case scores its value only.
ref_twin <- function(cs, d0, t0) {
  tw <- cs$ref$twin
  f <- tw$fn(d0)
  obj <- list(fn = f,
              gr = function(p) numDeriv::grad(f, p),
              he = function(p) numDeriv::hessian(f, p),
              env = list(random = integer(0)), par = tw$start)
  keys <- tw$keys
  st <- if (is.function(tw$starts)) tw$starts(d0) else NULL
  cs2 <- cs
  cs2$ref$starts <- function(keys, p) st
  cs2$ref$box <- tw$box
  ms <- fc_multistart(obj, keys, tw$start, tw$start, rep(NA_real_,
                      length(keys)), cs2, n = tw$nstart %||% 50L)
  ic <- fc_capture(cs$ref$indep(d0))
  v2 <- if (inherits(ic$value, "error")) NA_real_ else
    ic$value$nll + (ic$value$const %||% 0)
  dv <- ms$value - v2
  el <- proc.time()[["elapsed"]] - t0
  cat(sprintf(paste0("%-40s TWIN fn %.10g reached %d/%d from %s grad %.2g",
                     " | independent %.10g d %.3g | %.1f s\n"),
              cs$id, ms$value, ms$n_reached, ms$n_starts, ms$best_from,
              ms$grad, v2, dv, el))
  tab <- data.frame(id = cs$id, key = keys, p_ref = fc_num(ms$par),
                    p_ref_t = fc_num(ms$par), p_fit = NA, se_ref = NA,
                    se_fn = NA, se_indep = NA, outer = TRUE)
  fc_write_tsv(tab, file.path(outdir, paste0(cs$id, ".tsv")))
  meta <- data.frame(
    id = cs$id, kind = cs$kind, tape = "twin", fn_ref = fc_num(ms$value),
    const_c = 0, grad_ref = ms$grad, n_starts = ms$n_starts,
    n_lhs = ms$n_lhs, n_finite = ms$n_finite, n_reached = ms$n_reached,
    n_reached_tight = ms$n_reached_tight, best_from = ms$best_from,
    fit_fn = NA, route = "independent",
    route_how = if (inherits(ic$value, "error")) conditionMessage(ic$value)
      else ic$value$how %||% "", route_value = fc_num(v2), route_diff = dv,
    tol_value = fc_thr$ref_value_abs, se_ab = NA, se_ai = NA,
    min_eig_rel = NA, n_lost_ref = 0, n_at_bound = 0, no_max = FALSE,
    se_scored = FALSE, value_settled = NA, se_settled = NA, short_floor = 0,
    settled = NA, why = "", seconds = round(el, 1),
    frmtmb = as.character(utils::packageVersion("frmtmb")),
    refused_at_ref = FALSE)
  fc_write_tsv(meta, file.path(outdir, paste0(cs$id, ".meta.tsv")))
  invisible(meta)
}

ref_one <- function(cs) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d0 <- cs$data(cs$seed)
  t0 <- proc.time()[["elapsed"]]
  if (is.list(cs$ref$twin)) return(ref_twin(cs, d0, t0))
  cap <- fc_capture(cs$fit(d0))
  fit <- cap$value
  refused <- inherits(fit, "error")
  # the unfitted objective the same call tapes: its start is the tape's
  # start (after a fit, obj$par can hold the fit's point)
  cap0 <- fc_capture(cs$fit(d0, dry_run = "objective"))
  if (refused) {
    fit <- cap0$value
    if (inherits(fit, "error")) {
      stop("no objective: ", conditionMessage(cap$value), " / ",
           conditionMessage(fit))
    }
  }
  keys <- if (refused) {
    om <- fc_ns()$outer_par_map(fit)
    make.unique(paste0(om$comp, ":", om$names))
  } else fc_outer_keys(fit)
  np <- length(keys)
  p_start <- if (!inherits(cap0$value, "error") &&
                 length(cap0$value$obj$par) == np) {
    as.numeric(cap0$value$obj$par)
  } else as.numeric(fit$obj$par)
  p_fit <- if (refused) p_start else as.numeric(fit$opt$par)
  se_fit <- if (refused) rep(NA_real_, np) else
    tryCatch(suppressWarnings(fc_pkg_se(fit)[keys]),
             error = function(e) rep(NA_real_, np))
  bd <- if (refused) list(lower = rep(-Inf, np), upper = rep(Inf, np)) else
    fc_bounds(fit, np)
  no_max <- isTRUE(cs$ref$no_max)
  se_scored <- !isFALSE(cs$ref$se_scored)
  # The reference is taken on the fit's centered tape wherever the fit has
  # one and no prior (ref$tape NULL); a case forces "user" or "centered"
  cen0 <- if (!refused && !identical(cs$ref$tape, "user")) fc_centered(fit)
  qob <- if (!refused) fc_quad_obj(fit)
  centered <- is.null(qob) && (identical(cs$ref$tape, "centered") ||
    (is.null(cs$ref$tape) && !is.null(cen0) && !cen0$has_prior))
  why <- character(0)
  # the tape the reference is taken on
  obj <- if (is.null(qob)) fit$obj else qob
  cen <- NULL
  const_c <- 0
  if (centered) {
    cen <- cen0
    if (is.null(cen)) stop("no centered tape")
    if (cen$has_prior) why <- c(why, "centered tape carries no prior")
    obj <- cen$obj
    # the user's criterion minus the centered one: 0 under ML (the same
    # likelihood), the log |det A| of beta's map under REML
    # (the measured difference picks the sign; it also carries the user
    # tape's noise, which is why it is not used itself)
    meas <- as.numeric(fit$obj$fn(p_fit)) - as.numeric(obj$fn(cen$pc))
    const_c <- if (cen$logdetA == 0) 0 else
      c(1, -1)[which.min(abs(meas - c(1, -1) * cen$logdetA))] * cen$logdetA
    cat(sprintf("  centered: measured user - centered %.6g, used %.6g\n",
                meas, const_c))
    # a case's own starts are on the user's scale; its box overrides are
    # not carried over (the centered parameters are of order one)
    if (is.function(cs$ref$starts)) {
      f0 <- cs$ref$starts
      cs$ref$starts <- function(keys, p) {
        m <- f0(keys, p_fit)
        t(apply(m, 1, function(r) tryCatch(cen$to_c(r),
                                           error = function(e) rep(NA, np))))
      }
    }
    cs$ref$box <- NULL
    p_fit_t <- cen$pc
    p_start_t <- tryCatch(cen$to_c(p_start), error = function(e) cen$pc)
    se_t <- rep(NA_real_, np)
    bd_t <- list(lower = rep(-Inf, np), upper = rep(Inf, np))
  } else {
    p_fit_t <- p_fit
    p_start_t <- p_start
    se_t <- se_fit
    bd_t <- bd
  }
  ms <- NULL
  if (!no_max) {
    ms <- fc_multistart(obj, keys, p_fit_t, p_start_t, se_t, cs,
                        lower = bd_t$lower, upper = bd_t$upper)
  }
  if (no_max) {
    el <- proc.time()[["elapsed"]] - t0
    cat(sprintf("%-40s NO MAXIMUM (by construction) | %.1f s\n", cs$id, el))
    meta <- data.frame(id = cs$id, kind = cs$kind, no_max = TRUE,
                       settled = TRUE, value_settled = TRUE,
                       se_settled = TRUE, se_scored = FALSE,
                       short_floor = 0, why = "", seconds = round(el, 1),
                       frmtmb = as.character(utils::packageVersion("frmtmb")))
    fc_write_tsv(meta, file.path(outdir, paste0(cs$id, ".meta.tsv")))
    fc_write_tsv(data.frame(id = cs$id, key = keys, outer = TRUE,
                            p_ref = NA, p_ref_t = NA, se_ref = NA),
                 file.path(outdir, paste0(cs$id, ".tsv")))
    return(invisible(meta))
  }
  p_ref_t <- as.numeric(ms$par)
  p_ref <- if (centered) cen$to_u(p_ref_t) else p_ref_t
  fn_ref_user <- ms$value + const_c
  at_bound <- ms$at_bound
  # SEs at the reference: AD Hessian (route A) and Richardson on the
  # objective's values (route B, which resolves an eigenvalue ratio to
  # about 1e-6 at best, so it calls a direction unidentified below that)
  HA <- fc_hess_ad(obj, p_ref_t)
  HB <- tryCatch(fc_hess_fn(obj, p_ref_t), error = function(e) NULL)
  if (centered) {
    sA <- fc_se_centered(HA, p_ref_t, cen$to_u, keys)
    sB <- if (is.null(HB)) NULL else
      fc_se_centered(HB, p_ref_t, cen$to_u, keys, null_eig = 1e-6)
    ibA <- ibB <- NULL
  } else {
    sA <- fc_se_from_H(HA, keys, bound = at_bound)
    sB <- if (is.null(HB)) NULL else
      fc_se_from_H(HB, keys, null_eig = 1e-6, bound = at_bound)
    ibA <- if (!refused) fc_inner_beta_se(fit, p_ref, HA)
    ibB <- if (!refused && !is.null(HB)) fc_inner_beta_se(fit, p_ref, HB)
  }
  seA <- c(sA$se, ibA)
  seB <- if (is.null(sB)) seA * NA else c(sB$se, ibB)
  # the second route of the value, on the user's scale
  indep <- NULL
  route <- "none"
  if (is.function(cs$ref$indep)) {
    ic <- fc_capture(cs$ref$indep(d0))
    if (inherits(ic$value, "error")) {
      indep <- list(nll = NA_real_, how = paste("ERROR",
        conditionMessage(ic$value)))
    } else indep <- ic$value
    route <- "independent"
    v2 <- indep$nll + (indep$const %||% 0)
  } else {
    # a second multi-start: another stream, a box twice as wide
    cs2 <- cs
    cs2$ref$nstart <- if (is.null(qob)) 30L else
      min(30L, cs$ref$nstart)
    bx <- fc_box(keys, p_fit_t, p_start_t, se_t, cs)
    mid <- rowMeans(bx)
    half <- (bx[, "hi"] - bx[, "lo"])
    cs2$ref$box <- stats::setNames(lapply(seq_along(keys), function(i)
      c(mid[i] - half[i], mid[i] + half[i])), keys)
    ms2 <- fc_multistart(obj, keys, p_fit_t, p_start_t, se_t, cs2,
                         seed = 777L, lower = bd_t$lower, upper = bd_t$upper,
                         own = FALSE)
    v2 <- ms2$value + const_c
    indep <- list(nll = v2, how = paste0("second multi-start (",
      ms2$n_starts, " starts, ", ms2$n_reached, " reached)"))
    route <- "self"
  }
  dv <- fn_ref_user - v2
  tol_v <- fc_thr$ref_value_abs + fc_thr$ref_value_rel * abs(fn_ref_user)
  se_ab <- rel_ab(seA, seB)
  se_ai <- if (length(indep$se)) rel_ab(seA, indep$se) else NA_real_
  # value
  vwhy <- character(0)
  if (ms$n_reached < 2) vwhy <- c(vwhy, "best reached by one start")
  if (!is.finite(dv) || abs(dv) > fc_thr$ref_value_coarse) {
    vwhy <- c(vwhy, sprintf("routes differ by %.3g", dv))
  }
  if (length(cs$ref$unsettled)) vwhy <- c(vwhy, cs$ref$unsettled)
  # a value good to |dv| between tol_v and ref_value_coarse scores only
  # draws short by more than short_floor = 10 |dv|
  short_floor <- if (is.finite(dv) && abs(dv) > tol_v &&
                     abs(dv) <= fc_thr$ref_value_coarse) 10 * abs(dv) else 0
  if (short_floor > 0) {
    vwhy0 <- sprintf("routes differ by %.3g (coarse: short above %.3g)",
                     dv, short_floor)
  }
  # standard errors
  swhy <- character(0)
  if (se_scored) {
    if (is.finite(sA$min_eig_rel) && sA$min_eig_rel < -1e-6) {
      swhy <- c(swhy, sprintf("negative curvature %.3g at the reference",
                              sA$min_eig_rel))
    }
    if (!is.finite(se_ab) || se_ab > fc_thr$ref_se_rel) {
      swhy <- c(swhy, sprintf("SE A vs B %.3g", se_ab))
    }
    if (!lost_agree(seA, seB)) swhy <- c(swhy, "lost sets differ A vs B")
    if (is.finite(se_ai) && se_ai > fc_thr$ref_se_rel) {
      swhy <- c(swhy, sprintf("SE A vs independent %.3g", se_ai))
    }
    if (length(indep$se) && !lost_agree(seA, indep$se)) {
      swhy <- c(swhy, "lost sets differ A vs independent")
    }
  }
  why <- c(why, vwhy, swhy)
  value_settled <- !length(vwhy) && !length(setdiff(why, c(vwhy, swhy)))
  se_settled <- !length(swhy)
  settled <- value_settled && short_floor == 0 && (se_settled || !se_scored)
  shown <- why
  if (short_floor > 0) shown <- c(shown, vwhy0)
  el <- proc.time()[["elapsed"]] - t0
  cat(sprintf(paste0("%-40s fn %.10g reached %d/%d (tight %d) from %s ",
                     "grad %.2g | %s %.10g d %.3g | SE A/B %.3g A/I %.3g ",
                     "min eig %.2g | %s | %.1f s\n"),
              cs$id, fn_ref_user, ms$n_reached, ms$n_starts,
              ms$n_reached_tight, ms$best_from, ms$grad, route, v2, dv,
              se_ab, se_ai, sA$min_eig_rel,
              if (settled) "SETTLED" else paste0(
                if (value_settled) "VALUE SETTLED " else "",
                "UNSETTLED: ", paste(shown, collapse = "; ")), el))
  allk <- names(seA)
  pad <- function(v) c(v, rep(NA_real_, length(allk) - np))
  tab <- data.frame(
    id = cs$id, key = allk, p_ref = pad(p_ref), p_ref_t = pad(p_ref_t),
    p_fit = pad(p_fit),
    se_ref = as.numeric(seA), se_fn = as.numeric(seB[allk]),
    se_indep = if (length(indep$se)) as.numeric(indep$se[allk]) else NA_real_,
    outer = allk %in% keys, at_bound = c(at_bound, rep(NA,
                                          length(allk) - np)),
    box_lo = pad(ms$box[, "lo"]), box_hi = pad(ms$box[, "hi"]))
  for (j in c("p_ref", "p_ref_t", "p_fit", "se_ref", "se_fn", "se_indep",
              "box_lo", "box_hi")) tab[[j]] <- fc_num(tab[[j]])
  fc_write_tsv(tab, file.path(outdir, paste0(cs$id, ".tsv")))
  meta <- data.frame(
    id = cs$id, kind = cs$kind, tape = if (centered) "centered" else
      if (is.null(qob)) "user" else "anchored",
    fn_ref = fc_num(fn_ref_user), const_c = const_c,
    grad_ref = ms$grad, n_starts = ms$n_starts, n_lhs = ms$n_lhs,
    n_finite = ms$n_finite, n_reached = ms$n_reached,
    n_reached_tight = ms$n_reached_tight, best_from = ms$best_from,
    fit_fn = fc_num(if (refused) NA_real_ else
      tryCatch(as.numeric(fit$obj$fn(p_fit)), error = function(e) NA_real_)),
    route = route, route_how = indep$how %||% "", route_value = fc_num(v2),
    route_diff = dv, tol_value = tol_v, se_ab = se_ab, se_ai = se_ai,
    min_eig_rel = sA$min_eig_rel, n_lost_ref = sum(is.infinite(seA)),
    n_at_bound = sum(at_bound), no_max = FALSE, se_scored = se_scored,
    value_settled = value_settled, se_settled = se_settled,
    short_floor = short_floor, settled = settled,
    why = paste(shown, collapse = "; "), seconds = round(el, 1),
    frmtmb = as.character(utils::packageVersion("frmtmb")),
    refused_at_ref = refused)
  fc_write_tsv(meta, file.path(outdir, paste0(cs$id, ".meta.tsv")))
  invisible(meta)
}

for (cs in cases) {
  r <- tryCatch(ref_one(cs), error = function(e) {
    cat(sprintf("%-40s REFERENCE ERROR %s\n", cs$id, conditionMessage(e)))
    fc_write_tsv(data.frame(id = cs$id, kind = cs$kind, settled = FALSE,
                            value_settled = FALSE, se_settled = FALSE,
                            why = paste("reference error:",
                                        conditionMessage(e))),
                 file.path(outdir, paste0(cs$id, ".meta.tsv")))
    NULL
  })
}
cat("REFERENCE DONE", length(cases), "cases\n")
