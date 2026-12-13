# Decides which references are settled, from what reference.R recorded
# (dev/fitcorpus/data/refs/<id>.tsv and <id>.meta.tsv) and what
# boundary.R recorded (<id>.bnd.tsv), and writes the decision back into
# each meta file and the standard errors the harness compares with
# (column se_use) into each parameter table. Kept apart from reference.R
# so that a rule can change without recomputing any reference. Writes
# data/references.tsv, one row per case.
#   Rscript dev/fitcorpus/settle.R
# Run from the worktree root.
#
# Value: settled when at least two starts reached the best value and the
# second route agrees within tol_value = 1e-4; coarse when it agrees only
# within ref_value_coarse (then only gaps above 10 times the difference
# are scored); otherwise not settled.
# Standard errors, per parameter: three routes, A (the AD Hessian), B
# (Richardson on the objective's values) and I (the independent
# implementation's, where it reports that parameter). A parameter's SE is
# settled when two routes that carry it agree on it: both infinite, or
# both finite within ref_se_rel. A's value is used where A is one of the
# two, else B's. A parameter that only one route carries, or on which the
# routes disagree, is not settled, and its SE is not scored; the case is
# scored on its settled parameters. Two overrides read infinite whatever
# the Hessians say: a parameter the boundary test puts at its limit
# (boundary.R; an sd run toward 0, a correlation toward its limit, where
# the point is wherever the optimizer stopped), and a parameter the case
# names in ref$alias (unidentified by construction).
source("dev/fitcorpus/lib.R")
refdir <- file.path(fc_root(), "data", "refs")
metas <- list.files(refdir, "[.]meta[.]tsv$", full.names = TRUE)

agree <- function(x, y) {
  k <- intersect(names(x), names(y))
  k <- k[!is.na(x[k]) & !is.na(y[k])]
  if (!length(k)) return(list(ok = FALSE, rel = NA_real_, n = 0))
  inf_x <- is.infinite(x[k])
  inf_y <- is.infinite(y[k])
  fin <- k[!inf_x & !inf_y & x[k] > 0]
  rel <- if (length(fin)) max(abs(y[fin] / x[fin] - 1)) else NA_real_
  ok <- all(inf_x == inf_y) && length(fin) > 0 && rel <= fc_thr$ref_se_rel
  list(ok = ok, rel = rel, n = length(fin))
}

rows <- list()
for (mf in metas) {
  meta <- fc_read_tsv(mf)
  id <- meta$id
  tf <- file.path(refdir, paste0(id, ".tsv"))
  cs <- tryCatch(fc_load_case(file.path(fc_root(), "cases",
                                        paste0(id, ".R"))),
                 error = function(e) NULL)
  if (is.null(cs)) next
  if (isTRUE(meta$no_max)) {
    meta$settled <- TRUE
    rows[[id]] <- meta[, intersect(names(meta), c("id", "kind", "no_max",
                                                  "settled", "why"))]
    next
  }
  if (is.null(meta$fn_ref) || !file.exists(tf)) {
    meta$value_settled <- FALSE
    meta$se_settled <- FALSE
    meta$settled <- FALSE
    fc_write_tsv(meta, mf)
    rows[[id]] <- meta[, intersect(names(meta), c("id", "kind", "settled",
                                                  "why"))]
    next
  }
  tab <- fc_read_tsv(tf)
  num <- function(v) suppressWarnings(as.numeric(v))
  A <- stats::setNames(num(tab$se_ref), tab$key)
  B <- stats::setNames(num(tab$se_fn), tab$key)
  I <- stats::setNames(num(tab$se_indep), tab$key)
  # whether the reference point lies in route A's start box (on the tape
  # the reference was taken on): an end outside left the box while polishing
  ot <- tab$outer %in% c(TRUE, "TRUE")
  pt <- num(if (!is.null(tab$p_ref_t)) tab$p_ref_t else tab$p_ref)[ot]
  lo <- num(tab$box_lo)[ot]
  hi <- num(tab$box_hi)[ot]
  ref_in_box <- if (length(lo) && all(is.finite(lo))) {
    all(pt >= lo - 1e-8 & pt <= hi + 1e-8)
  } else NA
  oob <- if (isFALSE(ref_in_box)) paste(tab$key[ot][pt < lo - 1e-8 |
    pt > hi + 1e-8], collapse = ";") else ""
  # overrides: the boundary test's parameters at a limit, and the case's
  # aliased parameters, read infinite on every route
  bf <- file.path(refdir, paste0(id, ".bnd.tsv"))
  at_lim <- character(0)
  if (file.exists(bf)) {
    bt <- fc_read_tsv(bf)
    at_lim <- bt$key[bt$at_limit %in% c(TRUE, "TRUE")]
  }
  ovr <- unique(c(at_lim, intersect(cs$ref$alias %||% character(0),
                                    names(A))))
  for (k in ovr) {
    A[[k]] <- Inf
    B[[k]] <- Inf
    if (k %in% names(I)) I[[k]] <- Inf
  }
  fn_ref <- num(meta$fn_ref)
  dv <- num(meta$route_diff)
  tol_v <- fc_thr$ref_value_abs + fc_thr$ref_value_rel * abs(fn_ref)
  vwhy <- character(0)
  # one start suffices where route B is an exhaustive exact profile (the
  # case says so, ref$exhaustive) and agrees within tol_value
  exh <- isTRUE(cs$ref$exhaustive) && is.finite(dv) && abs(dv) <= tol_v
  if (num(meta$n_reached) < 2 && !exh) {
    vwhy <- c(vwhy, "best reached by one start")
  }
  if (!is.finite(dv) || abs(dv) > fc_thr$ref_value_coarse) {
    vwhy <- c(vwhy, sprintf("routes differ by %.3g", dv))
  }
  if (length(cs$ref$unsettled)) vwhy <- c(vwhy, cs$ref$unsettled)
  if (grepl("carries no prior", meta$why %||% "")) {
    vwhy <- c(vwhy, "centered tape carries no prior")
  }
  short_floor <- if (!length(vwhy) && abs(dv) > tol_v) 10 * abs(dv) else 0
  value_settled <- !length(vwhy)
  se_scored <- !isFALSE(cs$ref$se_scored)
  ab <- agree(A, B)
  ai <- agree(A, I)
  bi <- agree(B, I)
  negA <- is.finite(num(meta$min_eig_rel)) && num(meta$min_eig_rel) < -1e-6
  # Per parameter: the SE is settled where two routes agree on it (both
  # infinite, or both finite within ref_se_rel); A's value is used where A
  # is one of the two (and A has no negative curvature), else B's. A
  # parameter only one route measures, or where they disagree, is not
  # settled: on c-ber-rs-b A and glmmTMB agree on the coefficients
  # (0.0034) while A and B differ by 0.27 on a log sd glmmTMB does not
  # report, and the package agrees with B there.
  k1 <- function(x, y) {
    if (is.na(x) || is.na(y)) return(FALSE)
    if (is.infinite(x) || is.infinite(y)) return(is.infinite(x) &&
                                                   is.infinite(y))
    x > 0 && abs(y / x - 1) <= fc_thr$ref_se_rel
  }
  keys <- names(A)
  src <- vapply(keys, function(k) {
    if (!negA && k1(A[[k]], B[[k]])) return("A")
    if (!negA && k1(A[[k]], I[[k]])) return("A")
    if (k1(B[[k]], I[[k]])) return("B")
    if (is.na(A[[k]]) && is.na(B[[k]])) return("na")
    "none"
  }, "")
  se_use <- ifelse(src == "A", A, ifelse(src == "B", B, NA_real_))
  bad <- keys[src == "none"]
  use <- paste(names(table(src)), table(src), sep = "=", collapse = ",")
  swhy <- character(0)
  if (se_scored && length(bad)) {
    swhy <- sprintf(paste0("SE of %s not settled (A/B %.3g, A/I %.3g, ",
                           "B/I %.3g%s)"), paste(bad, collapse = ", "),
                    ab$rel, ai$rel, bi$rel,
                    if (negA) "; negative curvature in A" else "")
  }
  # scored on its settled parameters; not at all where none is settled
  se_settled <- sum(src %in% c("A", "B")) > 0
  tab$se_use <- fc_num(se_use)
  fc_write_tsv(tab, tf)
  why <- c(vwhy, swhy, if (short_floor > 0) sprintf(
    "coarse value: routes differ by %.3g, short above %.3g", dv, short_floor))
  meta$value_settled <- value_settled
  meta$se_settled <- se_settled
  meta$se_scored <- se_scored
  meta$se_route <- use
  # the kind of the value's second route: "frm on the standardized twin"
  # is the same package on another tape, not an independent implementation
  meta$route_kind <- if (identical(meta$route, "self")) "self" else
    if (grepl("^frm on", meta$route_how %||% "")) "package-twin" else
      "independent"
  meta$se_keys_settled <- sum(src %in% c("A", "B"))
  meta$se_keys_unsettled <- length(bad)
  meta$se_keys_override <- paste(ovr, collapse = ";")
  meta$ref_in_box <- ref_in_box
  meta$out_of_box_keys <- oob
  meta$se_ab <- ab$rel
  meta$se_ai <- ai$rel
  meta$se_bi <- bi$rel
  meta$short_floor <- short_floor
  # fully settled: the value (not coarse) and every SE; scoring needs
  # only se_settled, at least one parameter settled
  meta$settled <- value_settled && short_floor == 0 &&
    (!length(bad) || !se_scored)
  meta$why <- paste(why, collapse = "; ")
  fc_write_tsv(meta, mf)
  rows[[id]] <- meta
}
keep <- c("id", "kind", "tape", "fn_ref", "n_starts", "n_reached",
          "n_reached_tight", "best_from", "route", "route_how", "route_diff",
          "route_kind", "se_route", "se_keys_settled", "se_keys_unsettled",
          "se_keys_override", "se_ab", "se_ai", "se_bi", "n_lost_ref",
          "n_at_bound", "ref_in_box", "out_of_box_keys",
          "no_max", "se_scored", "value_settled", "se_settled",
          "short_floor", "settled", "why", "seconds")
all <- do.call(rbind, lapply(rows, function(m) {
  m <- as.list(m)
  as.data.frame(lapply(stats::setNames(keep, keep), function(k)
    if (is.null(m[[k]])) NA else m[[k]][1]), stringsAsFactors = FALSE)
}))
fc_write_tsv(all, file.path(fc_root(), "data", "references.tsv"))
cat(sprintf("SETTLE: %d references; settled %d; value settled %d; SE settled %d; no_max %d\n",
            nrow(all), sum(all$settled %in% TRUE), sum(all$value_settled %in% TRUE),
            sum(all$se_settled %in% TRUE), sum(all$no_max %in% TRUE)))
