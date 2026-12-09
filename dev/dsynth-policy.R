# Lane dsynth (design round d089): the start policy H_k of lane dstarts
# with the certificate's local readings at the point it reports.
#
#   Rscript dev/dsynth-policy.R <case-id> <draws, comma-separated>
# Run from this lane's worktree root; writes dev/dsynth-out/policy/<id>.tsv.
#
# Per draw, in one process (lane dstarts's dev/dstarts-1b-policy-cold.R,
# whose recipe this repeats unchanged, so its rows can be checked
# against lane dstarts's on the draws both ran):
#   1. frm() as the case calls it (0.88.0), timed.
#   2. The tape alone (the same call, dry_run = "objective"), timed.
#   3. 16 nlminb() runs on that tape: the cold start (the start frm()
#      builds with no user start), then 15 points of a shifted Halton
#      sequence (shift set.seed(20261210)) in cold start +- 2 on every
#      outer parameter, clipped into the fit's own bounds; nlminb
#      defaults, iter.max = eval.max = 1000.
#   4. frm() again (the timing control; the lower time is frm()'s).
# Policy H_k (k = 4, 8, 16): frm()'s point and the first k ends; it
# reports the best and "disagrees" when fewer than 2 of the k + 1
# points end within 1e-3 of that best.
# Added by this lane (the certificate's local readings, lane dcert's
# formulas, dev/dsynth-lib.R ds_curv()):
#   - at frm()'s point, on fit$obj with the fit's par_units (lane dcert's
#     reading: emr_pkg, hdiag_pkg, eigabs_pkg);
#   - at H_k's reported point, on the tape: emr_H, hdiag_H, eigabs_H
#     (par_units of the fit); when that point is frm()'s own (within
#     1e-3), H's reading is frm()'s;
#   - `moved`: H_k reports an end of a start more than 1e-3 below frm()'s
#     point; maxabs_H and key_maxabs_H: the largest |parameter| there.
#   - R_gap, R_outcome: the point the design reports, frm()'s own unless
#     `moved` (an end within 1e-3 of frm()'s value does not replace it);
#     H_gap, H_outcome are lane dstarts's (the best of the k + 1).
# The gap is the objective minus the baseline's reference value of the
# same draw (fn_ref_k), on the user's tape, as lane dstarts scores it.
a <- commandArgs(TRUE)
id <- a[1]
draws <- as.integer(strsplit(a[2], ",", fixed = TRUE)[[1]])
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
out <- file.path(ds_tree, "dev", "dsynth-out", "policy")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
ref <- read_ref(id)
primes <- function(n) {
  p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x)
    x <- x + 1L }
  p
}
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }
  r }
K <- 16L; W <- 2
rows <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  b <- ds_base(id, k)
  f1 <- ds_tm(fc_capture(cs$fit(d)))
  fit <- f1$v$value
  tp <- ds_tm(fc_capture(cs$fit(d, dry_run = "objective")))
  ob <- if (!inherits(tp$v$value, "error")) tp$v$value$obj
  res <- list()
  ok_layout <- !inherits(fit, "error") && !is.null(ob) &&
    identical(names(ob$par), names(fit$opt$par))
  cold_note <- ""
  if (!is.null(ob)) {
    np <- length(ob$par)
    bd <- if (!inherits(fit, "error") && !is.null(fit$cache$bounds))
      fit$cache$bounds else list(lower = -Inf, upper = Inf)
    lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
    hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
    p0 <- tryCatch(ds_cold_start(tp$v$value, ob), error = function(e) NULL)
    if (is.null(p0)) { p0 <- as.numeric(ob$par); cold_note <- "tape start" }
    cold_note <- paste0(cold_note, sprintf(" |cold-tape| %.3g",
                                           max(abs(p0 - as.numeric(ob$par)))))
    set.seed(20261210); sh <- stats::runif(np)
    pr <- primes(np)
    starts <- rbind(p0, t(vapply(seq_len(K - 1L), function(i) {
      uu <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1
      p0 + W * (2 * uu - 1)
    }, numeric(np))))
    eps <- 1e-8 * pmax(1, abs(starts))
    starts <- pmin(pmax(starts, matrix(lo, K, np, byrow = TRUE) + eps),
                   matrix(hi, K, np, byrow = TRUE) - eps)
    fn <- fc_safe_fn(ob)
    for (j in seq_len(K)) {
      cnt <- 0L
      f_c <- function(x) { cnt <<- cnt + 1L; ob$fn(x) }
      g_c <- function(x) { cnt <<- cnt + 1L; ob$gr(x) }
      r <- ds_tm(suppressWarnings(stats::nlminb(starts[j, ], f_c, g_c,
        lower = lo, upper = hi,
        control = list(iter.max = 1000, eval.max = 1000))))
      ok <- is.list(r$v) && !inherits(r$v, "error")
      v <- if (!ok) NA_real_ else fn(r$v$par)
      res[[j]] <- list(f = v, code = if (!ok) NA else r$v$convergence,
                       par = if (!ok) NULL else r$v$par,
                       sec = r$sec, evals = cnt)
    }
  }
  f2 <- ds_tm(fc_capture(cs$fit(d)))
  fn_ref <- if (nrow(b)) as.numeric(b$fn_ref_k) else NA_real_
  no_max <- isTRUE(ref$meta$no_max)
  sup <- cs$ref$sup
  base_f <- if (is.numeric(sup) && no_max) sup else fn_ref
  vs <- isTRUE(ref$meta$value_settled)
  floor <- as.numeric(ref$meta$short_floor %||% 0)
  classify <- function(f, warned) {
    if (!no_max && !vs) return("UNSCORED")
    if (!is.finite(f)) return(if (warned) "SHORT-WARNED" else "SHORT-SILENT")
    w <- if (warned) "WARNED" else "SILENT"
    if (no_max) return(paste0("SHORT-", w))
    gap <- f - base_f
    if (!is.finite(gap)) return("UNSCORED")
    if (gap < -fc_thr$ref_beaten) return("REF-BEATEN")
    if (gap > max(fc_thr$gap_short, floor)) return(paste0("SHORT-", w))
    if (gap > fc_thr$gap_short || floor > 0) return("UNSCORED")
    paste0("CORRECT-", if (warned) "WARNED" else "QUIET")
  }
  fv <- vapply(res, function(x) x$f, 0)
  fn_pkg <- if (ok_layout) fc_safe_fn(ob)(as.numeric(fit$opt$par)) else NA_real_
  u <- if (!inherits(fit, "error")) fit$par_units %||% 1 else 1
  cp <- if (!inherits(fit, "error") && length(fit$opt$par))
    ds_curv(fit$obj, as.numeric(fit$opt$par), u) else
      list(h_sec = NA, emr = NA, hdiag = NA, eig_abs = NA, h_note = "no fit")
  for (kk in c(4L, 8L, 16L)) {
    if (!length(res)) next
    f <- fv[seq_len(kk)]
    fh <- c(fn_pkg, f)
    bh <- suppressWarnings(min(fh, na.rm = TRUE))
    nh <- sum(is.finite(fh) & fh <= bh + 1e-3)
    disagree <- !is.finite(bh) || nh < 2
    jb <- which(is.finite(f) & f == suppressWarnings(min(f, na.rm = TRUE)))[1]
    moved <- is.finite(bh) && (!is.finite(fn_pkg) || bh < fn_pkg - 1e-3)
    if (moved && !is.na(jb)) {
      pH <- res[[jb]]$par
      cH <- ds_curv(ob, pH, u)
      ia <- which.max(abs(pH))
      maxabs <- abs(pH[ia]); keyabs <- names(ob$par)[ia] %||% as.character(ia)
    } else {
      cH <- cp
      pp <- if (!inherits(fit, "error")) as.numeric(fit$opt$par) else numeric(0)
      maxabs <- if (length(pp)) max(abs(pp)) else NA
      keyabs <- if (length(pp)) names(fit$opt$par)[which.max(abs(pp))] else ""
    }
    rows[[length(rows) + 1L]] <- data.frame(
      id = id, kind = cs$kind, k = k, K = kk,
      pkg_outcome = if (nrow(b)) b$outcome else NA,
      pkg_warned = if (nrow(b)) b$warned else NA,
      H_outcome = classify(bh, disagree), H_gap = bh - base_f,
      R_outcome = classify(if (moved) bh else fn_pkg, disagree),
      R_gap = (if (moved) bh else fn_pkg) - base_f,
      pkg_gap = fn_pkg - base_f, H_reach = nh, disagree = disagree,
      moved = moved,
      H_sec = tp$sec + sum(vapply(res[seq_len(kk)], function(x) x$sec, 0)) +
        min(f1$sec, f2$sec),
      pkg_sec = min(f1$sec, f2$sec), pkg_sec_ratio = f2$sec / f1$sec,
      tape_sec = tp$sec,
      evals = sum(vapply(res[seq_len(kk)], function(x) x$evals, 0L)),
      np = length(ob$par), layout_ok = ok_layout,
      pkg_error = inherits(fit, "error"),
      emr_pkg = cp$emr, hdiag_pkg = cp$hdiag, eigabs_pkg = cp$eig_abs,
      hsec_pkg = cp$h_sec, hnote_pkg = cp$h_note,
      emr_H = cH$emr, hdiag_H = cH$hdiag, eigabs_H = cH$eig_abs,
      hsec_H = cH$h_sec, hnote_H = cH$h_note,
      maxabs_H = maxabs, key_maxabs_H = keyabs, cold_note = cold_note,
      stringsAsFactors = FALSE)
  }
  cat(sprintf("%s k=%d done (%d starts)\n", id, k, length(res)))
}
if (length(rows)) fc_write_tsv(do.call(rbind, rows),
                               file.path(out, paste0(id, ".tsv")))
cat("DSYNTH POLICY CASE DONE", id, "\n")
