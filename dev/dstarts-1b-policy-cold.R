# Lane dstarts, phase 1b punch round 1: dev/dstarts-1b-policy.R with the
# starts spread around the COLD start (the start frm() builds with no
# user `start`: make_start(frame, NULL, prior entries), as fit_assembled()
# builds it), for the cases that pass a user start. The first run starts
# at the cold start itself. Everything else is as in
# dev/dstarts-1b-policy.R (whose header describes the policies); output
# in <out-dir>/policy-cold/.
#   Rscript dev/dstarts-1b-policy-cold.R <out-dir> <case-id> <draws>
ds_cold_start <- function(u, ob) {
  ns <- asNamespace("frmtmb")
  pe <- if (length(u$prior)) tryCatch(ns$resolve_prior_input(
    list(frame = u$frame, spec = u$spec), u$prior)$entries,
    error = function(e) NULL)
  tpl <- ns$make_start(u$frame, NULL, pe)
  p <- ns$outer_from_template(tpl, ob, u$frame)
  if (is.null(p) || length(p) != length(ob$par)) stop("no cold start")
  as.numeric(p)
}
#   Rscript dev/dstarts-1b-policy.R <out-dir> <case-id> <draws, comma-separated>
# Per draw, in one process:
#   1. frm() as the case calls it (0.88.0), timed; its point's objective.
#   2. The tape alone (the same call with dry_run = "objective"), timed.
#   3. 16 nlminb() runs on that tape, with no other machinery: the tape's
#      own start, then 15 points of a randomly shifted Halton sequence
#      (one shift per case, set.seed(20261210)) in start +- 2 on every
#      outer parameter (the optimizer scale), clipped into the fit's own
#      bounds (fit$cache$bounds: the caller's and a prior's). Each run:
#      nlminb defaults but iter.max = eval.max = 1000; objective and
#      gradient evaluations counted.
#   4. frm() again, timed (the cost control: the two frm() times).
# Policy A_k (k = 4, 8, 16): the first k runs; it reports its best end,
# and it "warns" when fewer than 2 of its runs end within 1e-3 of that
# best (no second start confirms it) or the best run's code is not 0.
# Policy H_k: frm()'s point and A_k's ends together, warned by the same
# rule over the k + 1 points (frm()'s own warnings are not used).
# The gap is the objective at the reported point minus the baseline's
# reference value of the same draw (fn_ref_k, baseline-088.tsv), both on
# the user's tape; classification as fc_classify() on the gap alone
# (SE outcomes are not scored: a policy on starts says nothing on SEs).
# Writes <out-dir>/policy/<id>.tsv.
a <- commandArgs(TRUE); out <- a[1]; id <- a[2]
draws <- as.integer(strsplit(a[3], ",", fixed = TRUE)[[1]])
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
ref <- read_ref(id)
dir.create(file.path(out, "policy-cold"), showWarnings = FALSE, recursive = TRUE)
primes <- function(n) {
  p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x)
    x <- x + 1L }
  p
}
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }
  r }
tm <- function(expr) { t0 <- as.numeric(Sys.time())
  v <- expr; list(v = v, sec = as.numeric(Sys.time()) - t0) }
K <- 16L; W <- 2
rows <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  b <- ds_base(id, k)
  f1 <- tm(fc_capture(cs$fit(d)))
  fit <- f1$v$value
  tp <- tm(fc_capture(cs$fit(d, dry_run = "objective")))
  ob <- if (!inherits(tp$v$value, "error")) tp$v$value$obj
  res <- list()
  ok_layout <- !inherits(fit, "error") && !is.null(ob) &&
    identical(names(ob$par), names(fit$opt$par))
  if (!is.null(ob)) {
    np <- length(ob$par)
    bd <- if (!inherits(fit, "error") && !is.null(fit$cache$bounds))
      fit$cache$bounds else list(lower = -Inf, upper = Inf)
    lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
    hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
    p0 <- ds_cold_start(tp$v$value, ob)
    set.seed(20261210); sh <- stats::runif(np)
    pr <- primes(np)
    starts <- rbind(p0, t(vapply(seq_len(K - 1L), function(i) {
      u <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1
      p0 + W * (2 * u - 1)
    }, numeric(np))))
    eps <- 1e-8 * pmax(1, abs(starts))
    starts <- pmin(pmax(starts, matrix(lo, K, np, byrow = TRUE) + eps),
                   matrix(hi, K, np, byrow = TRUE) - eps)
    fn <- fc_safe_fn(ob)
    for (j in seq_len(K)) {
      cnt <- 0L
      f_c <- function(x) { cnt <<- cnt + 1L; ob$fn(x) }
      g_c <- function(x) { cnt <<- cnt + 1L; ob$gr(x) }
      r <- tm(tryCatch(suppressWarnings(stats::nlminb(starts[j, ], f_c, g_c,
        lower = lo, upper = hi,
        control = list(iter.max = 1000, eval.max = 1000))),
        error = function(e) NULL))
      v <- if (is.null(r$v)) NA_real_ else fn(r$v$par)
      res[[j]] <- list(f = v, code = if (is.null(r$v)) NA else r$v$convergence,
                       sec = r$sec, evals = cnt)
    }
  }
  f2 <- tm(fc_capture(cs$fit(d)))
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
  cv <- vapply(res, function(x) as.numeric(x$code), 0)
  fn_pkg <- if (!inherits(fit, "error") && ok_layout) fc_safe_fn(ob)(as.numeric(fit$opt$par)) else NA_real_
  for (kk in c(4L, 8L, 16L)) {
    if (!length(res)) next
    f <- fv[seq_len(kk)]; c0 <- cv[seq_len(kk)]
    best <- suppressWarnings(min(f, na.rm = TRUE))
    jb <- which(f == best)[1]
    nreach <- sum(is.finite(f) & f <= best + 1e-3)
    warnA <- !is.finite(best) || nreach < 2 || !isTRUE(c0[jb] == 0)
    fh <- c(fn_pkg, f)
    bh <- suppressWarnings(min(fh, na.rm = TRUE))
    nh <- sum(is.finite(fh) & fh <= bh + 1e-3)
    warnH <- !is.finite(bh) || nh < 2
    sec_A <- tp$sec + sum(vapply(res[seq_len(kk)], function(x) x$sec, 0))
    rows[[length(rows) + 1L]] <- data.frame(
      id = id, kind = cs$kind, k = k, K = kk,
      pkg_outcome = if (nrow(b)) b$outcome else NA,
      A_outcome = classify(best, warnA), H_outcome = classify(bh, warnH),
      A_gap = best - base_f, H_gap = bh - base_f,
      pkg_gap = fn_pkg - base_f, A_reach = nreach, H_reach = nh,
      A_sec = sec_A, H_sec = sec_A + min(f1$sec, f2$sec),
      pkg_sec = min(f1$sec, f2$sec), pkg_sec_ratio = f2$sec / f1$sec,
      tape_sec = tp$sec,
      A_evals = sum(vapply(res[seq_len(kk)], function(x) x$evals, 0L)),
      np = length(ob$par), layout_ok = ok_layout,
      pkg_error = inherits(fit, "error"), stringsAsFactors = FALSE)
  }
  cat(sprintf("%s k=%d done (%d starts)\n", id, k, length(res)))
}
if (length(rows)) fc_write_tsv(do.call(rbind, rows),
                               file.path(out, "policy-cold", paste0(id, ".tsv")))
cat("POLICY CASE DONE", id, "\n")
