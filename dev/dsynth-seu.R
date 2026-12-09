# Lane dsynth (design round d089), punch list item 2: the standard errors
# and verdicts at the point the start check reports. Adapted from the
# reviewer's dev/dsynth-rev-seu.R (same recipe and scoring); adds timing.
#   Rscript dev/dsynth-seu.R <case-id> <draws, comma-separated>
# Run from the worktree root; writes dev/dsynth-out/seu/<id>.tsv.
#
# Per draw:
#   1. The lane's recipe of dev/dsynth-policy.R, steps 1 to 3, unchanged:
#      frm() as the case calls it, the dry-run tape, 16 nlminb() starts
#      (cold start + 15 Halton points, shift set.seed(20261210), +- 2,
#      clipped into the fit's bounds). The best end is p_m; its gap must
#      equal the lane's H_gap at K = 16 (column gap_m, checked by the
#      reviewer against dev/dsynth-out/policy/<id>.tsv).
#   2. Route A, sdreport at p_m: RTMB::sdreport(tape, par.fixed = p_m);
#      pdHess and the outer SEs sqrt(diag(cov.fixed)), scored against the
#      reference's se_use by the corpus rule of run.R (lost wrong, finite
#      wrong, relative error above 0.05).
#   Timing (added): frm() twice before the starts; frm_sec is the lower;
#      B_sec is route B's frm() from p_m; B_over_frm their ratio.
#   3. Route B, the package from p_m: frm() again with start = the fit's
#      template set to p_m (outer_into_template()); scored as run.R scores
#      a draw (gap to fn_ref_k; on the centered tape for a centered
#      reference; warnings of the fit, summary() and the SE read,
#      policy classes apart; fc_classify()).
# Library rellib-r29 (read-only), via the lane's dev/dsynth-lib.R (corpus
# loader only; no join code).
a <- commandArgs(TRUE)
id <- a[1]
draws <- as.integer(strsplit(a[2], ",", fixed = TRUE)[[1]])
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
out <- file.path(ds_tree, "dev", "dsynth-out", "seu")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
ref <- read_ref(id)
tab <- ref$tab
se_col <- if (!is.null(tab$se_use)) tab$se_use else tab$se_ref
se_ref <- stats::setNames(suppressWarnings(as.numeric(se_col)), tab$key)
primes <- function(n) { p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x); x <- x + 1L }
  p }
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }
  r }
score_se <- function(sp) {
  kk <- intersect(names(sp), names(se_ref)); kk <- kk[!is.na(se_ref[kk])]
  s <- sp[kk]; f <- se_ref[kk]
  lost <- !is.finite(s); both <- is.finite(s) & is.finite(f) & f > 0
  rel <- if (any(both)) max(abs(s[both] / f[both] - 1)) else NA_real_
  lw <- kk[lost & is.finite(f)]; fw <- kk[!lost & is.infinite(f)]
  list(n = length(kk), rel = rel,
       worst = if (any(both)) kk[both][which.max(abs(s[both] / f[both] - 1))] else "",
       lost_wrong = paste(lw, collapse = ";"), finite_wrong = paste(fw, collapse = ";"),
       wrong = length(lw) > 0 || length(fw) > 0 || (is.finite(rel) && rel > 0.05))
}
K <- 16L; W <- 2
rows <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  b <- ds_base(id, k)
  t0 <- as.numeric(Sys.time())
  fit <- fc_capture(cs$fit(d))$value
  f1_sec <- as.numeric(Sys.time()) - t0
  t0 <- as.numeric(Sys.time())
  invisible(fc_capture(cs$fit(d)))
  f3_sec <- as.numeric(Sys.time()) - t0
  tp <- fc_capture(cs$fit(d, dry_run = "objective"))$value
  ob <- tp$obj
  np <- length(ob$par)
  bd <- if (!is.null(fit$cache$bounds)) fit$cache$bounds else list(lower = -Inf, upper = Inf)
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  p0 <- tryCatch(ds_cold_start(tp, ob), error = function(e) NULL)
  if (is.null(p0)) p0 <- as.numeric(ob$par)
  set.seed(20261210); sh <- stats::runif(np)
  pr <- primes(np)
  starts <- rbind(p0, t(vapply(seq_len(K - 1L), function(i) {
    uu <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1
    p0 + W * (2 * uu - 1) }, numeric(np))))
  eps <- 1e-8 * pmax(1, abs(starts))
  starts <- pmin(pmax(starts, matrix(lo, K, np, byrow = TRUE) + eps),
                 matrix(hi, K, np, byrow = TRUE) - eps)
  fn <- fc_safe_fn(ob)
  ends <- lapply(seq_len(K), function(j) {
    r <- tryCatch(suppressWarnings(stats::nlminb(starts[j, ], ob$fn, ob$gr, lower = lo, upper = hi,
      control = list(iter.max = 1000, eval.max = 1000))), error = function(e) NULL)
    if (is.null(r)) list(f = NA_real_, par = NULL) else list(f = fn(r$par), par = r$par)
  })
  fv <- vapply(ends, function(x) x$f, 0)
  jb <- which(is.finite(fv) & fv == min(fv, na.rm = TRUE))[1]
  pm <- stats::setNames(ends[[jb]]$par, names(ob$par))
  fn_ref <- as.numeric(b$fn_ref_k)
  row <- list(id = id, k = k, base = b$outcome, gap_m = fv[jb] - fn_ref,
              maxabs_m = max(abs(pm)), key_maxabs = names(pm)[which.max(abs(pm))])
  # route A: sdreport at p_m on the tape
  keys <- fc_outer_keys(fit)
  sdr <- tryCatch(suppressWarnings(RTMB::sdreport(ob, par.fixed = as.numeric(pm))),
                  error = function(e) e)
  if (inherits(sdr, "error")) {
    row$A_pdHess <- NA; row$A_note <- substr(conditionMessage(sdr), 1, 80)
    row$A_wrong <- NA
  } else {
    v <- suppressWarnings(sqrt(diag(sdr$cov.fixed)))
    sa <- stats::setNames(as.numeric(v), keys)
    sc <- score_se(sa)
    row$A_pdHess <- isTRUE(sdr$pdHess); row$A_note <- ""
    row$A_n <- sc$n; row$A_rel <- sc$rel; row$A_worst <- sc$worst
    row$A_lost_wrong <- sc$lost_wrong; row$A_finite_wrong <- sc$finite_wrong
    row$A_wrong <- sc$wrong
  }
  # route B: the package from p_m
  tpl <- ds_ns$outer_into_template(fit$estimates, pm, fit$frame)
  t0 <- as.numeric(Sys.time())
  cap <- fc_capture(cs$fit(d, start = tpl))
  row$B_sec <- as.numeric(Sys.time()) - t0
  row$frm_sec <- min(f1_sec, f3_sec)
  row$B_over_frm <- row$B_sec / row$frm_sec
  f2 <- cap$value
  if (inherits(f2, "error")) {
    row$B_status <- "error"; row$B_outcome <- "ERROR"; row$B_note <- substr(conditionMessage(f2), 1, 100)
  } else {
    cap2 <- fc_capture({ s <- summary(f2); fc_pkg_se(f2) })
    wc <- c(cap$wcls, cap2$wcls)
    pol <- wc %in% fc_thr$policy_classes
    r <- list(status = "fit", no_max = isTRUE(ref$meta$no_max),
              value_settled = isTRUE(ref$meta$value_settled),
              se_settled = isTRUE(ref$meta$se_settled),
              se_scored = !isFALSE(ref$meta$se_scored) && !identical(ref$meta$se_scored, "FALSE"),
              short_floor = ref$meta$short_floor %||% 0, warned = any(!pol))
    pf <- as.numeric(f2$opt$par)
    r$gap <- fc_safe_fn(f2$obj)(pf) - fc_safe_fn(f2$obj)(as.numeric(tab$p_ref[tab$outer]))
    row$B_gap_user <- r$gap
    if (identical(ref$meta$tape, "centered")) {
      cen <- fc_centered(f2)
      if (!is.null(cen)) { fcc <- fc_safe_fn(cen$obj)
        r$gap <- fcc(cen$pc) - fcc(as.numeric(tab$p_ref_t[tab$outer])) }
    }
    sp <- if (inherits(cap2$value, "error")) NULL else cap2$value
    if (!is.null(sp)) {
      sc <- score_se(sp)
      r$se_rel <- sc$rel; r$se_lost_wrong <- sc$lost_wrong; r$se_finite_wrong <- sc$finite_wrong
      row$B_rel <- sc$rel; row$B_worst <- sc$worst
      row$B_lost_wrong <- sc$lost_wrong; row$B_finite_wrong <- sc$finite_wrong
    }
    row$B_status <- "fit"; row$B_gap <- r$gap
    row$B_outcome <- fc_classify(r)
    row$B_wcls <- paste(unique(wc[!pol]), collapse = ";")
    row$B_mcls <- paste(unique(c(cap$mcls, cap2$mcls)), collapse = ";")
    row$B_conv <- f2$opt$convergence
  }
  rows[[length(rows) + 1L]] <- as.data.frame(lapply(row, function(x) if (is.null(x)) NA else x),
                                             stringsAsFactors = FALSE)
  cat(sprintf("%s k=%d gap_m %.3g | A pdHess %s wrong %s rel %.3g | B %s gap %.3g wcls %s\n",
              id, k, row$gap_m, row$A_pdHess, row$A_wrong, row$A_rel %||% NA,
              row$B_outcome, row$B_gap %||% NA, row$B_wcls %||% ""))
}
cn <- unique(unlist(lapply(rows, names)))
rows <- lapply(rows, function(y) { for (c in setdiff(cn, names(y))) y[[c]] <- NA; y[cn] })
fc_write_tsv(do.call(rbind, rows), file.path(out, paste0(id, ".tsv")))
cat("DSYNTH SEU CASE DONE", id, "\n")
