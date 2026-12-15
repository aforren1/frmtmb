# Lane startchk, step 0: is the user tape's Hessian indefinite at the
# points the start check moves to (design Appendix B, section 2.2), or is
# that the noise of the Richardson Jacobian?
#   bash dev/fitcorpus/rscript.sh dev/startchk-s0.R <lib> <case-id> <draws>
# Run from the worktree root; writes dev/startchk-out/s0/<id>.tsv.
#
# Per draw: frm() as the case calls it; the dry-run tape; the 16 starts of
# dev/dsynth-seu.R (cold start + 15 shifted Halton points, +- 2, clipped,
# set.seed(20261210)); the best end p_m. If p_m is more than 1e-3 below
# frm()'s point ("moved"), read at p_m (and at frm()'s point p_f, for
# comparison) on the user tape:
#   - ad: the AD Hessian (obj$he) where the tape has one (no random effects);
#   - rich: the Richardson Jacobian of the AD gradient (the flat test's own,
#     cert_flat_jacobian()), its asymmetry at unit diagonal (half the
#     largest |H - H'| over the largest |eigenvalue|, cert_flat_read()'s),
#     and the smallest eigenvalue of its symmetric part at unit diagonal
#     over the largest;
#   - fnh: numDeriv::hessian() of the objective's values (a route that does
#     not use the gradient), same readings;
#   - line: along the eigenvector v of rich's smallest eigenvalue, in unit-
#     diagonal coordinates (step t moves p by t v / sqrt(diag)), the change
#     f(p + t v) - f(p) and f(p - t v) - f(p) for t = 1e-3, 1e-2, 1e-1; a
#     real negative curvature lowers f on both sides by about
#     t^2 |lambda| / 2 (lambda the unscaled-by-max eigenvalue at unit diagonal);
#   - the gradient's largest |component| at the point, and the noise of f
#     (|f(p) - f(p)| between two calls, the inner problem warm started).
# Then route B: frm() with start = p_m, and its certificate's flat reading.
a <- commandArgs(TRUE)
lib <- a[1]
id <- a[2]
draws <- as.integer(strsplit(a[3], ",", fixed = TRUE)[[1]])
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("frmtmb")
out <- file.path("dev", "startchk-out", "s0")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
primes <- function(n) { p <- integer(0); x <- 2L
  while (length(p) < n) { if (all(x %% p[p <= sqrt(x)] != 0)) p <- c(p, x)
    x <- x + 1L }
  p }
halton <- function(i, b) { f <- 1; r <- 0
  while (i > 0) { f <- f / b; r <- r + f * (i %% b); i <- i %/% b }
  r }
cold_start <- function(u, ob) {
  pe <- if (length(u$prior)) tryCatch(ns$resolve_prior_input(
    list(frame = u$frame, spec = u$spec), u$prior)$entries,
    error = function(e) NULL)
  tpl <- ns$make_start(u$frame, NULL, pe)
  p <- ns$outer_from_template(tpl, ob, u$frame)
  if (is.null(p) || length(p) != length(ob$par)) stop("no cold start")
  as.numeric(p)
}
read_h <- function(H) {
  if (is.null(H) || !is.matrix(H) || !all(is.finite(H))) {
    return(list(asym = NA, ratio = NA, lam = NA, vec = NULL, d = NULL,
                note = "none"))
  }
  Hs <- (H + t(H)) / 2
  d <- diag(Hs)
  if (!all(d > 0)) {
    return(list(asym = NA, ratio = -Inf, lam = NA, vec = NULL, d = d,
                note = "diag<=0"))
  }
  s <- 1 / sqrt(d)
  S <- Hs * outer(s, s)
  e <- eigen(S, symmetric = TRUE)
  big <- max(abs(e$values))
  E <- abs(H - t(H)) / 2
  list(asym = max(E * outer(s, s)) / big, ratio = min(e$values) / big,
       lam = min(e$values), vec = e$vectors[, which.min(e$values)], d = d,
       note = "")
}
read_at <- function(ob, p, tag) {
  st <- ns$obj_state_save(ob)
  on.exit(ns$obj_state_restore(ob, st), add = TRUE)
  fn <- function(q) tryCatch(as.numeric(ob$fn(q)), error = function(e) NaN)
  f0 <- fn(p); f0b <- fn(p)
  g <- tryCatch(as.numeric(ob$gr(p)), error = function(e) NA)
  ad <- if (!length(ob$env$random) && is.function(ob$he))
    tryCatch(ob$he(p), error = function(e) NULL) else NULL
  t0 <- Sys.time()
  hr <- ns$cert_flat_hessian(ob, p)
  rich_sec <- as.numeric(Sys.time() - t0, units = "secs")
  rich <- read_h(if (identical(hr$source, "richardson")) hr$H else
    if (identical(hr$source, "ad")) hr$H)
  fnh <- read_h(tryCatch(numDeriv::hessian(fn, p), error = function(e) NULL))
  adr <- read_h(ad)
  # the line test along rich's (else ad's) smallest eigenvector
  base <- if (!is.null(rich$vec)) rich else adr
  ln <- rep(NA_real_, 6)
  if (!is.null(base$vec)) {
    v <- base$vec / sqrt(base$d)
    tt <- c(1e-3, 1e-2, 1e-1)
    ln <- c(vapply(tt, function(t) fn(p + t * v) - f0, 0),
            vapply(tt, function(t) fn(p - t * v) - f0, 0))
  }
  r <- list(f = f0, f_noise = abs(f0b - f0),
            gmax = if (all(is.finite(g))) max(abs(g)) else NA,
            hsrc = hr$source %||% "", rich_sec = rich_sec,
            ad_asym = adr$asym, ad_ratio = adr$ratio, ad_lam = adr$lam,
            rich_asym = rich$asym, rich_ratio = rich$ratio,
            rich_lam = rich$lam, fnh_asym = fnh$asym, fnh_ratio = fnh$ratio,
            fnh_lam = fnh$lam,
            line_p3 = ln[1], line_p2 = ln[2], line_p1 = ln[3],
            line_m3 = ln[4], line_m2 = ln[5], line_m1 = ln[6])
  names(r) <- paste0(tag, "_", names(r))
  r
}
K <- 16L; W <- 2
rows <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  t0 <- Sys.time()
  cap <- fc_capture(cs$fit(d))
  frm_sec <- as.numeric(Sys.time() - t0, units = "secs")
  fit <- cap$value
  if (inherits(fit, "error")) { cat(id, k, "frm error\n"); next }
  tp <- fc_capture(cs$fit(d, dry_run = "objective"))$value
  ob <- tp$obj
  np <- length(ob$par)
  bd <- if (!is.null(fit$cache$bounds)) fit$cache$bounds else
    list(lower = -Inf, upper = Inf)
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  p0 <- tryCatch(cold_start(tp, ob), error = function(e) as.numeric(ob$par))
  set.seed(20261210); sh <- stats::runif(np)
  pr <- primes(np)
  starts <- rbind(p0, t(vapply(seq_len(K - 1L), function(i) {
    uu <- (vapply(pr, function(bb) halton(i, bb), 0) + sh) %% 1
    p0 + W * (2 * uu - 1) }, numeric(np))))
  eps <- 1e-8 * pmax(1, abs(starts))
  starts <- pmin(pmax(starts, matrix(lo, K, np, byrow = TRUE) + eps),
                 matrix(hi, K, np, byrow = TRUE) - eps)
  fsafe <- fc_safe_fn(ob)
  t0 <- Sys.time()
  ends <- lapply(seq_len(K), function(j) {
    r <- tryCatch(suppressWarnings(stats::nlminb(starts[j, ], ob$fn, ob$gr,
      lower = lo, upper = hi,
      control = list(iter.max = 1000, eval.max = 1000))),
      error = function(e) NULL)
    if (is.null(r)) list(f = NA_real_, par = NULL) else
      list(f = fsafe(r$par), par = r$par)
  })
  starts_sec <- as.numeric(Sys.time() - t0, units = "secs")
  fv <- vapply(ends, function(x) x$f, 0)
  pf <- as.numeric(fit$opt$par)
  ff <- fsafe(pf)
  jb <- which(is.finite(fv) & fv == min(fv, na.rm = TRUE))[1]
  moved <- !is.na(jb) && fv[jb] < ff - 1e-3
  row <- list(id = id, k = k, np = np, nrand = length(ob$env$random),
              frm_sec = frm_sec, starts_sec = starts_sec, f_frm = ff,
              f_best = if (is.na(jb)) NA else fv[jb], moved = moved,
              reach = sum(is.finite(fv) & fv <= min(c(fv, ff), na.rm = TRUE) + 1e-3) +
                (ff <= min(c(fv, ff), na.rm = TRUE) + 1e-3))
  if (moved) {
    pm <- ends[[jb]]$par
    row <- c(row, read_at(ob, pm, "m"), read_at(ob, pf, "f"))
    tpl <- ns$outer_into_template(fit$estimates,
                                  stats::setNames(pm, names(ob$par)),
                                  fit$frame)
    t0 <- Sys.time()
    capb <- fc_capture(cs$fit(d, start = tpl))
    row$B_sec <- as.numeric(Sys.time() - t0, units = "secs")
    fb <- capb$value
    if (inherits(fb, "error")) {
      row$B_status <- paste("error:", substr(conditionMessage(fb), 1, 80))
    } else {
      row$B_status <- "fit"
      row$B_f <- fsafe(as.numeric(fb$opt$par))
      row$B_conv <- fb$opt$convergence
      row$B_level <- fb$cert$level
      fl <- fb$cert$evidence$flat
      row$B_flat_src <- fl$source %||% ""
      row$B_flat_run <- isTRUE(fl$run)
      row$B_flat_ratio <- fl$ratio %||% NA
      row$B_flat_asym <- fl$asym %||% NA
      row$B_wcls <- paste(unique(capb$wcls), collapse = ";")
      row$B_mcls <- paste(unique(capb$mcls), collapse = ";")
    }
  }
  row <- lapply(row, function(x) if (is.null(x) || !length(x)) NA else x)
  rows[[length(rows) + 1L]] <- as.data.frame(row, stringsAsFactors = FALSE)
  cat(sprintf("%s k=%d moved %s f_frm %.6f f_best %.6f m_rich ratio %s asym %s | m_fnh ratio %s | line+ %s line- %s | B %s %s\n",
              id, k, moved, ff, row$f_best, format(row$m_rich_ratio %||% NA, digits = 3),
              format(row$m_rich_asym %||% NA, digits = 3),
              format(row$m_fnh_ratio %||% NA, digits = 3),
              format(row$m_line_p1 %||% NA, digits = 3),
              format(row$m_line_m1 %||% NA, digits = 3),
              row$B_status %||% "", row$B_level %||% ""))
}
cn <- unique(unlist(lapply(rows, names)))
rows <- lapply(rows, function(y) { for (c in setdiff(cn, names(y))) y[[c]] <- NA; y[cn] })
if (length(rows)) fc_write_tsv(do.call(rbind, rows), file.path(out, paste0(id, ".tsv")))
cat("STARTCHK S0 CASE DONE", id, "\n")
