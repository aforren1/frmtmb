# Lane dcert (design round d089), phase 1b, items 6 and 7: rerun corpus
# draws with every condition's TEXT kept (the baseline keeps the class
# only, and an unclassed warning reads "frmtmb_warning"), the SE check's
# own state (tier, deferral, se_explained, lost reasons), and the
# candidate evidence tests of item 7, each timed.
#
#   Rscript dev/dcert-probe.R <case-id> <max-draws> <out-dir>
# Run from the worktree root of frmtmb-wt-dcert; the script reads the
# corpus (cases, lib.R) from frmtmb-wt-dcorpus READ-ONLY, with that tree
# as its working directory for lib.R's relative paths, and writes only
# <out-dir>/<case-id>.tsv (an absolute path in this tree).
#
# Candidate tests (all on the fit's own objective fit$obj at its point):
#   ss3   second start: three nlminb runs from p + u z, z ~ N(0, 1) per
#         coordinate (seed 1000 + k), u the fit's par_units; alarm when one
#         ends lower than the fit by more than 1e-3 (a higher maximum)
#   ss3w  the same with z ~ N(0, 9) (sd 3; seed 2000 + k)
#   ss0   second start from the tape's own start (fit$obj$par); same alarm
#   g_raw largest absolute outer gradient; alarm above 1e-3
#   g_opt largest |g u| (the optimizer's coordinates); alarm above 1e-3
#   nd    Newton decrement 0.5 g' H+ g over the directions of the
#         unit-diagonal Hessian above 1e-9 of its largest eigenvalue (no
#         trip-wire); alarm above 1e-3
#   eig   smallest eigenvalue of the unit-diagonal Hessian over its
#         largest: alarm "neg" below -1e-6, "flat" in [-1e-6, 1e-9)
#   se2   the package's SEs against those of the pseudo-inverse of the AD
#         (or Richardson-of-gradient) Hessian at the fit's point, by the
#         corpus's own rules (fc_se_from_H()): alarm when a parameter is
#         lost on one side only, or off by more than 5 percent. NOT
#         independent of the reference: the reference's route A applies
#         the same rules at the reference point.
# H is fc_hess_ad(): the AD Hessian without random effects, else the
# Richardson Jacobian of the AD gradient.

a <- commandArgs(TRUE)
id <- a[1]
maxd <- as.integer(a[2])
out <- normalizePath(a[3], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus"
setwd(corpus)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("frmtmb")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))

txt <- function(x) gsub("[\t\r\n]+", " ", paste(substr(x, 1, 200),
                                                   collapse = " || "))
tm <- function(expr) {
  t0 <- as.numeric(Sys.time())
  v <- tryCatch(expr, error = function(e) e)
  list(v = v, s = as.numeric(Sys.time()) - t0)
}

probe <- function(k) {
  d <- fc_draw_data(cs, k)
  t0 <- as.numeric(Sys.time())
  cap <- fc_capture(cs$fit(d))
  fit_sec <- as.numeric(Sys.time()) - t0
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, k = k, fit_sec = fit_sec,
            wcls_all = paste(cap$wcls, collapse = ";"),
            wtxt = txt(cap$wmsg),
            mcls_all = paste(cap$mcls, collapse = ";"),
            mtxt = txt(cap$mmsg))
  if (inherits(fit, "error")) {
    r$status <- "error"
    r$err_class <- fc_cond_class(fit)
    r$err_txt <- txt(conditionMessage(fit))
    return(r)
  }
  r$status <- "fit"
  r$conv <- fit$opt$convergence
  r$fn_fit <- format(fc_safe_fn(fit$obj)(as.numeric(fit$opt$par)),
                     digits = 17)
  ch <- fit$cache
  r$se_explained <- if (is.environment(ch)) format(ch$se_explained %||% "")
  r$se_deferred <- if (is.environment(ch)) !is.null(ch$se_deferred)
  r$conv_classes <- if (is.environment(ch))
    paste(ch$conv_classes %||% character(0), collapse = ";")
  an <- if (is.environment(ch)) ch$se_fit_an %||% ch$se_analysis
  r$se_tier_fit <- if (!is.null(an$tier)) an$tier else NA
  r$se_remeasured_fit <- isTRUE(an$remeasured)
  t1 <- as.numeric(Sys.time())
  cap2 <- fc_capture({
    s <- summary(fit)
    fc_pkg_se(fit)
  })
  r$post_sec <- as.numeric(Sys.time()) - t1
  r$post_wcls <- paste(cap2$wcls, collapse = ";")
  r$post_wtxt <- txt(cap2$wmsg)
  r$post_mcls <- paste(cap2$mcls, collapse = ";")
  r$post_mtxt <- txt(cap2$mmsg)
  an <- if (is.environment(ch)) ch$se_fit_an %||% ch$se_analysis
  r$se_tier <- if (!is.null(an$tier)) an$tier else NA
  sdr <- tryCatch(ns$sdr_of(fit), error = function(e) NULL)
  lost <- sdr$se_lost
  r$se_lost_reasons <- if (length(lost))
    paste(paste0(names(lost), ":", lost), collapse = ";") else ""
  r$pdHess <- isTRUE(sdr$pdHess)
  se_pkg <- if (inherits(cap2$value, "error")) NULL else cap2$value

  p <- as.numeric(fit$opt$par)
  np <- length(p)
  r$np <- np
  if (!np) return(r)
  obj <- fit$obj
  saved <- ns$obj_state_save(obj)
  on.exit(ns$obj_state_restore(obj, saved), add = TRUE)
  fn <- fc_safe_fn(obj)
  gr <- fc_safe_gr(obj)
  f0 <- fn(p)
  u <- rep_len(as.numeric(fit$par_units %||% 1), np)
  bx <- fc_bounds(fit, np)
  run_from <- function(q0) {
    q0 <- pmin(pmax(q0, bx$lower / u), bx$upper / u)
    o <- tryCatch(suppressWarnings(stats::nlminb(
      q0, function(q) fn(q * u), function(q) gr(q * u) * u,
      lower = bx$lower / u, upper = bx$upper / u,
      control = list(iter.max = 500, eval.max = 1000))),
      error = function(e) NULL)
    if (is.null(o)) Inf else fn(o$par * u)
  }
  # ss3
  x <- tm({
    set.seed(1000 + k)
    vapply(1:3, function(j) run_from(p / u + stats::rnorm(np)), 0)
  })
  r$ss3_sec <- x$s
  r$ss3_gain <- if (is.numeric(x$v)) f0 - min(x$v) else NA
  r$ss3_gain1 <- if (is.numeric(x$v)) f0 - x$v[1] else NA
  ns$obj_state_restore(obj, saved)
  # ss3w: the same at sd 3
  x <- tm({
    set.seed(2000 + k)
    vapply(1:3, function(j) run_from(p / u + 3 * stats::rnorm(np)), 0)
  })
  r$ss3w_sec <- x$s
  r$ss3w_gain <- if (is.numeric(x$v)) f0 - min(x$v) else NA
  ns$obj_state_restore(obj, saved)
  # ss0
  x <- tm(run_from(as.numeric(obj$par) / u))
  r$ss0_sec <- x$s
  r$ss0_gain <- if (is.numeric(x$v)) f0 - x$v else NA
  ns$obj_state_restore(obj, saved)
  # gradient
  x <- tm(gr(p))
  r$g_sec <- x$s
  g <- if (is.numeric(x$v)) x$v else rep(NA_real_, np)
  r$g_raw <- max(abs(g))
  r$g_opt <- max(abs(g * u))
  # Hessian, Newton decrement, eigenvalues
  x <- tm(fc_hess_ad(obj, p))
  r$h_sec <- x$s
  ns$obj_state_restore(obj, saved)
  H <- if (is.matrix(x$v)) x$v else NULL
  if (!is.null(H) && all(is.finite(H)) && all(diag(H) > 0)) {
    D <- sqrt(diag(H))
    S <- H / outer(D, D)
    e <- eigen((S + t(S)) / 2, symmetric = TRUE)
    big <- max(abs(e$values))
    r$eig_min_rel <- min(e$values) / big
    keep <- e$values > 1e-9 * big
    gs <- drop(crossprod(e$vectors[, keep, drop = FALSE], g / D))
    r$nd <- 0.5 * sum(gs^2 / e$values[keep])
  } else {
    r$eig_min_rel <- if (is.null(H)) NA else if (!all(is.finite(H))) NA else
      -Inf
    r$nd <- NA
    r$h_note <- if (is.null(H)) "no Hessian" else if (!all(is.finite(H)))
      "Hessian not finite" else "a diagonal entry <= 0"
  }
  # se2
  if (!is.null(H) && !is.null(se_pkg) && all(is.finite(H))) {
    keys <- fc_outer_keys(fit)
    sh <- fc_se_from_H(H, keys)
    sp <- se_pkg[keys]
    shh <- sh$se
    a_lost <- !is.finite(sp)
    b_lost <- !is.finite(shh)
    both <- !a_lost & !b_lost & shh > 0
    r$se2_mismatch_lost <- sum(xor(a_lost, b_lost), na.rm = TRUE)
    r$se2_rel <- if (any(both)) max(abs(sp[both] / shh[both] - 1)) else NA
  }
  r
}

cols <- c("id", "kind", "k", "status", "err_class", "err_txt", "fit_sec",
          "post_sec", "conv", "fn_fit", "wcls_all", "wtxt", "mcls_all",
          "mtxt", "post_wcls", "post_wtxt", "post_mcls", "post_mtxt",
          "se_explained", "se_deferred", "conv_classes", "se_tier_fit",
          "se_remeasured_fit", "se_tier", "se_lost_reasons", "pdHess", "np",
          "ss3_sec", "ss3_gain", "ss3_gain1", "ss3w_sec", "ss3w_gain",
          "ss0_sec", "ss0_gain", "g_sec",
          "g_raw", "g_opt", "h_sec", "eig_min_rel", "nd", "h_note",
          "se2_mismatch_lost", "se2_rel")
nd <- min(cs$draws, maxd)
rows <- lapply(seq_len(nd) - 1L, function(k) {
  r <- tryCatch(probe(k), error = function(e) {
    list(id = cs$id, kind = cs$kind, k = k, status = "harness",
         err_txt = substr(conditionMessage(e), 1, 200))
  })
  x <- lapply(cols, function(cn) {
    v <- r[[cn]]
    if (is.null(v) || !length(v)) NA else v[1]
  })
  names(x) <- cols
  as.data.frame(x, stringsAsFactors = FALSE)
})
df <- do.call(rbind, rows)
fc_write_tsv(df, file.path(out, paste0(cs$id, ".tsv")))
cat("PROBE DONE", cs$id, nrow(df), "draws\n")
