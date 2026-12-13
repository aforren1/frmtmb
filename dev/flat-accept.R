# Lane flat (round R1): cert_flat_check() on the draws of lane dcert's
# candidate tests (its dev/dcert-probe.R, read-only in frmtmb-wt-dcert),
# with the SE check's own Hessian beside it.
#
#   Rscript dev/flat-accept.R <case-id> <max-draws> <out-dir>
# Run from the worktree root. Reads the corpus copy dev/flat-corpus/ and
# writes <out-dir>/<case-id>.tsv, one row per draw.
#
# Per draw: frm() as the case calls it (timed), then
#   own_*  cert_flat_check(fit): its own Hessian (AD, or the Richardson
#          Jacobian of the AD gradient with random effects)
#   se_*   cert_flat_check(fit, hess = H), H the SE check's Hessian:
#          fit_outer_hessian(fit)$H, which returns the one the fit-time SE
#          check built (kept on the objective) or builds it now.
#          se_kept: whether the fit had built it (fit$cache$hessian_fixed,
#          or the AD Hessian kept by obj_he_cached()); sehess_sec the time
#          to get it.
#   own_load_in / own_load_out: on a flat draw, the smallest projection
#          onto the flat eigenvectors among the named parameters and the
#          largest among the others (the `pars` rule's margin).
a <- commandArgs(TRUE)
id <- a[1]
maxd <- as.integer(a[2])
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
out <- normalizePath(a[3], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd(wt)
source("dev/flat-corpus/lib.R")
fc_root <- function() file.path(wt, "dev/flat-corpus")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("frmtmb")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
sec <- function(expr) {
  t0 <- as.numeric(Sys.time())
  v <- tryCatch(expr, error = function(e) e)
  list(v = v, s = as.numeric(Sys.time()) - t0)
}
put <- function(r, pre, x) {
  if (inherits(x, "error")) {
    r[[paste0(pre, "err")]] <- substr(conditionMessage(x), 1, 200)
    return(r)
  }
  r[[paste0(pre, "run")]] <- x$run
  r[[paste0(pre, "ratio")]] <- format(x$ratio, digits = 17)
  r[[paste0(pre, "flat")]] <- x$flat
  r[[paste0(pre, "pars")]] <- paste(x$pars, collapse = ";")
  r[[paste0(pre, "source")]] <- x$source
  r[[paste0(pre, "sec")]] <- x$seconds
  r
}
loads <- function(fit, pars) {
  h <- ns$cert_flat_hessian(fit$obj, fit$opt$par)
  H <- (h$H + t(h$H)) / 2
  s <- 1 / sqrt(diag(H))
  S <- H * outer(s, s)
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)
  rel <- e$values / max(abs(e$values))
  V <- e$vectors[, rel < ns$cert_flat_tol, drop = FALSE]
  ld <- sqrt(rowSums(V^2))
  inn <- ns$cert_flat_names(fit) %in% pars
  c(if (any(inn)) min(ld[inn]) else NA, if (any(!inn)) max(ld[!inn]) else NA,
    ncol(V))
}
probe <- function(k) {
  d <- fc_draw_data(cs, k)
  x <- sec(fc_capture(cs$fit(d)))
  cap <- x$v
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, k = k, fit_sec = x$s,
            wcls = paste(cap$wcls, collapse = ";"),
            mcls = paste(cap$mcls, collapse = ";"))
  if (inherits(fit, "error")) {
    r$status <- "error"
    r$err <- substr(conditionMessage(fit), 1, 200)
    return(r)
  }
  r$status <- "fit"
  r$conv <- fit$opt$convergence
  r$np <- length(fit$opt$par)
  r$nre <- length(fit$obj$env$random)
  r$se_explained <- format(fit$cache$se_explained %||% "")
  hit <- fit$obj$env$.frmtmb_he
  r$se_kept <- !is.null(fit$cache$hessian_fixed) ||
    (!r$nre && !is.null(hit) &&
       identical(hit$p, unname(as.numeric(fit$opt$par))))
  fn0 <- fc_safe_fn(fit$obj)(as.numeric(fit$opt$par))
  own <- sec(ns$cert_flat_check(fit))
  r <- put(r, "own_", own$v)
  r$own_wall <- own$s
  hs <- sec(ns$fit_outer_hessian(fit)$H)
  r$sehess_sec <- hs$s
  se <- if (inherits(hs$v, "error")) hs$v else
    sec(ns$cert_flat_check(fit, hess = hs$v))$v
  r <- put(r, "se_", se)
  # the check must leave the objective where it found it
  r$fn_same <- identical(fn0, fc_safe_fn(fit$obj)(as.numeric(fit$opt$par)))
  # the reading's asymmetry and loads, from the test's own Hessian taken
  # again (cert_flat_read(); punch-list version of R/cert-flat.R)
  hh <- tryCatch(ns$cert_flat_hessian(fit$obj, fit$opt$par),
                 error = function(e) NULL)
  if (!is.null(hh$H) && all(is.finite(hh$H)) &&
        exists("cert_flat_read", envir = ns)) {
    rd <- ns$cert_flat_read(hh$H)
    r$own_asym <- rd$asym
    if (isTRUE(own$v$flat) && length(rd$load)) {
      inn <- ns$cert_flat_names(fit) %in% own$v$pars
      r$own_load_in <- if (any(inn)) min(rd$load[inn]) else NA
      r$own_load_out <- if (any(!inn)) max(rd$load[!inn]) else NA
    }
  } else if (isTRUE(own$v$flat)) {
    l <- tryCatch(loads(fit, own$v$pars), error = function(e) rep(NA, 3))
    r$own_load_in <- l[1]
    r$own_load_out <- l[2]
    r$own_nflat <- l[3]
  }
  r
}
cols <- c("id", "kind", "k", "status", "err", "fit_sec", "wcls", "mcls",
          "conv", "np", "nre", "se_explained", "se_kept",
          "own_run", "own_ratio", "own_flat", "own_pars", "own_source",
          "own_sec", "own_wall", "own_err", "sehess_sec",
          "se_run", "se_ratio", "se_flat", "se_pars", "se_source", "se_sec",
          "se_err", "fn_same", "own_load_in", "own_load_out", "own_nflat",
          "own_asym")
nd <- min(cs$draws, maxd)
rows <- lapply(seq_len(nd) - 1L, function(k) {
  r <- tryCatch(probe(k), error = function(e) {
    list(id = cs$id, kind = cs$kind, k = k, status = "harness",
         err = substr(conditionMessage(e), 1, 200))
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
cat("FLAT ACCEPT DONE", cs$id, nrow(df), "draws\n")
