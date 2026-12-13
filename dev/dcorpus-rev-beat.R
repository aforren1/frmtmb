# Reviewer (d089 dcorpus): try to beat each named reference maximum.
#   Rscript dev/dcorpus-rev-beat.R <ids,comma> <out.tsv> [nmax] [tcap_sec]
# Run from the worktree root. Per case: re-evaluates the reference point on
# the reference's tape; then up to nmax starts (half in p_ref +- 6, half in
# the tape start +- 6, Latin hypercube, seed 99) run by nlminb at default
# tolerances, 60 of them also by optim BFGS, the best 5 Newton-polished
# (fc_polish); reports the best value against the reference. SEs at the
# reference point from two Hessians the lane does not use: optimHess
# (gradient differences, ndeps 1e-4) and numDeriv::hessian with d = 1e-3,
# inverted on the parameters the reference keeps finite (conditional) and
# by a plain eigen pseudo-inverse of the full matrix (marginal).
a <- commandArgs(TRUE)
ids <- strsplit(a[1], ",", fixed = TRUE)[[1]]
outf <- a[2]
nmax <- if (length(a) >= 3) as.integer(a[3]) else 500L
tcap <- if (length(a) >= 4) as.numeric(a[4]) else 240
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
refdir <- file.path(fc_root(), "data", "refs")
q <- function(expr) suppressMessages(suppressWarnings(expr))

pinv_se <- function(H) {
  e <- eigen((H + t(H)) / 2, symmetric = TRUE)
  ok <- e$values > 1e-12 * max(abs(e$values))
  V <- e$vectors[, ok, drop = FALSE] %*% (t(e$vectors[, ok, drop = FALSE]) /
                                           e$values[ok])
  list(V = V, minrel = min(e$values) / max(abs(e$values)))
}

one <- function(id) {
  t0 <- proc.time()[["elapsed"]]
  cs <- fc_load_case(file.path(fc_root(), "cases", paste0(id, ".R")))
  for (p in cs$packages) q(library(p, character.only = TRUE))
  meta <- fc_read_tsv(file.path(refdir, paste0(id, ".meta.tsv")))
  tab <- fc_read_tsv(file.path(refdir, paste0(id, ".tsv")))
  d0 <- cs$data(cs$seed)
  fit <- tryCatch(q(cs$fit(d0)), error = function(e) e)
  dry <- tryCatch(q(cs$fit(d0, dry_run = "objective")), error = function(e) e)
  refused <- inherits(fit, "error")
  if (refused) fit <- dry
  ro <- tab[tab$outer %in% c(TRUE, "TRUE"), ]
  keys <- ro$key
  np <- length(keys)
  cen <- NULL
  obj <- fit$obj
  if (identical(meta$tape, "centered")) {
    cen <- fc_centered(fit)
    obj <- cen$obj
  }
  fn <- fc_safe_fn(obj)
  gr <- fc_safe_gr(obj)
  pr <- as.numeric(ro$p_ref_t)
  f_ref <- fn(pr)
  recheck <- f_ref - (as.numeric(meta$fn_ref) - as.numeric(meta$const_c))
  ps <- if (!inherits(dry, "error")) as.numeric(dry$obj$par) else pr
  if (!is.null(cen)) ps <- tryCatch(cen$to_c(ps), error = function(e) pr)
  bd <- if (is.null(cen) && !refused) fc_bounds(fit, np) else
    list(lower = rep(-Inf, np), upper = rep(Inf, np))
  # time one polish to size the run
  tt <- proc.time()[["elapsed"]]
  invisible(fc_polish(obj, pr + 0.05, newton = FALSE, bd$lower, bd$upper))
  t1 <- max(proc.time()[["elapsed"]] - tt, 0.01)
  n <- max(20L, min(nmax, floor(tcap / t1)))
  set.seed(99)
  bx1 <- cbind(lo = pr - 6, hi = pr + 6)
  bx2 <- cbind(lo = ps - 6, hi = ps + 6)
  S <- rbind(fc_lhs(ceiling(n / 2), bx1), fc_lhs(floor(n / 2), bx2))
  S <- t(apply(S, 1, function(r) pmin(pmax(r, bd$lower), bd$upper)))
  vals <- numeric(nrow(S))
  pars <- vector("list", nrow(S))
  for (i in seq_len(nrow(S))) {
    op <- tryCatch(q(nlminb(S[i, ], fn, gr, lower = bd$lower,
                            upper = bd$upper,
                            control = list(iter.max = 1000, eval.max = 2000))),
                   error = function(e) NULL)
    if (is.null(op)) { vals[i] <- Inf; next }
    vals[i] <- fn(op$par)
    pars[[i]] <- op$par
  }
  nb <- min(60L, max(10L, floor(nrow(S) / 4)))
  bvals <- numeric(nb)
  bpars <- vector("list", nb)
  unb <- all(!is.finite(bd$lower)) && all(!is.finite(bd$upper))
  for (i in seq_len(nb)) {
    op <- tryCatch(q(if (unb) optim(S[i, ], fn, gr, method = "BFGS",
                                    control = list(maxit = 2000,
                                                   reltol = 1e-14)) else
      optim(S[i, ], fn, gr, method = "L-BFGS-B", lower = bd$lower,
            upper = bd$upper, control = list(maxit = 2000, factr = 1e2))),
      error = function(e) NULL)
    if (is.null(op)) { bvals[i] <- Inf; next }
    bvals[i] <- fn(op$par)
    bpars[[i]] <- op$par
  }
  allv <- c(vals, bvals)
  allp <- c(pars, bpars)
  top <- head(order(allv), 5)
  for (i in top) {
    if (is.null(allp[[i]])) next
    pp <- q(fc_polish(obj, allp[[i]], newton = TRUE, bd$lower, bd$upper))
    if (pp$value < allv[i]) { allv[i] <- pp$value; allp[[i]] <- pp$par }
  }
  ib <- which.min(allv)
  best <- allv[ib]
  delta <- best - f_ref
  lo <- min(best, f_ref)
  reach <- sum(vals <= lo + 1e-3)
  breach <- sum(bvals <= lo + 1e-3)
  # SEs at the reference point by two other Hessians
  se_use <- stats::setNames(suppressWarnings(as.numeric(ro$se_use)), keys)
  fin <- is.finite(se_use) & se_use > 0
  H1 <- tryCatch(q(stats::optimHess(pr, fn, gr,
                                    control = list(ndeps = rep(1e-4, np)))),
                 error = function(e) NULL)
  H2 <- tryCatch(q(numDeriv::hessian(fn, pr, method.args = list(d = 1e-3,
                                                                  r = 6))),
                 error = function(e) NULL)
  J <- if (!is.null(cen)) numDeriv::jacobian(cen$to_u, pr) else diag(np)
  se_of <- function(H, cond) {
    if (is.null(H) || any(!is.finite(H))) return(rep(NA_real_, np))
    H <- (H + t(H)) / 2
    if (cond) {
      # conditional: invert on the reference's finite set only (on the
      # centered tape every centered parameter is used)
      if (!is.null(cen)) {
        V <- tryCatch(solve(H), error = function(e) NULL)
        if (is.null(V)) return(rep(NA_real_, np))
        return(sqrt(pmax(diag(J %*% V %*% t(J)), 0)))
      }
      s <- rep(NA_real_, np)
      if (!any(fin)) return(s)
      V <- tryCatch(solve(H[fin, fin, drop = FALSE]), error = function(e) NULL)
      if (is.null(V)) return(s)
      s[fin] <- sqrt(pmax(diag(V), 0))
      return(s)
    }
    sc <- 1 / sqrt(abs(diag(H)))
    sc[!is.finite(sc)] <- 1
    pv <- pinv_se(H * outer(sc, sc))
    V <- pv$V * outer(sc, sc)
    sqrt(pmax(diag(J %*% V %*% t(J)), 0))
  }
  rel <- function(s) {
    k <- fin & is.finite(s) & s > 0
    if (!any(k)) return(c(NA, NA))
    r <- abs(s[k] / se_use[k] - 1)
    c(max(r), keys[k][which.max(r)])
  }
  r1c <- rel(se_of(H1, TRUE)); r1m <- rel(se_of(H1, FALSE))
  r2c <- rel(se_of(H2, TRUE)); r2m <- rel(se_of(H2, FALSE))
  bp <- if (delta < -1e-4) paste(sprintf("%.6g", allp[[ib]]), collapse = ",")
    else ""
  el <- proc.time()[["elapsed"]] - t0
  row <- data.frame(id = id, kind = cs$kind, tape = meta$tape,
                    f_ref = sprintf("%.12g", f_ref),
                    recheck = sprintf("%.3g", recheck),
                    n_nlminb = nrow(S), n_bfgs = nb,
                    best = sprintf("%.12g", best),
                    delta = sprintf("%.3g", delta),
                    reach_nlminb = reach, reach_bfgs = breach,
                    n_fin_se = sum(fin),
                    se_optimHess_cond = r1c[1], se_optimHess_marg = r1m[1],
                    se_numDeriv_cond = r2c[1], se_numDeriv_marg = r2m[1],
                    worst_key = r2c[2], best_par = bp,
                    seconds = round(el, 1))
  cat(sprintf("%-28s f_ref %.10g recheck %s | %d+%d starts best %.10g delta %s reach %d/%d | SE rel oH c/m %s/%s nD c/m %s/%s | %.0f s\n",
              id, f_ref, row$recheck, nrow(S), nb, best, row$delta, reach,
              breach, r1c[1], r1m[1], r2c[1], r2m[1], el))
  if (nzchar(bp)) cat("   BEATEN at", bp, "\n")
  row
}

rows <- list()
for (id in ids) {
  r <- tryCatch(one(id), error = function(e) {
    cat(sprintf("%-28s ERROR %s\n", id, conditionMessage(e)))
    NULL
  })
  if (!is.null(r)) {
    rows[[id]] <- r
    fc_write_tsv(do.call(rbind, rows), outf)
  }
}
cat("BEAT DONE", length(rows), "of", length(ids), "\n")
