# Reviewer phase 1b: verbatim copy of dev/dcond-join.R lines 226-355 (natH, run_arm, score_arm) so the review runs the lane's arms unchanged.
natH <- function(gr, p, T, h = 1e-4) {
  n <- ncol(T)
  H <- matrix(NA_real_, n, n)
  for (i in seq_len(n)) {
    s <- h / sqrt(sum(T[, i]^2))
    k <- 0L
    repeat {
      w <- s * T[, i]
      a <- tryCatch(gr(p + w), error = function(e) rep(NA_real_, n))
      b <- tryCatch(gr(p - w), error = function(e) rep(NA_real_, n))
      ci <- drop(crossprod(T, a - b)) / (2 * s)
      if (all(is.finite(ci)) || k >= 4L) break
      s <- s / 10
      k <- k + 1L
    }
    H[, i] <- ci
  }
  (H + t(H)) / 2
}
run_arm <- function(arm, ob, p_s, lo, hi) {
  fn <- fc_safe_fn(ob)
  grn <- function(p) as.numeric(ob$gr(p))
  gr <- fc_safe_gr(ob)
  np <- length(p_s)
  nl <- function(p0, T) {
    a <- p0
    lo_r <- ifelse(is.finite(lo), (lo - a) / diag(T), -Inf)
    hi_r <- ifelse(is.finite(hi), (hi - a) / diag(T), Inf)
    diagT <- all(T[row(T) != col(T)] == 0)
    if (!diagT) {
      lo_r <- rep(-Inf, np)
      hi_r <- rep(Inf, np)
    }
    o <- tryCatch(suppressWarnings(stats::nlminb(
      rep(0, np), function(r) fn(a + drop(T %*% r)),
      function(r) drop(crossprod(T, gr(a + drop(T %*% r)))),
      lower = lo_r, upper = hi_r,
      control = list(iter.max = 1000, eval.max = 1000))),
      error = function(e) NULL)
    if (is.null(o)) return(NULL)
    list(p = a + drop(T %*% o$par), conv = o$convergence)
  }
  I <- diag(1, np)
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch({
    if (arm == "bare") {
      r <- nl(p_s, I)
      T <- I
    } else if (arm == "rule_A") {
      cdi <- vapply(seq_len(np), function(i) {
        e <- numeric(np)
        e[i] <- 1e-4
        v <- (grn(p_s + e)[i] - grn(p_s - e)[i]) / 2e-4
        if (is.finite(v) && v != 0) abs(v) else 1
      }, 0)
      T <- diag(1 / sqrt(cdi), np)
      r <- nl(p_s, T)
    } else {
      # rule_B starts from the bare run's stop; pkg_B and pkg_SE from the
      # 0.88.0 fit's own stop (p_s is that point for them)
      r1 <- if (arm == "rule_B") nl(p_s, I) else list(p = p_s, conv = 0L)
      if (is.null(r1)) stop("first run failed")
      H1 <- natH(grn, r1$p, I)
      if (!all(is.finite(H1))) stop("Hessian at the first stop not finite")
      if (any(is.finite(lo) | is.finite(hi))) {
        dg <- abs(diag(H1))
        dg[!is.finite(dg) | dg == 0] <- 1
        T <- diag(1 / sqrt(dg), np)
      } else {
        es <- eigen(H1, symmetric = TRUE)
        av <- pmax(abs(es$values), max(abs(es$values)) * 1e-12)
        T <- es$vectors %*% diag(1 / sqrt(av), np)
      }
      r <- if (arm == "pkg_SE") r1 else nl(r1$p, T)
    }
    if (is.null(r)) stop("optimizer failed")
    Hr <- natH(grn, r$p, T)
    pv <- if (all(is.finite(Hr))) fc_pinv(Hr) else NULL
    se <- stats::setNames(rep(NA_real_, np), keys)
    if (!is.null(pv)) {
      Vp <- T %*% pv$V %*% t(T)
      se[] <- sqrt(pmax(diag(Vp), 0))
      Np <- T %*% pv$N
      se[fc_lost_of(Np, np)] <- Inf
    }
    list(p = r$p, conv = r$conv, se = se)
  }, error = function(e) list(error = conditionMessage(e)))
  out$sec <- proc.time()[["elapsed"]] - t0
  out
}
score_arm <- function(a) {
  r <- list(status = "fit", warned = FALSE, no_max = isTRUE(row$no_max),
            value_settled = row$value_settled, se_settled = row$se_settled,
            se_scored = row$se_scored, short_floor = row$short_floor)
  if (!is.null(a$error)) {
    r$status <- "error"
    return(fc_classify(r))
  }
  fnu <- fc_safe_fn(fit$obj)
  p_ref <- as.numeric(ro$p_ref)
  gap <- fnu(a$p) - fnu(p_ref)
  if (identical(row$ref_tape, "centered")) {
    cen <- tryCatch(fc_centered(fit), error = function(e) NULL)
    if (!is.null(cen)) {
      fcen <- fc_safe_fn(cen$obj)
      gc <- tryCatch(fcen(cen$to_c(a$p)) - fcen(as.numeric(ro$p_ref_t)),
                     error = function(e) NA_real_)
      if (is.finite(gc)) gap <- gc
    }
  }
  r$gap <- gap
  se_col <- if (!is.null(ref$tab$se_use)) ref$tab$se_use else ref$tab$se_ref
  sr <- stats::setNames(suppressWarnings(as.numeric(se_col)), ref$tab$key)
  kk <- intersect(keys, names(sr)[!is.na(sr)])
  if (length(kk)) {
    sp <- a$se[kk]
    sf <- sr[kk]
    lost <- !is.finite(sp)
    both <- is.finite(sp) & is.finite(sf) & sf > 0
    r$se_rel <- if (any(both)) max(abs(sp[both] / sf[both] - 1)) else NA
    r$se_lost_wrong <- paste(kk[lost & is.finite(sf)], collapse = ";")
    r$se_finite_wrong <- paste(kk[!lost & is.infinite(sf)], collapse = ";")
  } else if (isTRUE(r$se_scored)) {
    r$se_settled <- FALSE
  }
  out <- fc_classify(r)
  attr(out, "gap") <- gap
  attr(out, "se_rel") <- r$se_rel %||% NA
  out
}
