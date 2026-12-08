# Lane aldglobal2, item 1 prototype: a proved global search over a
# quantile model quantile ~ z (logit link, constant sigma) of
# asym_laplace(). Sourced after dev/aldglobal2-common.R.
#
# Coordinates: a and b are the linear predictor of the quantile at the
# least and the largest z; row i has eta_i = (1 - lam_i) a + lam_i b with
# lam_i in [0, 1]. With sigma and the location profiled the
# log-likelihood is
#   L(a, b) = sum w log p_i (1 - p_i) - W log(S(p) / W) - W,
# S(p) = min_b sum w rho_{p_i}(r_i), concave in the vector p.
# Regions are a base polygon K (vertices) plus a cone of 0, 1 or 2
# generator directions.

# the worktree's R/ald-fixed.R over the installed namespace
qsx <- new.env(parent = ns)
sys.source("R/ald-fixed.R", envir = qsx)

qs_h <- function(e) plogis(e, log.p = TRUE) + plogis(-e, log.p = TRUE)
qs_M2 <- 1 / (6 * sqrt(3))
qs_e2 <- log(2 + sqrt(3))

qs_state <- function(X, y, w, lam, b0) {
  st <- new.env(parent = emptyenv())
  st$X <- X; st$y <- y; st$w <- w; st$W <- sum(w); st$lam <- lam
  st$n <- length(y); st$b0 <- b0; st$h0 <- NULL; st$evals <- 0L
  st
}

# min over b of sum alpha r+ + beta r- (alpha, beta >= 0).
qs_lp <- function(st, alpha, beta) {
  we <- alpha + beta
  m <- max(we)
  if (!(m > 0)) return(list(S = 0, S_lo = 0))
  idx <- which(we > 0)
  if (length(idx) <= ncol(st$X)) return(list(S = 0, S_lo = 0))
  wn <- we[idx] / m
  pe <- alpha[idx] / we[idx]
  qe <- beta[idx] / we[idx]
  hh <- if (length(st$h0)) match(st$h0, idx)
  if (anyNA(hh)) hh <- NULL
  st$evals <- st$evals + 1L
  v <- qsx$ald_vertex_try(st$X[idx, , drop = FALSE], st$y[idx], wn, pe,
                          st$b0, hh, q = qe,
                          mtol = 1e-10 * pmin(pe, qe))
  if (is.null(v)) return(NULL)
  st$h0 <- idx[v$h]
  st$b0 <- v$b
  r <- v$r
  S <- sum(alpha[idx] * pmax(r, 0) + beta[idx] * pmax(-r, 0))
  # the vertex test accepts s up to ald_margin_tol outside its interval;
  # a violation v_j bounds the shortfall by S v_j / min(p_j, q_j)
  ph <- pe[v$h]; qh <- qe[v$h]
  viol <- pmax(0, v$s - ph, -qh - v$s)
  S_lo <- S
  if (any(viol > 0)) {
    fac <- sum(ifelse(viol > 0, viol / pmin(ph, qh), 0))
    S_lo <- if (is.finite(fac)) S * max(0, 1 - fac) else 0
  }
  list(S = max(S, 0), S_lo = max(S_lo, 0), b = v$b, h = idx[v$h])
}

qs_eta <- function(st, a, b) (1 - st$lam) * a + st$lam * b

qs_prof <- function(st, a, b) {
  e <- qs_eta(st, a, b)
  v <- qs_lp(st, st$w * plogis(e), st$w * plogis(-e))
  if (is.null(v) || !(v$S > 0)) return(NULL)
  list(value = sum(st$w * qs_h(e)) - st$W * log(v$S / st$W) - st$W,
       a = a, b = b, S = v$S, bl = v$b)
}

# concave minorant of plogis on [e1, e2], nonnegative there: plogis
# itself where it is concave (e1 >= 0, ex = 1), else the affine
# f0 + d (e - t); returns cbind(t, f0, d, ex)
qs_minor <- function(e1, e2) {
  n <- length(e1)
  t <- (e1 + e2) / 2; f0 <- numeric(n); d <- numeric(n)
  cv <- e2 <= 0
  ex <- !cv & e1 >= 0
  mx <- !cv & !ex
  if (any(cv)) {
    tt <- pmin(t[cv], e1[cv] + 1)
    t[cv] <- tt
    f0[cv] <- plogis(tt)
    d[cv] <- plogis(tt) * plogis(-tt)
  }
  if (any(mx)) {
    l <- e1[mx]; u <- e2[mx]
    g <- function(e) { f <- plogis(e); f * plogis(-e) * abs(1 - 2 * f) }
    M2 <- ifelse((l <= qs_e2 & u >= qs_e2) | (l <= -qs_e2 & u >= -qs_e2),
                 qs_M2, pmax(g(l), g(u)))
    m <- t[mx]; h <- (u - l) / 2
    fm <- plogis(m); dm <- fm * plogis(-m)
    f00 <- fm - M2 * h^2 / 2
    ok <- f00 + dm * (l - m) >= 0
    f0[mx] <- ifelse(ok, f00, 0)
    d[mx] <- ifelse(ok, dm, 0)
  }
  cbind(t, f0, d, ex)
}

qs_minor_at <- function(mn, e) {
  ifelse(mn[, 4] > 0, plogis(e), mn[, 2] + mn[, 3] * (e - mn[, 1]))
}

qs_rows <- function(st, V) {
  E <- outer(1 - st$lam, V[, 1]) + outer(st$lam, V[, 2])
  lo <- E[, 1]; hi <- E[, 1]
  for (k in seq_len(ncol(E))[-1L]) {
    lo <- pmin(lo, E[, k]); hi <- pmax(hi, E[, k])
  }
  list(E = E, lo = lo, hi = hi)
}

# bound on a finite polygon V (vertices): the first-order interval bound
# (1 LP), and when that does not reach `cut`, the second-order sandwich
# (one LP per vertex), which stops at the first vertex above `cut`
qs_box_ub <- function(st, V, cut = -Inf, full = FALSE) {
  R <- qs_rows(st, V)
  w <- st$w; W <- st$W
  # the log term is concave: below its tangent plane at the centre, read
  # at the vertices, and below the sum of each row's own maximum
  cen <- colMeans(V)
  ec <- qs_eta(st, cen[1], cen[2])
  G0 <- sum(w * qs_h(ec))
  hp <- w * (1 - 2 * plogis(ec))
  ga <- sum(hp * (1 - st$lam)); gb <- sum(hp * st$lam)
  gt <- G0 + ga * (V[, 1] - cen[1]) + gb * (V[, 2] - cen[2])
  gpart <- min(sum(w * qs_h(pmin(pmax(0, R$lo), R$hi))), max(gt))
  v1 <- qs_lp(st, w * plogis(R$lo), w * plogis(-R$hi))
  if (is.null(v1)) return(NA_real_)
  u1 <- if (v1$S_lo > 0) gpart - W * log(v1$S_lo / W) - W else Inf
  if ((!full && u1 <= cut) || max(R$hi - R$lo) > 6) return(u1)
  mn <- qs_minor(R$lo, R$hi)
  mj <- qs_minor(-R$hi, -R$lo)
  u2 <- -Inf
  for (k in seq_len(nrow(V))) {
    e <- R$E[, k]
    al <- w * qs_minor_at(mn, e)
    be <- w * qs_minor_at(mj, -e)
    if (any(al < 0) || any(be < 0)) return(if (full) c(u1, -1) else u1)
    v <- qs_lp(st, al, be)
    if (is.null(v) || !(v$S_lo > 0)) return(if (full) c(u1, Inf) else u1)
    u2 <- max(u2, gt[k] - W * log(v$S_lo / W) - W)
    if (!full && u2 > cut) return(u1)
  }
  if (full) c(u1, u2) else min(u1, u2)
}

# bound on K + cone(G)
qs_cone_ub <- function(st, V, G) {
  R <- qs_rows(st, V)
  w <- st$w; W <- st$W; lam <- st$lam
  D <- vapply(G, function(g) (1 - lam) * g[1] + lam * g[2], numeric(st$n))
  D <- matrix(D, st$n)
  neg <- rowSums(D > 0) == 0
  pos <- rowSums(D < 0) == 0
  etaf <- neg & R$hi <= 0
  netf <- pos & !etaf & R$lo >= 0
  rlo <- ifelse(rowSums(D < 0) > 0, -Inf, R$lo)
  rhi <- ifelse(rowSums(D > 0) > 0, Inf, R$hi)
  cc <- qs_h(pmin(pmax(0, rlo), rhi))
  cc[etaf] <- R$hi[etaf]
  cc[netf] <- -R$lo[netf]
  sl <- D * 0
  sl[etaf, ] <- D[etaf, ]
  sl[netf, ] <- -D[netf, ]
  th <- -colSums(w * sl) / W
  if (any(th < -1e-12)) return(Inf)
  dm <- pmax(-D, 0); dp <- pmax(D, 0)
  kp <- rowSums(sweep(dm, 2, th + 1e-12 * (1 + abs(th)), ">")) == 0
  km <- rowSums(sweep(dp, 2, th + 1e-12 * (1 + abs(th)), ">")) == 0
  v <- qs_lp(st, w * plogis(R$lo) * kp, w * plogis(-R$hi) * km)
  if (is.null(v)) return(NA_real_)
  if (!(v$S_lo > 0)) return(Inf)
  sum(w * cc) - W * log(v$S_lo / W) - W
}

qs_chull <- function(P) {
  P <- unique(round(P, 14))
  if (nrow(P) <= 2) return(P)
  P[grDevices::chull(P), , drop = FALSE]
}

# the search; returns best point, proved flag, evals, regions processed
qs_search <- function(st, a0, b0, tol = 2e-5, A = 8, cap = 30000L, polish = TRUE,
                      verbose = FALSE) {
  best <- qs_prof(st, a0, b0)
  if (is.null(best)) return(list(proved = FALSE, why = "start"))
  regs <- list()
  add <- function(V, G, kind, depth = 0L, warm = NULL) {
    if (!is.null(warm)) { st$b0 <- warm$b; st$h0 <- warm$h }
    ub <- if (length(G)) qs_cone_ub(st, V, G) else
      qs_box_ub(st, V, best$value + tol)
    if (is.na(ub)) { st$lpfail <- (st$lpfail %||% 0L) + 1L; ub <- Inf }
    # a box that stays open is read at its centre, for the incumbent
    if (!length(G) && ub > best$value + tol) {
      cen <- colMeans(V)
      pv <- qs_prof(st, cen[1], cen[2])
      if (!is.null(pv) && pv$value > best$value) best <<- pv
    }
    wm <- list(b = st$b0, h = st$h0)
    regs[[length(regs) + 1L]] <<- list(V = V, G = G, kind = kind, ub = ub,
                                       depth = depth, warm = wm)
  }
  box <- function(a1, a2, b1, b2) {
    matrix(c(a1, a1, a2, a2, b1, b2, b2, b1), 4)
  }
  seg <- function(p, q) rbind(p, q)
  Dm <- 2 * A
  add(box(-A, A, -A, A), list(), "box")
  add(seg(c(-A, -A), c(-A, A)), list(c(-1, 0)), "strip")
  add(seg(c(A, -A), c(A, A)), list(c(1, 0)), "strip")
  add(seg(c(-A, -A), c(A, -A)), list(c(0, -1)), "strip")
  add(seg(c(-A, A), c(A, A)), list(c(0, 1)), "strip")
  add(seg(c(-A - Dm, -A), c(-A, -A)), list(c(-1, -1)), "strip")
  add(seg(c(-A, -A - Dm), c(-A, -A)), list(c(-1, -1)), "strip")
  add(rbind(c(-A - Dm, -A)), list(c(-1, -1), c(-1, 0)), "tail")
  add(rbind(c(-A, -A - Dm)), list(c(-1, -1), c(0, -1)), "tail")
  add(seg(c(A, A), c(A + Dm, A)), list(c(1, 1)), "strip")
  add(seg(c(A, A), c(A, A + Dm)), list(c(1, 1)), "strip")
  add(rbind(c(A + Dm, A)), list(c(1, 1), c(1, 0)), "tail")
  add(rbind(c(A, A + Dm)), list(c(1, 1), c(0, 1)), "tail")
  add(rbind(c(-A, A)), list(c(-1, 0), c(0, 1)), "sector")
  add(rbind(c(A, -A)), list(c(1, 0), c(0, -1)), "sector")
  nproc <- 0L
  lastpol <- -Inf
  repeat {
    ubs <- vapply(regs, `[[`, 0, "ub")
    open <- which(ubs > best$value + tol)
    if (!length(open)) break
    if (st$evals > cap) {
      return(list(proved = FALSE, why = "cap", best = best, evals = st$evals,
                  nproc = nproc, open = regs[open]))
    }
    # a box centre that raised the incumbent is polished to its local
    # maximum, so that the boxes around it close at the bound's own gap
    if (polish && !isTRUE(best$polished) && best$value > lastpol + tol) {
      ev0p <- st$evals
      fv <- function(x) {
        pv <- qs_prof(st, x[1], x[2])
        if (is.null(pv)) -1e300 else pv$value
      }
      o <- optim(c(best$a, best$b), fv, method = "Nelder-Mead",
                 control = list(fnscale = -1, reltol = 1e-13, maxit = 300))
      pv <- qs_prof(st, o$par[1], o$par[2])
      if (!is.null(pv) && pv$value > best$value) best <- pv
      best$polished <- TRUE
      lastpol <- best$value
      st$lpkind[["polish"]] <- (st$lpkind[["polish"]] %||% 0L) +
        (st$evals - ev0p)
      next
    }
    j <- open[which.max(ubs[open])]
    rg <- regs[[j]]
    regs <- regs[-j]
    nproc <- nproc + 1L
    st$bykind[[rg$kind]] <- (st$bykind[[rg$kind]] %||% 0L) + 1L
    ev0 <- st$evals
    V <- rg$V; G <- rg$G; dp <- rg$depth + 1L
    if (verbose && nproc %% 200 == 0) {
      cat(sprintf("  proc %d evals %d best %.6f open %d top %.4f %s\n", nproc,
                  st$evals, best$value, length(open), rg$ub, rg$kind))
    }
    if (rg$kind %in% c("box", "fbox")) {
      wa <- diff(range(V[, 1])); wb <- diff(range(V[, 2]))
      a1 <- min(V[, 1]); a2 <- max(V[, 1]); b1 <- min(V[, 2]); b2 <- max(V[, 2])
      if (wa >= wb) {
        am <- (a1 + a2) / 2
        add(box(a1, am, b1, b2), G, rg$kind, dp, rg$warm)
        add(box(am, a2, b1, b2), G, rg$kind, dp, rg$warm)
      } else {
        bm <- (b1 + b2) / 2
        add(box(a1, a2, b1, bm), G, rg$kind, dp, rg$warm)
        add(box(a1, a2, bm, b2), G, rg$kind, dp, rg$warm)
      }
    } else if (rg$kind == "strip") {
      g <- G[[1]]
      R <- qs_rows(st, V)
      # a diagonal strip has a finite limit along it: only its base splits
      dgl <- abs(abs(g[1]) - abs(g[2])) < 1e-12
      if (nrow(V) == 2 && (dgl || dp %% 2 == 1) && max(R$hi - R$lo) > 1e-6) {
        mid <- colMeans(V)
        add(seg(V[1, ], mid), G, "strip", dp, rg$warm)
        add(seg(mid, V[2, ]), G, "strip", dp, rg$warm)
      } else {
        T <- max(2, max(abs(V)))
        Vf <- sweep(V, 2, T * g, "+")
        P <- rbind(V, Vf)
        add(box(min(P[, 1]), max(P[, 1]), min(P[, 2]), max(P[, 2])), list(),
            "fbox", dp)
        add(Vf, G, "strip", dp, rg$warm)
      }
    } else if (rg$kind == "tail") {
      gs <- G[[1]]; go <- G[[2]]
      P0 <- V[1, ]
      T <- max(2, max(abs(V)))
      P1 <- P0 + T * go
      add(seg(P0, P1), list(gs), "strip", dp, rg$warm)
      add(rbind(P1), G, "tail", dp, rg$warm)
    } else if (rg$kind == "sector") {
      g1 <- G[[1]]; g2 <- G[[2]]
      ang <- acos(max(-1, min(1, sum(g1 * g2) / sqrt(sum(g1^2) * sum(g2^2)))))
      if (dp %% 2 == 1 && ang > 1e-3) {
        gm <- g1 / sqrt(sum(g1^2)) + g2 / sqrt(sum(g2^2))
        gm <- gm / sqrt(sum(gm^2))
        add(V, list(g1, gm), "sector", dp, rg$warm)
        add(V, list(gm, g2), "sector", dp, rg$warm)
      } else {
        T <- max(2, max(abs(V)))
        P <- rbind(V, sweep(V, 2, T * g1, "+"), sweep(V, 2, T * g2, "+"))
        add(box(min(P[, 1]), max(P[, 1]), min(P[, 2]), max(P[, 2])), list(),
            "fbox", dp)
        Vf <- qs_chull(rbind(sweep(V, 2, T * g1, "+"),
                             sweep(V, 2, T * g2, "+")))
        add(Vf, G, "sector", dp, rg$warm)
      }
    }
    st$lpkind[[rg$kind]] <- (st$lpkind[[rg$kind]] %||% 0L) + (st$evals - ev0)
  }
  list(proved = TRUE, best = best, evals = st$evals, nproc = nproc,
       bykind = st$bykind, lpkind = st$lpkind)
}
