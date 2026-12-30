# Shared code of the fit corpus: loading cases, running a fit with its
# conditions caught, the standard errors on both sides, the reference
# routes and the classification. run.R, reference.R and summarize.R
# source this file; every threshold is defined once, here, and explained
# in README.md.

fc_root <- function() {
  # run from the worktree root (every script says so in its header)
  if (!dir.exists("dev/fitcorpus")) stop("run from the worktree root")
  "dev/fitcorpus"
}

fc_user_lib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"

fc_setup <- function(lib) {
  # a lane's library before the base build: "<lane lib>;<base lib>"
  .libPaths(c(strsplit(lib, ";", fixed = TRUE)[[1]], fc_user_lib))
  suppressPackageStartupMessages(library(frmtmb))
  cat("frmtmb", as.character(utils::packageVersion("frmtmb")),
      "at", find.package("frmtmb"), "\n")
  # the RTMB build moves corpus draws (the 0.89.0 release), so every log
  # names it
  cat("RTMB", as.character(utils::packageVersion("RTMB")), "at",
      find.package("RTMB"), " TMB", as.character(utils::packageVersion("TMB")),
      " brms", tryCatch(as.character(utils::packageVersion("brms")),
                        error = function(e) "absent"), "\n")
  cat("R", R.version.string, " pid", Sys.getpid(), "\n")
  invisible(NULL)
}

# ---------------------------------------------------------------- thresholds
# Classification thresholds. README.md "Thresholds" gives each one's why.
fc_thr <- list(
  # objective gap (log-likelihood units, penalized where a prior is on)
  # above which a fit has stopped short of the reference maximum
  gap_short = 1e-3,
  # a draw below its reference by more than this is not scored as
  # correct: either the reference is not the maximum, or the fit stopped
  # where its tape reads far from the likelihood (README "References",
  # the admissible box). Its outcome is REF-BEATEN.
  ref_beaten = 1e-4,
  # largest relative error of a finite standard error against the
  # reference above which the standard errors are wrong
  se_rel = 0.05,
  # the two reference routes must agree within this in value: a tenth of
  # gap_short at every objective size (no relative term, which exceeded
  # gap_short above |f| = 9e4)
  ref_value_abs = 1e-4,
  ref_value_rel = 0,
  # ... and within this, relative, in each finite standard error
  ref_se_rel = 1e-2,
  # a start "reached" the best value when its end is within this
  reach = 1e-3,
  # a route difference up to this leaves a coarse value: only gaps above
  # 10 times the difference are scored (short_floor)
  ref_value_coarse = 1e-2,
  # a reference Hessian direction is not identified when its eigenvalue
  # is below this fraction of the largest
  null_eig = 1e-9,
  # a parameter loads on such a direction above this
  null_load = 0.1,
  # the boundary test (boundary.R): a variance-component parameter at
  # least boundary_min units from 0 on the optimizer scale, whose move by
  # a further boundary_shift units toward its limit changes the objective
  # by at most `reach`, is at its limit: its reference SE is infinite
  boundary_min = 5,
  boundary_shift = 5,
  # warning classes that state a policy of the package for every fit of a
  # family, not a verdict on the fit; counted apart (column policy_wcls)
  # and not as "warned": frmtmb_ald_no_se is said on every asym_laplace()
  # fit, which reports no Hessian SEs by design
  policy_classes = c("frmtmb_ald_no_se")
)

# ------------------------------------------------------------------- cases
fc_case_files <- function() {
  sort(list.files(file.path(fc_root(), "cases"), "[.]R$", full.names = TRUE))
}

fc_load_case <- function(path) {
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  cs <- env$case
  stopifnot(is.list(cs), identical(cs$id,
            sub("[.]R$", "", basename(path))))
  if (is.null(cs$draws)) cs$draws <- 20L
  if (is.null(cs$ulp)) cs$ulp <- fc_ulp_response
  if (is.null(cs$ref)) cs$ref <- list()
  cs
}

fc_load_cases <- function(subset = "all") {
  files <- fc_case_files()
  ids_all <- sub("[.]R$", "", basename(files))
  # a named subset parses only its own files, so a case being written
  # elsewhere cannot break the run
  pick <- if (identical(subset, "quick")) {
    intersect(fc_read_tsv(file.path(fc_root(), "data", "quick.tsv"))$id,
              ids_all)
  } else if (subset %in% c("all", "DEFECT", "CONTROL", "NOREPRO")) {
    if (subset == "all") ids_all else
      ids_all[startsWith(ids_all, c(DEFECT = "d-", CONTROL = "c-",
                                    NOREPRO = "n-")[[subset]])]
  } else {
    ids <- strsplit(subset, ",", fixed = TRUE)[[1]]
    miss <- setdiff(ids, ids_all)
    if (length(miss)) stop("no case: ", paste(miss, collapse = ", "))
    ids
  }
  cs <- lapply(file.path(fc_root(), "cases", paste0(pick, ".R")),
               fc_load_case)
  names(cs) <- pick
  if (subset %in% c("DEFECT", "CONTROL", "NOREPRO")) {
    stopifnot(all(vapply(cs, function(x) identical(x$kind, subset), NA)))
  }
  cs
}

# The default ulp rule: the response times (1 + 2e-15 k). A case whose
# response is a count or a category names a covariate instead.
fc_ulp_response <- function(d, k, col = "y") {
  if (k == 0) return(d)
  d[[col]] <- d[[col]] * (1 + 2e-15 * k)
  d
}
fc_ulp_col <- function(col) {
  force(col)
  function(d, k) {
    if (k == 0) return(d)
    d[[col]] <- d[[col]] * (1 + 2e-15 * k)
    d
  }
}

fc_draw_data <- function(cs, k) {
  d0 <- cs$data(cs$seed)
  cs$ulp(d0, k)
}

# ------------------------------------------------------------ io helpers
fc_read_tsv <- function(path) {
  utils::read.delim(path, sep = "\t", quote = "", stringsAsFactors = FALSE,
                    na.strings = "NA", comment.char = "")
}
fc_write_tsv <- function(x, path) {
  # strings go out with tabs and newlines replaced, so quote = FALSE is safe
  for (j in seq_along(x)) {
    if (is.character(x[[j]])) x[[j]] <- gsub("[\t\r\n]+", " ", x[[j]])
  }
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     na = "NA")
}
fc_num <- function(x) format(x, digits = 17)

# ------------------------------------------------------------ conditions
# Runs expr; returns the value or the error, and every warning and
# message raised, by class, without letting one reach the console.
fc_capture <- function(expr) {
  wcls <- character(0); wmsg <- character(0)
  mcls <- character(0); mmsg <- character(0)
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wcls <<- c(wcls, fc_cond_class(w))
      wmsg <<- c(wmsg, substr(conditionMessage(w), 1, 160))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      mcls <<- c(mcls, fc_cond_class(m))
      mmsg <<- c(mmsg, substr(conditionMessage(m), 1, 160))
      invokeRestart("muffleMessage")
    })
  list(value = val, wcls = wcls, wmsg = wmsg, mcls = mcls, mmsg = mmsg)
}

# the most specific class: a frmtmb_* class where there is one, else the
# first class
fc_cond_class <- function(cnd) {
  cl <- class(cnd)
  own <- grep("^frmtmb", cl, value = TRUE)
  own <- setdiff(own, c("frmtmb_warning", "frmtmb_message", "frmtmb_error"))
  if (length(own)) own[1] else if (inherits(cnd, "frmtmb_warning") ||
    inherits(cnd, "frmtmb_message") || inherits(cnd, "frmtmb_error")) {
    grep("^frmtmb", cl, value = TRUE)[1]
  } else cl[1]
}

# ------------------------------------------------------------ parameters
fc_ns <- function() asNamespace("frmtmb")

# Keys of the outer parameters, "comp:name", in obj$par order.
fc_outer_keys <- function(fit) {
  om <- fc_ns()$outer_par_map(fit)
  make.unique(paste0(om$comp, ":", om$names))
}

# The standard errors the fit reports for its outer parameters, and for
# the coefficients of a REML or profile fit, keyed as fc_outer_keys().
fc_pkg_se <- function(fit) {
  ns <- fc_ns()
  om <- ns$outer_par_map(fit)
  keys <- fc_outer_keys(fit)
  pe <- ns$par_est_se(fit)
  out <- stats::setNames(rep(NA_real_, length(keys)), keys)
  for (cp in unique(om$comp)) {
    i <- which(om$comp == cp)
    v <- pe$se[[cp]]
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    if (length(v) == length(i)) out[i] <- as.numeric(v)
  }
  inner_beta <- fit$REML || isTRUE(fit$control$profile)
  if (inner_beta && length(pe$se$beta)) {
    nb <- names(fit$estimates$beta)
    if (is.null(nb)) nb <- paste0("beta_", seq_along(pe$se$beta))
    bb <- stats::setNames(as.numeric(pe$se$beta),
                          make.unique(paste0("beta:", nb)))
    out <- c(out, bb)
  }
  out
}

# The coefficients' keys and positions in the random vector for a fit
# whose beta is inner (REML, profile).
fc_inner_beta <- function(fit) {
  if (!(fit$REML || isTRUE(fit$control$profile))) return(NULL)
  rn <- names(fit$obj$env$par)[fit$obj$env$random]
  pos <- which(rn == "beta")
  if (!length(pos)) return(NULL)
  nb <- names(fit$estimates$beta)
  if (is.null(nb) || length(nb) != length(pos)) {
    nb <- paste0("beta_", seq_along(pos))
  }
  list(pos = pos, keys = make.unique(paste0("beta:", nb)))
}

# ------------------------------------------------------------- Hessians
# The outer Hessian at p: the AD Hessian where the tape has no random
# effects, else the Richardson Jacobian of the AD gradient (exact
# gradient, differenced once). Symmetrized.
fc_hess_ad <- function(obj, p) {
  H <- NULL
  if (!length(obj$env$random) && is.function(obj$he)) {
    H <- tryCatch(obj$he(p), error = function(e) NULL)
  }
  if (is.null(H)) {
    H <- numDeriv::jacobian(function(q) as.numeric(obj$gr(q)), p,
                            method = "Richardson")
  }
  H <- (H + t(H)) / 2
  dimnames(H) <- NULL
  H
}

# The second route: Richardson on the objective's values alone.
fc_hess_fn <- function(obj, p) {
  H <- numDeriv::hessian(function(q) as.numeric(obj$fn(q)), p)
  (H + t(H)) / 2
}

# Standard errors from an outer Hessian, with the directions it does not
# identify. The Hessian is first scaled to unit diagonal (D^-1/2 H D^-1/2),
# so that a direction is called unidentified for its curvature and not
# for its units: a coefficient of a column in the millions has a tiny
# diagonal and is identified. A parameter whose diagonal is at most 1e-10
# of the largest in absolute value (an sd run to 0, a correlation run to
# its limit) is flat and unidentified. On the scaled matrix a parameter
# that loads (above null_load) on an eigenvector whose eigenvalue is
# below null_eig (or negative) has an infinite standard error. The
# others take the diagonal of the pseudo-inverse over the identified
# eigenvectors: the marginal variance of an identified combination, not
# its variance with the unidentified parameters held, which would be too
# small where a lost parameter shares its direction.
# `bound`: parameters held by an active bound, which take NA.
# fc_pinv() returns the pseudo-inverse V (n x n, 0 on flat and bound
# rows), the unidentified directions N (columns, unscaled coordinates)
# and the smallest scaled eigenvalue ratio.
fc_pinv <- function(H, null_eig = fc_thr$null_eig,
                    bound = rep(FALSE, nrow(H))) {
  n <- nrow(H)
  V <- matrix(0, n, n)
  N <- matrix(0, n, 0)
  free <- which(!bound)
  dg <- diag(H)[free]
  big <- max(abs(dg), 0)
  flat <- free[!(dg > 1e-10 * big)]
  act <- setdiff(free, flat)
  for (j in flat) N <- cbind(N, replace(numeric(n), j, 1))
  min_rel <- NA_real_
  if (length(act)) {
    s <- 1 / sqrt(diag(H)[act])
    Hs <- H[act, act, drop = FALSE] * outer(s, s)
    ev <- eigen(Hs, symmetric = TRUE)
    rel <- ev$values / max(abs(ev$values))
    min_rel <- min(rel)
    good <- which(rel >= null_eig)
    bad <- which(rel < null_eig)
    if (length(good)) {
      U <- ev$vectors[, good, drop = FALSE] * s
      V[act, act] <- U %*% (t(U) / ev$values[good])
    }
    if (length(bad)) {
      Nb <- matrix(0, n, length(bad))
      Nb[act, ] <- ev$vectors[, bad, drop = FALSE] * s
      N <- cbind(N, Nb)
    }
  }
  list(V = V, N = N, min_rel = min_rel)
}

# The parameters an unidentified direction moves: loading above null_load
# of the direction's norm.
fc_lost_of <- function(N, n) {
  if (!ncol(N)) return(rep(FALSE, n))
  Nn <- sweep(N, 2, pmax(sqrt(colSums(N^2)), .Machine$double.xmin), `/`)
  apply(abs(Nn), 1, max) > fc_thr$null_load
}

fc_se_from_H <- function(H, keys, null_eig = fc_thr$null_eig,
                         bound = rep(FALSE, nrow(H))) {
  n <- nrow(H)
  se <- stats::setNames(rep(NA_real_, n), keys)
  if (!n || any(!is.finite(H))) {
    return(list(se = se, lost = stats::setNames(rep(NA, n), keys),
                min_eig_rel = NA_real_))
  }
  pv <- fc_pinv(H, null_eig, bound)
  se[] <- sqrt(pmax(diag(pv$V), 0))
  lost <- fc_lost_of(pv$N, n) & !bound
  se[lost] <- Inf
  se[bound] <- NA_real_
  list(se = se, lost = stats::setNames(lost, keys), min_eig_rel = pv$min_rel)
}

# The optimizer's box of a fit, as vectors over its outer parameters
# (fit$cache$bounds: the caller's bounds merged with a prior's).
fc_bounds <- function(fit, np) {
  b <- if (is.environment(fit$cache)) fit$cache$bounds
  lo <- rep_len(as.numeric(b$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(b$upper %||% Inf), np)
  lo[is.na(lo)] <- -Inf
  hi[is.na(hi)] <- Inf
  list(lower = lo, upper = hi)
}

# Reference standard errors of the inner coefficients (REML, profile):
# TMB's sdreport at the reference point with the given outer Hessian.
fc_inner_beta_se <- function(fit, p, H) {
  ib <- fc_inner_beta(fit)
  if (is.null(ib)) return(NULL)
  sdr <- tryCatch(suppressWarnings(
    RTMB::sdreport(fit$obj, par.fixed = p, hessian.fixed = H)),
    error = function(e) NULL)
  if (is.null(sdr) || is.null(sdr$diag.cov.random)) {
    return(stats::setNames(rep(NA_real_, length(ib$pos)), ib$keys))
  }
  stats::setNames(sqrt(pmax(sdr$diag.cov.random[ib$pos], 0)), ib$keys)
}

# --------------------------------------------------------------- the box
# The multi-start box on the internal (optimizer) scale, per parameter:
# from the lower to the higher of the fit's estimate and the tape's
# start, widened by w = clamp(5 SE, 1, 4) on each side (w = 3 where the
# fit's SE is not finite). A log sd, a log dispersion and a coefficient
# on a unit-scale covariate move by at most a few units between the
# start and a maximum; 4 units of a log scale is a factor of 55. A case
# overrides a parameter's interval with ref$box (named by key).
fc_box <- function(keys, p_fit, p_start, se_fit, cs) {
  w <- ifelse(is.finite(se_fit) & se_fit > 0, pmin(pmax(5 * se_fit, 1), 4), 3)
  lo <- pmin(p_fit, p_start, na.rm = TRUE) - w
  hi <- pmax(p_fit, p_start, na.rm = TRUE) + w
  bx <- cs$ref$box
  if (is.function(bx)) bx <- bx(keys, p_fit)
  if (length(bx)) {
    for (k in names(bx)) {
      i <- which(keys == k)
      if (length(i)) {
        lo[i] <- bx[[k]][1]
        hi[i] <- bx[[k]][2]
      }
    }
  }
  cbind(lo = lo, hi = hi)
}

# Latin hypercube in the box (base R; seeded by the caller).
fc_lhs <- function(n, box) {
  k <- nrow(box)
  u <- vapply(seq_len(k), function(j) (sample.int(n) - stats::runif(n)) / n,
              numeric(n))
  if (n == 1) u <- matrix(u, 1)
  sweep(sweep(u, 2, box[, "hi"] - box[, "lo"], `*`), 2, box[, "lo"], `+`)
}

fc_safe_fn <- function(obj) {
  function(q) {
    v <- tryCatch(suppressWarnings(as.numeric(obj$fn(q))),
                  error = function(e) NaN)
    if (length(v) != 1 || !is.finite(v)) Inf else v
  }
}
fc_safe_gr <- function(obj) {
  function(q) {
    g <- tryCatch(suppressWarnings(as.numeric(obj$gr(q))),
                  error = function(e) rep(NaN, length(q)))
    g[!is.finite(g)] <- 0
    g
  }
}

# One polished run from p0: nlminb at a tight tolerance inside the fit's
# box (lower, upper), then up to five Newton steps on the AD Hessian,
# projected into the box, while each lowers the objective.
fc_polish <- function(obj, p0, newton = TRUE, lower = -Inf, upper = Inf) {
  fn <- fc_safe_fn(obj)
  gr <- fc_safe_gr(obj)
  np <- length(p0)
  lower <- rep_len(lower, np)
  upper <- rep_len(upper, np)
  p0 <- pmin(pmax(p0, lower), upper)
  f0 <- fn(p0)
  if (!is.finite(f0)) return(list(par = p0, value = Inf, grad = NA))
  op <- tryCatch(suppressWarnings(stats::nlminb(
    p0, fn, gr, lower = lower, upper = upper,
    control = list(iter.max = 3000, eval.max = 5000,
                   rel.tol = 1e-13, x.tol = 1e-12))),
    error = function(e) NULL)
  if (is.null(op)) return(list(par = p0, value = f0, grad = NA))
  p <- op$par
  f <- fn(p)
  if (newton) {
    for (it in 1:5) {
      g <- gr(p)
      H <- tryCatch(fc_hess_ad(obj, p), error = function(e) NULL)
      if (is.null(H) || any(!is.finite(H))) break
      st <- tryCatch(solve(H, g), error = function(e) NULL)
      if (is.null(st) || any(!is.finite(st))) break
      took <- FALSE
      for (a in c(1, 0.5, 0.25)) {
        q <- pmin(pmax(p - a * st, lower), upper)
        fq <- fn(q)
        if (is.finite(fq) && fq < f) {
          p <- q; f <- fq; took <- TRUE
          break
        }
      }
      if (!took) break
    }
  }
  g <- gr(p)
  # the gradient a bound does not hold
  free <- !((p <= lower & g > 0) | (p >= upper & g < 0))
  list(par = p, value = f, grad = if (any(free)) max(abs(g[free])) else 0)
}

# The objective of a quadrature fit, each point read with the rule anchored
# at it. The fit's tape holds the rule anchored at the fit and misreads a
# far point: on d-po-quadsd-sn it reads 243.993 where the exact integral is
# 244.155, below the maximum of 244.100, so a search on it finds a false
# reference and a gap read on it a false shortfall. NULL where the fit is
# not a quadrature fit.
fc_quad_obj <- function(fit) {
  if (!isTRUE(fit$quadrature)) return(NULL)
  fn <- fc_ns()$cert_quad_value_fn(fit)
  at <- attr(fn, "obj_at")
  if (is.null(at)) {
    return(list(fn = fn, gr = function(p) numDeriv::grad(fn, p),
                env = list(random = integer(0))))
  }
  # one tape a point, for its value, gradient and Hessian
  last <- list(p = NULL, o = NULL)
  tape <- function(p) {
    if (!identical(last$p, as.numeric(p))) {
      last <<- list(p = as.numeric(p), o = at(p))
    }
    last$o
  }
  list(fn = function(p) { o <- tape(p); o$fn(o$par) },
       gr = function(p) { o <- tape(p); o$gr(o$par) },
       he = function(p) { o <- tape(p); o$he(o$par) },
       env = list(random = integer(0)))
}

# The multi-start route on the fit's own objective.
fc_multistart <- function(obj, keys, p_fit, p_start, se_fit, cs,
                          n = cs$ref$nstart %||% 50L, seed = 20261208L,
                          lower = -Inf, upper = Inf, own = TRUE) {
  np <- length(keys)
  lower <- rep_len(lower, np)
  upper <- rep_len(upper, np)
  box <- fc_box(keys, p_fit, p_start, se_fit, cs)
  box[, "lo"] <- pmax(box[, "lo"], lower)
  box[, "hi"] <- pmin(box[, "hi"], upper)
  set.seed(seed)
  S <- fc_lhs(n, box)
  # own = FALSE (route B of the value): Latin hypercube starts only, so the
  # second multi-start does not begin at the points route A began at
  starts <- if (own) rbind(S, p_fit, p_start) else S
  extra <- if (own) cs$ref$starts
  if (is.function(extra)) extra <- extra(keys, p_fit)
  if (length(extra)) starts <- rbind(starts, extra)
  runs <- lapply(seq_len(nrow(starts)), function(i) {
    fc_polish(obj, as.numeric(starts[i, ]), newton = FALSE, lower, upper)
  })
  vals <- vapply(runs, `[[`, 0, "value")
  ord <- order(vals)
  # Newton polish of the five best ends
  top <- head(ord[is.finite(vals[ord])], 5)
  for (i in top) runs[[i]] <- fc_polish(obj, runs[[i]]$par, newton = TRUE,
                                        lower, upper)
  vals <- vapply(runs, `[[`, 0, "value")
  best <- min(vals)
  # Where several ends share the best value (a sign or label symmetry:
  # mo()'s simplex u^2 / sum(u^2), exchangeable mixture labels), the one
  # nearest the fit's point is kept, so the standard errors are compared
  # at the same optimum and not at a mirror of it
  tie <- which(vals <= best + 1e-7 + 1e-10 * abs(best))
  dist <- vapply(tie, function(i) sum((runs[[i]]$par - p_fit)^2), 0)
  b <- tie[which.min(dist)]
  list(par = stats::setNames(runs[[b]]$par, keys), value = best,
       grad = runs[[b]]$grad, n_starts = nrow(starts), n_lhs = n,
       n_finite = sum(is.finite(vals)),
       n_reached = sum(vals <= best + fc_thr$reach),
       n_reached_tight = sum(vals <= best + 1e-6 + 1e-10 * abs(best)),
       best_from = if (b <= n) "lhs" else if (b == n + 1) "fit" else
         if (b == n + 2) "tape_start" else "case_start",
       box = box, values = vals,
       at_bound = runs[[b]]$par <= lower | runs[[b]]$par >= upper)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# -------------------------------------------------------------- tracing
fc_trace_pattern <- paste0("start|restart|retry|escape|settle|certif|cert|",
                           "verdict|_check|autoscale|center|multi")

fc_trace_env <- new.env()

fc_trace_install <- function(pattern = fc_trace_pattern) {
  fc_trace_reset()
  fc_trace_env$t0 <- 0
  pkgs <- grep("^frmtmb", loadedNamespaces(), value = TRUE)
  done <- character(0)
  for (pkg in pkgs) {
    ns <- asNamespace(pkg)
    for (nm in ls(ns, all.names = TRUE)) {
      if (!grepl(pattern, nm)) next
      if (bindingIsActive(nm, ns)) next
      f <- get(nm, envir = ns)
      if (!is.function(f) || is.primitive(f)) next
      key <- paste0(pkg, "::", nm)
      ok <- tryCatch({
        suppressMessages(trace(nm, where = ns, print = FALSE,
          tracer = bquote(.fc_enter(.(key))),
          exit = bquote(.fc_exit(.(key)))))
        TRUE
      }, error = function(e) FALSE)
      if (ok) done <- c(done, key)
    }
  }
  fc_trace_env$traced <- done
  invisible(done)
}

fc_trace_reset <- function() {
  fc_trace_env$count <- list()
  fc_trace_env$incl <- list()
  fc_trace_env$stack <- numeric(0)
  fc_trace_env$depth <- 0L
  fc_trace_env$outer_time <- 0
}

# Entry and exit of a traced function: call counts, inclusive time per
# function (a recursive call counts its time once per level), and the
# time inside the outermost traced call.
.fc_enter <- function(key) {
  e <- fc_trace_env
  e$count[[key]] <- (e$count[[key]] %||% 0L) + 1L
  now <- as.numeric(Sys.time())
  e$stack <- c(e$stack, now)
  if (e$depth == 0L) e$t0 <- now
  e$depth <- e$depth + 1L
}
.fc_exit <- function(key) {
  e <- fc_trace_env
  now <- as.numeric(Sys.time())
  n <- length(e$stack)
  if (n) {
    e$incl[[key]] <- (e$incl[[key]] %||% 0) + (now - e$stack[n])
    e$stack <- e$stack[-n]
  }
  e$depth <- max(e$depth - 1L, 0L)
  if (e$depth == 0L) e$outer_time <- e$outer_time + (now - e$t0)
}

# "name=calls/inclusive seconds", one entry per traced function entered
fc_trace_summary <- function() {
  ct <- unlist(fc_trace_env$count)
  if (!length(ct)) return("")
  ct <- ct[order(names(ct))]
  tm <- unlist(fc_trace_env$incl)[names(ct)]
  tm[is.na(tm)] <- 0
  paste0(sub("^frmtmb::", "", names(ct)), "=", ct, "/",
         formatC(tm, format = "g", digits = 3), collapse = ";")
}

# ----------------------------------------------------------- memory
fc_peak_mb <- function() {
  v <- tryCatch(ps::ps_memory_full_info(ps::ps_handle())[["peak_wset"]],
                error = function(e) NA_real_)
  as.numeric(v) / 2^20
}

# ------------------------------------------------- independent routes
# glmmTMB: the same likelihood (exact for gaussian, the same Laplace
# approximation otherwise; REML integrates the coefficients out in both),
# so the negative log-likelihood is compared with no constant. SEs of the
# conditional-model coefficients (`beta:`), and of the random-effect
# parameters (`theta:theta_<i>`, glmmTMB's theta in its order, which is the
# package's for the log sds: a log sd's marginal SE does not depend on how
# the other parameters are written, so a different correlation transform
# only makes the correlation rows disagree, which the settle rule then
# leaves unsettled). A theta component beyond 15 in absolute value (a
# correlation at its limit, an sd run to 0) is held there by `map`, as
# the package's reference holds a flat direction, and reads infinite; the
# other SEs are then those with it held (dev/dcorpus-rev-berrs.R: 0.86989
# and 1.62765 on c-ber-rs-b, as route B and the package).
fc_indep_glmmTMB <- function(formula, family, d, REML = FALSE, keep = NULL,
                             ...) {
  m <- glmmTMB::glmmTMB(formula, data = d, family = family, REML = REML, ...)
  pf <- m$fit$par
  th <- pf[names(pf) == "theta"]
  # also held: the parameters the boundary test puts at a limit
  # (option fc.hold, keys theta:theta_<i>, set by rerun-indep.R), so I is
  # the SE with the same parameters held as at the reference
  hk <- getOption("fc.hold", character(0))
  held <- abs(th) > 15 | paste0("theta:theta_", seq_along(th)) %in% hk
  sdr <- m$sdr
  if (any(held)) {
    st <- list(theta = unname(th))
    fm <- factor(ifelse(held, NA, seq_along(th)))
    m2 <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(
      formula, data = d, family = family, REML = REML, start = st,
      map = list(theta = fm), ...)), error = function(e) NULL)
    sdr <- if (is.null(m2)) NULL else m2$sdr
  }
  se <- NULL
  if (!is.null(sdr) && !is.null(sdr$cov.fixed)) {
    sv <- sqrt(pmax(diag(sdr$cov.fixed), 0))
    nm <- names(sv)
    b <- sv[nm == "beta"]
    if (length(b) != ncol(glmmTMB::getME(m, "X"))) b <- NULL else
      names(b) <- paste0("beta:", colnames(glmmTMB::getME(m, "X")))
    ts <- rep(Inf, length(th))
    ts[!held] <- sv[nm == "theta"]
    if (length(th)) names(ts) <- paste0("theta:theta_", seq_along(th))
    se <- c(b, if (length(th)) ts)
    if (REML) {
      # under REML the coefficients are integrated: their SEs come from
      # vcov(), the joint precision's
      bb <- sqrt(diag(stats::vcov(if (any(held) && !is.null(m2)) m2 else
        m)$cond))
      se <- c(stats::setNames(bb, paste0("beta:", names(bb))),
              if (length(th)) ts)
    }
  }
  # keep: on a standardized twin only the keys the rescaling leaves
  # unchanged (the coefficients of terms it does not touch, the slope log
  # sds, whose SE a shift does not change); an intercept sd or a
  # correlation is another parameter there
  if (!is.null(keep) && !is.null(se)) se <- se[names(se) %in% keep]
  list(nll = -as.numeric(stats::logLik(m)), se = se,
       how = paste0("glmmTMB ", utils::packageVersion("glmmTMB"),
                    if (REML) " REML" else " ML",
                    if (any(held)) ", extreme theta held" else ""),
       conv = m$fit$convergence)
}

# ------------------------------------------------------- classification
# Exactly one outcome per draw; README.md "Outcomes" defines each.
fc_outcomes <- c("CORRECT-QUIET", "CORRECT-WARNED", "CORRECT-REFUSED",
                 "SHORT-WARNED", "SHORT-SILENT", "SE-WRONG-WARNED",
                 "SE-WRONG-SILENT", "WRONG-REFUSED-RIGHTLY", "REF-BEATEN",
                 "ERROR", "UNSCORED")
fc_classify <- function(r) {
  st <- r$status %||% "error"
  if (identical(st, "error")) return("ERROR")
  no_max <- isTRUE(r$no_max)
  if (!no_max && !isTRUE(r$value_settled)) return("UNSCORED")
  if (identical(st, "refused")) {
    if (no_max) return("WRONG-REFUSED-RIGHTLY")
    return("CORRECT-REFUSED")
  }
  w <- if (isTRUE(r$warned)) "WARNED" else "SILENT"
  # a model with no maximum: any returned fit is short of the supremum
  if (no_max) return(paste0("SHORT-", w))
  gap <- suppressWarnings(as.numeric(r$gap %||% NA))
  if (is.na(gap)) return("UNSCORED")
  # below the reference: the reference is not the maximum, or the fit sits
  # where its tape reads far from the likelihood; never scored as correct
  if (gap < -fc_thr$ref_beaten) return("REF-BEATEN")
  floor <- suppressWarnings(as.numeric(r$short_floor %||% 0))
  if (!is.finite(floor)) floor <- 0
  # a coarse value scores only the gaps it can tell from its own error
  if (gap > max(fc_thr$gap_short, floor)) return(paste0("SHORT-", w))
  if (gap > fc_thr$gap_short || floor > 0) return("UNSCORED")
  if (!isFALSE(r$se_scored)) {
    # scored on the parameters whose reference SE two routes settle; a
    # case with none settled is not scored on its SEs at all
    if (!isTRUE(r$se_settled)) return("UNSCORED")
    nz <- function(x) !is.null(x) && !is.na(x) && nzchar(x)
    se_rel <- suppressWarnings(as.numeric(r$se_rel %||% NA))
    if (nz(r$se_lost_wrong) || nz(r$se_finite_wrong) ||
        (is.finite(se_rel) && se_rel > fc_thr$se_rel)) {
      return(paste0("SE-WRONG-", w))
    }
  }
  if (isTRUE(r$warned)) "CORRECT-WARNED" else "CORRECT-QUIET"
}

# ------------------------------------------------------- centered tape
# A fit with a far-from-zero random-slope column has a second tape of the
# same model in centered coordinates (frmtmb's centered_tape()), whose
# values keep their digits where the user's tape loses up to 2.5e-3 near a
# singular covariance (dev/round-20261205.md, lane routeb). A case sets
# ref$tape = "centered" to take its reference and its gaps there.
# `to_c` maps a user point into the centered coordinates, `to_u` back.
# The centered tape carries no prior, so a case with a prior cannot use it.
fc_centered <- function(fit) {
  ns <- fc_ns()
  ct <- tryCatch(ns$centered_tape(fit), error = function(e) NULL)
  if (is.null(ct)) return(NULL)
  pn <- names(fit$opt$par)
  to_c <- function(p) {
    # the template helpers match a vector by its component names
    p <- stats::setNames(as.numeric(p), pn)
    tpl <- ns$outer_into_template(fit$estimates, p, fit$frame)
    est <- ns$autoscale_map(tpl, ct$plan, "scaled")
    as.numeric(ns$outer_from_template(est, ct$obj, fit$frame))
  }
  to_u <- function(v) {
    v <- stats::setNames(as.numeric(v), pn)
    as.numeric(ns$outer_from_template(ct$raw_tpl(v), fit$obj, fit$frame))
  }
  list(obj = ct$obj, pc = as.numeric(ct$pc), to_c = to_c, to_u = to_u,
       logdetA = if (is.null(ct$A)) 0 else
         as.numeric(determinant(ct$A, logarithm = TRUE)$modulus),
       has_prior = length(fit$resolved_prior %||% list()) > 0)
}

# Standard errors in the user's coordinates from a Hessian Hc in the
# centered ones at vc: the pseudo-inverse there (fc_pinv()) taken through
# the Jacobian J of the map to the user's coordinates, J V J'. A user
# parameter is lost where an unidentified centered direction moves it.
fc_se_centered <- function(Hc, vc, to_u, keys,
                           null_eig = fc_thr$null_eig) {
  n <- nrow(Hc)
  out <- stats::setNames(rep(NA_real_, n), keys)
  if (any(!is.finite(Hc))) return(list(se = out, min_eig_rel = NA_real_))
  J <- numDeriv::jacobian(to_u, vc)
  pv <- fc_pinv(Hc, null_eig)
  out[] <- sqrt(pmax(diag(J %*% pv$V %*% t(J)), 0))
  lost <- fc_lost_of(J %*% pv$N, n)
  out[lost] <- Inf
  list(se = out, min_eig_rel = pv$min_rel)
}

# A ulp rule on every other row of a column: a term that rescales or
# re-bases a column by its own values (gp()'s spread, a smooth's knots)
# cancels a uniform factor, so the factor goes on alternate rows.
fc_ulp_alt <- function(col) {
  force(col)
  function(d, k) {
    if (k == 0) return(d)
    i <- seq(1, nrow(d), by = 2)
    d[[col]][i] <- d[[col]][i] * (1 + 2e-15 * k)
    d
  }
}
