# Lane dcond (design round d089), phase 1b, items 4 and 5: the join of
# the scale measurement with the fit corpus, and two candidate global
# rules, on one corpus case.
#
# The corpus is lane dcorpus's, READ-ONLY here:
# C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus (cases/,
# data/refs/, lib.R). Its lib.R is sourced for the case loader, the
# condition capture, the keys, the bounds, the centered tape, the SE
# pseudo-inverse and the outcome rule (fc_classify()); nothing is written
# in that tree.
#
# For the case's draw 0:
#   pkg       frm() as 0.88.0 runs it, then fc_pkg_se() (the SEs the user
#             first meets), timed together (pkg_sec)
#   item 4    the same fit moved to the settled reference point p_ref
#             (data/refs/<id>.tsv; opt$par set to it, the objective
#             evaluated there, the estimates and the cache rebuilt), and
#             dcond_measure() (dev/dcond-measure-lib.R, version 2) on it.
#             The review's note N1 is applied to every system: a
#             direction called "flat" whose eigenvalue repeats and is
#             more than 10 times the scan's uncertainty is UNMEASURED,
#             not resolved. Status per system: resolved, below, failed
#             (matrix not finite), incomplete (a direction unmeasured, no
#             direction below), not built.
#   item 5    three arms on the call's own unfitted tape
#             (fit(d, dry_run = "objective")), none of the package's
#             starts, escapes, bases or checks, from the tape's start p_s,
#             inside the fit's bounds (fc_bounds()):
#     bare     one nlminb in natural coordinates (the corpus's core run)
#     rule_A   diagonal standardization at the start: T = diag(1/sqrt|c_i|)
#              with c_i the curvature along each natural axis at p_s
#              (central differences of the gradient at a natural move of
#              1e-4), one nlminb in r = T^-1 (p - p_s)
#     rule_B   standardization after a first stop: the bare run, then T
#              = V |Lambda|^-1/2 of the natural-step Hessian at its stop
#              (eigenvalues floored at 1e-12 of the largest; the diagonal
#              of that Hessian instead where a bound is finite), one more
#              nlminb from the stop in r
#     pkg_B    rule B added AFTER the package: from 0.88.0's own stop on
#              its own tape, the same whitening and one more nlminb
#     pkg_SE   the same coordinates at 0.88.0's stop, SEs only (no refit)
#     Each arm's SEs come from the Hessian at its end in its own
#     coordinates with NATURAL-UNIT column steps (column i stepped by a
#     natural move of 1e-4, s_i = 1e-4 / |T e_i|, shrunk by 10 while not
#     finite), through the corpus's pseudo-inverse rule (fc_pinv(): unit
#     diagonal, null_eig 1e-9, lost where a parameter loads on an
#     unidentified direction), mapped back as T V T'. Each arm is scored
#     by fc_classify() as a silent fit (an arm warns of nothing) on the
#     case's settled value and its settled OUTER keys (a REML fit's
#     coefficient SEs, which the arms do not compute, are not scored),
#     with the gap on the centered tape where the reference is taken
#     there, as run.R does.
#   flags     which inventory pieces were active in the 0.88.0 fit (for
#             the redundancy table): autoscale (C01-C04), route (b) (C15),
#             optimizer basis (C09), par_units (C04-C07), centered SE
#             coordinates (C17), beta whitening (C27), objective scale
#             (C11), Newton polish (C28), and the escapes' records.
#
# Usage: Rscript dev/dcond-join.R <case id> <out dir> [draw] [mode]
# Writes <out dir>/<id>.rds and <out dir>/<id>.tsv (one row); with a
# draw or a mode, <id>_k<draw>_<mode>.*. Phase 1b punch round 1 added:
#   draw   the ulp draw (default 0)
#   mode   "all" (default: everything above); "pkg": the 0.88.0 fit
#          scored as run.R scores it (pkg_outcome) and the arms pkg_B and
#          pkg_SE only; "noauto": the same with frmtmb_control(autoscale
#          = FALSE); "nobasis": the same with options(frmtmb.opt_basis =
#          FALSE). The two ablations switch one piece off inside the
#          package and keep every other.
args <- commandArgs(TRUE)
id <- args[1L]
out <- args[2L]
kdraw <- if (length(args) >= 3L) as.integer(args[3L]) else 0L
mode <- if (length(args) >= 4L) args[4L] else "all"
stem <- if (length(args) >= 3L) sprintf("%s_k%d_%s", id, kdraw, mode) else id
if (identical(mode, "nobasis")) options(frmtmb.opt_basis = FALSE)
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
lib <- "C:/Users/adf44/source/r/rellib-r29"
Sys.setenv(NOT_CRAN = "true")
source(file.path(corpus, "lib.R"))
fc_root <- function() corpus
fc_setup(lib)
source("dev/dcond-measure-lib.R")
ns <- asNamespace("frmtmb")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_case(file.path(corpus, "cases", paste0(id, ".R")))
for (p in cs$packages) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
row <- list(id = id, kind = cs$kind, mechanism = cs$mechanism %||% "",
            method = cs$method %||% "", note = "")
note <- function(...) row$note <<- paste0(row$note, paste0(...), "; ")
res <- list(row = NULL)

d <- fc_draw_data(cs, kdraw)
row$k <- kdraw
row$mode <- mode
mf <- file.path(corpus, "data", "refs", paste0(id, ".meta.tsv"))
tf <- file.path(corpus, "data", "refs", paste0(id, ".tsv"))
ref <- if (file.exists(mf) && file.exists(tf)) {
  list(meta = fc_read_tsv(mf), tab = fc_read_tsv(tf))
}

# ---- the package's fit, timed with its first SEs --------------------------
t0 <- proc.time()[["elapsed"]]
cap <- if (identical(mode, "noauto")) {
  fc_capture(cs$fit(d, control = frmtmb_control(autoscale = FALSE)))
} else fc_capture(cs$fit(d))
fit <- cap$value
cap2 <- if (!inherits(fit, "error")) {
  # the other modes score the fit as run.R does, which reads summary()
  # first (a check that waits for the first SE use warns there)
  fc_capture({
    if (!identical(mode, "all")) summary(fit)
    fc_pkg_se(fit)
  })
}
se_pkg <- if (!is.null(cap2) && !inherits(cap2$value, "error")) cap2$value
wc_pkg <- c(cap$wcls, cap2$wcls)
pkg_warned <- any(!wc_pkg %in% fc_thr$policy_classes)
row$pkg_sec <- proc.time()[["elapsed"]] - t0
row$pkg_status <- if (inherits(fit, "error")) {
  if (inherits(fit, "frmtmb_error")) "refused" else "error"
} else "fit"

settled_keys <- character(0)
if (!is.null(ref)) {
  m <- ref$meta
  row$value_settled <- isTRUE(m$value_settled)
  row$se_settled <- isTRUE(m$se_settled)
  row$no_max <- isTRUE(m$no_max)
  row$ref_tape <- m$tape
  row$short_floor <- as.numeric(m$short_floor %||% 0)
  row$se_scored <- !isFALSE(m$se_scored)
} else {
  note("no reference")
}
twin <- is.list(cs$ref$twin)
if (twin) note("reference on a twin likelihood: arms not scored")

flags_of <- function(fit) {
  ctx <- dcond_context(fit, id)
  U <- tryCatch(ns$outer_re_basis(fit), error = function(e) NULL)
  fs <- tryCatch(ns$frame_weight_scale(fit$frame), error = function(e) 1)
  o <- fit$opt
  data.frame(
    f_autoscale = isTRUE(fit$autoscaled), f_routeb = ctx$route_b,
    f_basis = ctx$basis, f_units = ctx$units, f_centered = !is.null(U),
    f_beta_whiten = ctx$beta_whiten, f_fn_scale = isTRUE(fs < 1),
    f_polish = !is.null(o$polish) && isTRUE(o$polish[["steps"]] > 0),
    f_stationary = !is.null(o$stationary_escape),
    f_sd_escape = !is.null(o$sd_escape),
    f_smooth_sd = !is.null(o$smooth_sd_refit),
    f_prior_escape = !is.null(o$prior_escape),
    f_quad = isTRUE(fit$quadrature), np = length(o$par),
    nre = length(fit$obj$env$random))
}

ro <- NULL
keys <- NULL
if (row$pkg_status == "fit") {
  res$flags <- flags_of(fit)
  keys <- fc_outer_keys(fit)
  if (!is.null(ref)) {
    tab <- ref$tab
    ro <- tab[tab$outer, ]
    if (!identical(ro$key, keys)) {
      note("parameter layout differs from the reference")
      ro <- NULL
    }
  }
}

# ---- item 4: the instrument at the reference point ------------------------
apply_n1 <- function(det) {
  lapply(det, function(dd) {
    if (!is.data.frame(dd)) return(dd)
    n1 <- dd$verdict == "flat" & dd$repeats %in% TRUE &
      is.finite(dd$lambda) & is.finite(dd$u) & abs(dd$lambda) > 10 * dd$u
    dd$verdict[n1] <- "unmeasured"
    attr(dd, "n1") <- sum(n1)
    dd
  })
}
status_of <- function(m, det) {
  vapply(m$system, function(s) {
    r <- m[m$system == s, ]
    if (!isTRUE(r$built)) return("not built")
    if (!isTRUE(r$finite)) return("failed")
    src <- if (!is.na(r$same_as)) r$same_as else s
    dd <- det[[src]]
    if (!is.data.frame(dd)) return("failed")
    if (any(dd$verdict == "below")) return("below")
    if (any(dd$verdict == "unmeasured")) return("incomplete")
    "resolved"
  }, "")
}
if (identical(mode, "all") && !is.null(ro) && !isTRUE(row$no_max) && !twin) {
  p_ref <- stats::setNames(as.numeric(ro$p_ref), names(fit$opt$par))
  fr <- fit
  fr$opt$par <- p_ref
  ok_ref <- tryCatch({
    fr$obj$fn(p_ref)
    est <- fr$obj$env$parList(p_ref)
    for (nm in intersect(names(fit$estimates), names(est))) {
      if (length(est[[nm]]) == length(fit$estimates[[nm]])) {
        names(est[[nm]]) <- names(fit$estimates[[nm]])
        fr$estimates[[nm]] <- est[[nm]]
      }
    }
    bnd <- if (is.environment(fit$cache)) fit$cache$bounds
    fr$cache <- new.env(parent = emptyenv())
    fr$cache$bounds <- bnd
    TRUE
  }, error = function(e) {
    note("reference point not evaluable: ", conditionMessage(e))
    FALSE
  })
  if (ok_ref) {
    t1 <- proc.time()[["elapsed"]]
    mm <- tryCatch(suppressWarnings(suppressMessages(
      dcond_measure(fr, id, budget_s = 300))), error = function(e) e)
    row$measure_sec <- proc.time()[["elapsed"]] - t1
    if (inherits(mm, "error")) {
      note("measure error: ", conditionMessage(mm))
    } else if (is.na(mm$system[1L])) {
      note("measure: ", mm$note[1L])
    } else {
      det <- apply_n1(attr(mm, "detail"))
      st <- status_of(mm, det)
      for (s in names(st)) {
        row[[paste0("st_", s)]] <- st[[s]]
        dd <- det[[if (!is.na(mm$same_as[mm$system == s]))
          mm$same_as[mm$system == s] else s]]
        row[[paste0("nbelow_", s)]] <- if (is.data.frame(dd))
          sum(dd$verdict == "below") else NA
        row[[paste0("nflat_", s)]] <- if (is.data.frame(dd))
          sum(dd$verdict == "flat") else NA
        row[[paste0("nn1_", s)]] <- if (is.data.frame(dd))
          attr(dd, "n1") %||% 0L else NA
        row[[paste0("kappa_", s)]] <- mm$kappa[mm$system == s]
      }
      res$measure <- mm
      res$detail <- det
    }
  }
}

# ---- item 5: the arms on the bare tape ------------------------------------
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
if (identical(mode, "all") && row$pkg_status == "fit" && !is.null(ro) && !twin) {
  cb <- fc_capture(cs$fit(d, dry_run = "objective"))
  ob <- if (!inherits(cb$value, "error")) cb$value$obj
  if (is.null(ob)) {
    note("no unfitted tape: ", if (inherits(cb$value, "error"))
      substr(conditionMessage(cb$value), 1, 80) else "")
  } else if (length(ob$par) != length(keys)) {
    note("unfitted tape has another layout")
  } else {
    bd <- fc_bounds(fit, length(keys))
    p_s <- as.numeric(ob$par)
    for (arm in c("bare", "rule_A", "rule_B")) {
      a <- run_arm(arm, ob, p_s, bd$lower, bd$upper)
      oc <- score_arm(a)
      row[[paste0(arm, "_outcome")]] <- as.character(oc)
      row[[paste0(arm, "_gap")]] <- attr(oc, "gap") %||% NA
      row[[paste0(arm, "_se_rel")]] <- attr(oc, "se_rel") %||% NA
      row[[paste0(arm, "_sec")]] <- a$sec
      row[[paste0(arm, "_err")]] <- a$error %||% ""
      res[[arm]] <- a
    }
    # the rule added AFTER the package: from 0.88.0's own stop, the
    # natural-step Hessian whitens the coordinates; pkg_B refits once
    # there, pkg_SE only takes the SEs there. Run on the fit's own tape
    # (fit$obj), which is the tape 0.88.0 stopped on
    pf <- as.numeric(fit$opt$par)
    for (arm in c("pkg_B", "pkg_SE")) {
      a <- run_arm(arm, fit$obj, pf, bd$lower, bd$upper)
      oc <- score_arm(a)
      row[[paste0(arm, "_outcome")]] <- as.character(oc)
      row[[paste0(arm, "_gap")]] <- attr(oc, "gap") %||% NA
      row[[paste0(arm, "_se_rel")]] <- attr(oc, "se_rel") %||% NA
      row[[paste0(arm, "_sec")]] <- a$sec
      row[[paste0(arm, "_err")]] <- a$error %||% ""
      res[[arm]] <- a
    }
  }
}
# the other modes: the 0.88.0 fit (or the ablated one) scored as run.R
# scores it, then the arms after the package on that fit
if (!identical(mode, "all") && row$pkg_status == "fit" && !is.null(ro) &&
      !twin) {
  pa <- list(p = as.numeric(fit$opt$par), se = se_pkg[keys])
  if (is.null(pa$se)) pa$se <- stats::setNames(rep(NA_real_, length(keys)),
                                               keys)
  oc <- score_arm(pa)
  oc0 <- as.character(oc)
  row$pkg_outcome <- oc0
  if (pkg_warned && grepl("^CORRECT", oc0)) row$pkg_outcome <- "CORRECT-WARNED"
  if (pkg_warned && grepl("-SILENT$", oc0)) {
    row$pkg_outcome <- sub("-SILENT$", "-WARNED", oc0)
  }
  row$pkg_gap <- attr(oc, "gap") %||% NA
  row$pkg_se_rel <- attr(oc, "se_rel") %||% NA
  row$pkg_wcls <- paste(unique(wc_pkg[!wc_pkg %in% fc_thr$policy_classes]),
                        collapse = ";")
  bd <- fc_bounds(fit, length(keys))
  pf <- as.numeric(fit$opt$par)
  for (arm in c("pkg_B", "pkg_SE")) {
    a <- run_arm(arm, fit$obj, pf, bd$lower, bd$upper)
    oc <- score_arm(a)
    row[[paste0(arm, "_outcome")]] <- as.character(oc)
    row[[paste0(arm, "_gap")]] <- attr(oc, "gap") %||% NA
    row[[paste0(arm, "_se_rel")]] <- attr(oc, "se_rel") %||% NA
    row[[paste0(arm, "_sec")]] <- a$sec
    row[[paste0(arm, "_err")]] <- a$error %||% ""
    res[[arm]] <- a
  }
  res$se_pkg <- se_pkg
}
if (!is.null(res$flags)) row <- c(row, as.list(res$flags))
row <- lapply(row, function(v) if (is.null(v) || !length(v)) NA else v[1])
df <- as.data.frame(row, stringsAsFactors = FALSE)
res$row <- df
saveRDS(res, file.path(out, paste0(stem, ".rds")))
utils::write.table(df, file.path(out, paste0(stem, ".tsv")), sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("DONE", stem, "pkg", row$pkg_status, row$pkg_outcome %||% "",
    "package", row$st_package %||% NA, "A", row$rule_A_outcome %||% NA,
    "B", row$rule_B_outcome %||% NA, "pkg_B", row$pkg_B_outcome %||% NA,
    "pkg_SE", row$pkg_SE_outcome %||% NA, "\n")
