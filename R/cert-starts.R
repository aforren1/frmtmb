# The start check of the certificate: on a model whose likelihood can have
# several maxima (tier T3), the fit is compared with the ends of k runs of
# the optimizer started around the cold start. Where an end is higher,
# frm() fits again from it (route B) and reports that fit; where that end
# is higher and no other of the k + 1 points reaches it, the fit is "not
# certified: short". The why of each number is in `?frmtmb-certificate`.

#' The number of starts the check runs on a fit of `tier`: `starts` of
#' frmtmb_control() where it is a number, else `cert_starts_default` on
#' T3 and none elsewhere; none under `iter.max = 0`. A tier-U or NC fit
#' runs none: a tier-U model can have a degenerate limit (a mixture
#' component's collapse) that no admissible region describes yet, and an
#' NC fit has no objective to compare ends on.
#'
#' @noRd
cert_starts_count <- function(control, tier) {
  if (!tier %in% c("T1", "T2", "T3")) return(0L)
  # iter.max = 0 asks for the objective at the start, as fit_of() reads it
  # for restarts: a start check would move the fit off it
  if (isTRUE(control[["optCtrl"]][["iter.max"]] == 0)) return(0L)
  k <- control[["starts"]]
  if (is.null(k)) {
    return(if (identical(tier, "T3")) cert_starts_default else 0L)
  }
  as.integer(k)
}

#' The default number of starts on T3. Fewer starts, or a stop once some
#' starts reach the fit, missed higher maxima that only the last starts
#' found, and the fits they left short said nothing; the cost is said in
#' `starts`'s documentation instead.
#'
#' @noRd
cert_starts_default <- 16L

#' The half width of the box around the cold start, in each outer
#' parameter's own units where those are larger than 1 (the fit's
#' `par_units`), else in the optimizer's coordinates: a log sd, a log
#' dispersion and a correlation parameter move by a few units between a
#' start and a maximum. A coefficient in the units of a large response
#' does not, and a box of 2 around its cold start held every start of a
#' linear body far below the maximum the fit reaches.
#'
#' @noRd
cert_starts_width <- 2

#' Two points of the objective within this of each other are the same
#' maximum, and an end must be higher than the fit by more than this to
#' replace it: the optimizer's own tolerance in log-likelihood
#' (`grad_tol`'s default).
#'
#' @noRd
cert_starts_tol <- 1e-3

#' The iterations and the evaluations a start may take, as nlminb counts
#' them (iter.max and eval.max): the fit's own optimizer limits, not a
#' hard limit on the evaluations the check counts, which can exceed it.
#' A start that reaches the fit can do so late, near this cap, so a
#' lower cap would cut such starts. Most starts that run to the cap end far
#' from any maximum and take little of the check's time. Twice this cap
#' changed no fit's result. The time is in evaluations that are slow
#' away from the fit, not in long runs.
#'
#' @noRd
cert_starts_eval_max <- 1000L

#' The seed of the box's shift: a private stream, so that a fit neither
#' reads nor changes the session's random state.
#'
#' @noRd
cert_starts_seed <- 20261210L

#' `n` uniform draws on (0, 1) from a private stream with a named
#' generator (mixture_starts_draws() does the same for normal draws).
#'
#' @noRd
cert_starts_shift <- function(n, seed = cert_starts_seed) {
  ge <- globalenv()
  kinds <- RNGkind()
  had <- exists(".Random.seed", envir = ge, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = ge)
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(kinds)))
    if (had) {
      assign(".Random.seed", old, envir = ge)
    } else if (exists(".Random.seed", envir = ge, inherits = FALSE)) {
      rm(".Random.seed", envir = ge)
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  stats::runif(n)
}

#' The first `n` points of the Halton sequence in `np` dimensions, a
#' matrix with one point in each row.
#'
#' @noRd
halton_points <- function(n, np) {
  primes <- integer(0)
  x <- 2L
  while (length(primes) < np) {
    if (all(x %% primes[primes <= sqrt(x)] != 0L)) primes <- c(primes, x)
    x <- x + 1L
  }
  digits <- function(i, b) {
    f <- 1
    r <- 0
    while (i > 0) {
      f <- f / b
      r <- r + f * (i %% b)
      i <- i %/% b
    }
    r
  }
  out <- vapply(primes, function(b) {
    vapply(seq_len(n), digits, 0, b = b)
  }, numeric(n))
  matrix(out, n, np)
}

#' The k starts: the cold start `p0`, then k - 1 points of a shifted
#' Halton sequence in `p0 +- width * units` on every coordinate, clipped
#' just inside the bounds `lo`, `hi`. A k x length(p0) matrix.
#'
#' @noRd
cert_starts_points <- function(p0, k, lo, hi, units = 1,
                               width = cert_starts_width) {
  np <- length(p0)
  sh <- cert_starts_shift(np)
  pts <- if (k > 1L) {
    H <- halton_points(k - 1L, np)
    t(vapply(seq_len(k - 1L), function(i) {
      p0 + width * units * (2 * ((H[i, ] + sh) %% 1) - 1)
    }, numeric(np)))
  }
  st <- rbind(p0, pts, deparse.level = 0)
  eps <- 1e-8 * pmax(1, abs(st))
  pmin(pmax(st, matrix(lo, nrow(st), np, byrow = TRUE) + eps),
       matrix(hi, nrow(st), np, byrow = TRUE) - eps)
}

#' The start a fit with no `start` of the user's begins at, over the
#' outer parameters of `obj`, the objective of `frame` (the fit's, or the
#' frame autoscale centers, whose pre-fit starts at its own cold start:
#' the user's cold start mapped there put a slope's log sd far out, and
#' every start from it stopped below the fit).
#'
#' @noRd
cert_starts_cold <- function(fit, obj, frame = fit$frame) {
  tpl <- tryCatch(se_quiet(suppressMessages(
    make_start(frame, NULL, fit$resolved_prior))),
    error = keep_missing(NULL))
  p <- if (!is.null(tpl)) {
    tryCatch(outer_from_template(tpl, obj, frame), error = keep_missing(NULL))
  }
  if (is.null(p) || length(p) != length(obj$par) || !all(is.finite(p))) {
    p <- obj$par
  }
  as.numeric(p)
}

#' Whether the point `p` (outer, named as `fit$opt$par`) lies in the
#' region every family and block of the model states
#' (`frmtmb_family(admissible =)`, `frmtmb_register_covstruct(admissible
#' =)`). TRUE where none states one.
#'
#' @noRd
cert_admissible <- function(fit, p) {
  fams <- lapply(fit$spec$responses, function(r) r$family)
  fam_chk <- Filter(function(f) is.function(f[["admissible", exact = TRUE]]),
                    fams)
  blocks <- fit$frame[["re_blocks"]] %||% list()
  blk_chk <- Filter(function(bk) {
    is.function(frmtmb_covstruct_registry$reg[[bk[["covstruct"]] %||%
                                                 ""]][["admissible"]])
  }, blocks)
  if (!length(fam_chk) && !length(blk_chk)) return(TRUE)
  at <- fit
  at$estimates <- outer_into_template(fit$estimates, p, fit$frame)
  ok <- tryCatch({
    good <- TRUE
    if (length(fam_chk)) {
      dp <- se_quiet(eval_dpars(at))
      for (r in fit$spec$responses) {
        f <- r$family[["admissible", exact = TRUE]]
        if (!is.function(f)) next
        rn <- r$resp_name
        good <- good && isTRUE(f(fit$frame[["y"]][[rn]], dp[[rn]],
                                 fit$frame[["aterm_values"]][[rn]]))
      }
    }
    th <- at$estimates[["theta"]]
    for (bk in blk_chk) {
      f <- frmtmb_covstruct_registry$reg[[bk[["covstruct"]]]][["admissible"]]
      good <- good && isTRUE(f(th[bk[["theta_idx"]]], bk))
    }
    good
  }, error = function(e) FALSE)
  isTRUE(ok)
}

#' The start check at the fit's point. Runs `k` starts of nlminb() on the
#' fit's objective (cert_starts_points() around the cold start, inside
#' the fit's bounds), reads the value of every end and of the fit's point
#' (on the centered tape where the fit has one and no prior, whose values
#' keep the digits the user's tape loses near a singular covariance),
#' drops the ends outside the admissible region,
#' and returns:
#' `list(k, moved, par, gain, reach, agree, comparable, tape, rejected,
#' failed, seconds)`. `par` is the best end (named) when `moved`; `reach`
#' counts the points among the fit's and the k ends within
#' `cert_starts_tol` of the best; `agree` is `reach >= 2`; `comparable` is
#' FALSE where the fit's own value could not be read (nothing moves).
#' `seconds` holds the time of the runs and of the reading. The
#' objective's state is left as it was.
#'
#' @noRd
cert_start_check <- function(fit, k) {
  obj <- fit$obj
  pf <- as.numeric(fit$opt$par)
  np <- length(pf)
  out <- list(k = k, moved = FALSE, par = NULL, gain = 0, reach = NA_integer_,
              agree = NA, comparable = TRUE, tape = "user", rejected = 0L,
              failed = 0L,
              seconds = c(starts = 0, read = 0, refit = 0))
  if (!np || is.null(obj) || !identical(length(obj$par), np)) return(NULL)
  pn <- names(fit$opt$par)
  bd <- if (is.environment(fit$cache)) fit$cache$bounds
  lo <- rep_len(as.numeric(bd$lower %||% -Inf), np)
  hi <- rep_len(as.numeric(bd$upper %||% Inf), np)
  t0 <- proc.time()[["elapsed"]]
  # the centered tape (no prior, which that tape leaves out), whose values
  # keep the digits the user's tape loses near a singular covariance
  ct <- if (!length(fit$resolved_prior %||% list())) {
    tryCatch(centered_tape(fit), error = keep_missing(NULL))
  }
  if (!is.null(ct) && !identical(length(ct$obj$par), np)) ct <- NULL
  to_c <- function(q) {
    tpl <- outer_into_template(fit$estimates, stats::setNames(q, pn),
                               fit$frame)
    as.numeric(outer_from_template(autoscale_map(tpl, ct$plan, "scaled"),
                                   ct$obj, fit$frame))
  }
  # a fit with that tape was found in its coordinates, by autoscale's
  # pre-fit, and its starts run there too: on the user's tape of a
  # random slope on a covariate far from 0, every start stopped well below
  # the fit, most with code 0, and a fit at the maximum read as
  # unconfirmed. A box the user's bounds close keeps the user's tape,
  # where those bounds hold
  on_c <- !is.null(ct) && all(is.infinite(c(lo, hi)))
  if (on_c) {
    run_obj <- ct$obj
    to_user <- function(q) {
      as.numeric(outer_from_template(ct$raw_tpl(stats::setNames(q, pn)),
                                     obj, fit$frame))
    }
    p_run <- as.numeric(ct$pc)
    # every centered parameter is of order one
    units <- rep(1, np)
    p0 <- cert_starts_cold(fit, run_obj, tryCatch(
      autoscale_frame(fit$frame, ct$plan), error = keep_missing(fit$frame)))
  } else {
    run_obj <- obj
    to_user <- identity
    p_run <- pf
    units <- rep_len(as.numeric(fit$par_units %||% 1), np)
    p0 <- cert_starts_cold(fit, run_obj)
  }
  saved <- obj_state_save(run_obj)
  on.exit(obj_state_restore(run_obj, saved), add = TRUE)
  # the box is wider where a parameter's unit is (a coefficient in the
  # units of a large response) and never narrower than 2: a box scaled
  # down by a small unit (a gp() field's coefficients, a Hill body's
  # rate) lost the starts that found the higher maximum
  st <- cert_starts_points(p0, k, lo, hi, pmax(1, units))
  value_of <- function(o) {
    function(q) {
      v <- tryCatch(as.numeric(se_quiet(o$fn(q))), error = function(e) NaN)
      if (length(v) == 1L && is.finite(v)) v else NA_real_
    }
  }
  fn <- value_of(run_obj)
  gr <- function(q) as.numeric(se_quiet(run_obj$gr(q)))
  v_user <- fn(p_run)
  # each start runs as the fit's own run does (nlminb, in the fit's units
  # or on the centered tape), once, under nlminb's caps of
  # cert_starts_eval_max
  ctl <- fit$control %||% list()
  ctl$optimizer <- "nlminb"
  ctl$restarts <- 0L
  ctl$optCtrl <- list(iter.max = cert_starts_eval_max,
                      eval.max = cert_starts_eval_max)
  ends <- vector("list", nrow(st))
  runs <- matrix(NA_real_, nrow(st), 6L, dimnames = list(
    NULL, c("evals", "reach_at", "conv", "sec", "value", "admitted")))
  for (j in seq_len(nrow(st))) {
    # the evaluations of this run, and the first at which it is within
    # cert_starts_tol of the fit's value (what sets the cap)
    cnt <- new.env(parent = emptyenv())
    cnt$n <- 0L
    cnt$at <- NA_integer_
    fn_j <- function(q) {
      cnt$n <- cnt$n + 1L
      v <- fn(q)
      if (is.na(v)) return(NaN)
      if (is.na(cnt$at) && is.finite(v_user) &&
            v <= v_user + cert_starts_tol) {
        cnt$at <- cnt$n
      }
      v
    }
    o_j <- list(par = run_obj$par, fn = fn_j, gr = gr, env = run_obj$env)
    # every run begins from the fit's state (the inner modes of its random
    # effects), not from where the run before it failed
    obj_state_restore(run_obj, saved)
    tj <- proc.time()[["elapsed"]]
    r <- tryCatch(suppressWarnings(suppressMessages(se_quiet(optimize_obj(
      o_j, ctl, list(lower = lo, upper = hi), units, start_par = st[j, ])))),
      error = function(e) NULL)
    runs[j, 1:4] <- c(cnt$n, cnt$at, r$convergence %||% NA,
                      proc.time()[["elapsed"]] - tj)
    if (!is.null(r) && all(is.finite(r$par))) ends[[j]] <- as.numeric(r$par)
  }
  obj_state_restore(run_obj, saved)
  t1 <- proc.time()[["elapsed"]]
  # the ends in the user's coordinates, where they are reported
  ends <- lapply(ends, function(e) {
    if (is.null(e)) return(NULL)
    u <- tryCatch(to_user(e), error = keep_missing(NULL))
    if (length(u) == np && all(is.finite(u))) list(run = e, user = u)
  })
  ok <- which(!vapply(ends, is.null, NA))
  out$failed <- length(ends) - length(ok)
  ends <- ends[ok]
  # the values on the centered tape where there is one: the ends of runs
  # on the user's tape are mapped there. A quadrature fit's tape holds the
  # rule anchored at the fit, which misreads a far point: on a nested skew
  # normal it read far ends above the fit, where the rule anchored at each
  # end read them well below, and the refit from there did not end above.
  # Each end is read with the rule anchored at it
  qv <- if (isTRUE(fit$quadrature)) {
    tryCatch(cert_quad_value_fn(fit), error = keep_missing(NULL))
  }
  if (!is.null(qv)) {
    val_q <- function(q) {
      v <- tryCatch(as.numeric(qv(q)), error = function(e) NA_real_)
      if (length(v) == 1L && is.finite(v)) v else NA_real_
    }
    v_fit <- val_q(pf)
    v_end <- vapply(ends, function(e) val_q(e$user), 0)
    out$tape <- "anchored"
  } else if (on_c || is.null(ct)) {
    v_fit <- fn(p_run)
    v_end <- vapply(ends, function(e) fn(e$run), 0)
  } else {
    cs <- obj_state_save(ct$obj)
    on.exit(obj_state_restore(ct$obj, cs), add = TRUE)
    val <- value_of(ct$obj)
    val_u <- function(q) {
      pc <- tryCatch(to_c(q), error = keep_missing(NULL))
      if (is.null(pc)) NA_real_ else val(pc)
    }
    v_fit <- val_u(pf)
    v_end <- vapply(ends, function(e) val_u(e$user), 0)
  }
  if (!is.null(ct) && is.null(qv)) out$tape <- "centered"
  obj_state_restore(run_obj, saved)
  # an end outside the region the model states is not a point it reports
  inside <- vapply(seq_along(ends), function(j) {
    !is.finite(v_end[j]) ||
      cert_admissible(fit, stats::setNames(ends[[j]]$user, pn))
  }, NA)
  # each start's end as read, in start order: evidence only
  runs[ok, "value"] <- v_end
  runs[ok, "admitted"] <- as.numeric(inside)
  out$runs <- runs
  out$rejected <- sum(!inside)
  ends <- ends[inside]
  v_end <- v_end[inside]
  out$value_fit <- v_fit
  out$values <- v_end
  t2 <- proc.time()[["elapsed"]]
  out$seconds[["starts"]] <- t1 - t0
  out$seconds[["read"]] <- t2 - t1
  # a fit whose own value cannot be read gives the ends nothing to be
  # compared with: no end is higher or lower than it, so the check moves
  # nothing and says that it could not compare
  if (!is.finite(v_fit)) {
    out$comparable <- FALSE
    return(out)
  }
  v_all <- c(v_fit, v_end)
  best <- min(v_all, na.rm = TRUE)
  out$reach <- sum(is.finite(v_all) & v_all <= best + cert_starts_tol)
  out$agree <- out$reach >= 2L
  if (length(v_end) && any(is.finite(v_end))) {
    jb <- which.min(v_end)
    if (v_end[jb] < v_fit - cert_starts_tol) {
      out$moved <- TRUE
      out$par <- stats::setNames(ends[[jb]]$user, pn)
      out$gain <- v_fit - v_end[jb]
    }
  }
  out
}

#' The objective of a quadrature fit at an outer point `q` (in the fit's
#' coordinates), with the rule anchored at `q`, as the fit's own loop
#' reads a candidate: quad_reanchored_fn() on the one-level route, and on
#' the nested route the rule anchored at the Laplace modes at `q`
#' (quad_nest_fit()'s own reading). NULL where the fit is not a
#' quadrature fit.
#'
#' @noRd
cert_quad_value_fn <- function(fit) {
  if (!isTRUE(fit$quadrature)) return(NULL)
  if (is.null(fit[["quad_nested"]])) return(quad_reanchored_fn(fit))
  frame <- fit[["frame"]]
  nll0 <- build_objective(frame)
  ent <- fit_prior_entries(fit)
  nlp <- if (length(ent)) neg_log_prior_fn(ent)
  nll <- if (is.null(nlp)) nll0 else function(pars) nll0(pars) + nlp(pars)
  est <- fit[["estimates"]]
  map <- frame[["map"]]
  lap <- RTMB::MakeADFun(nll, est, random = "b", map = map, silent = TRUE,
                         inner.control = predictor_inner_control(
                           predictor_units(frame)))
  plan <- quad_check_blocks(frame)
  nodes <- fit$quad_nested$nodes %||% quad_nest_nodes_default
  if (length(nodes) == 1L) nodes <- rep(nodes, 2L)
  pn <- names(fit$obj$par)
  function(q) {
    # by name, as quad_reanchored_fn() places the values
    q <- stats::setNames(as.numeric(q), pn)
    anc <- quad_nest_anchor(lap, plan, q)
    pl <- imp_par_list(est, q, map)
    qo <- quad_nest_objective(frame, plan, anc, nodes, pl, nlp)
    qo$prime(pl)
    as.numeric(qo$fn(pl))
  }
}

#' The certificate's records of a start check `sc`: the news that route
#' B's fit is reported (`moved`), the verdict that its refit failed, did
#' not keep the higher point or is not at a maximum by its own checks
#' (`why`, cert_starts_irregular(); all three starts_refit), the verdict
#' that the starts do not agree, and the verdict that the fit's own
#' value could not be read. A refit `"unreached"` or `"refused"` raises
#' none.
#'
#' @noRd
cert_starts_records <- function(sc, refit = c("none", "kept", "failed",
                                              "lost", "unreached", "refused",
                                              "irregular"),
                                error = NULL, why = character(0)) {
  refit <- match.arg(refit)
  rec <- function(level, reason, text, kind) {
    list(level = level, reason = reason, pars = character(0), text = text,
         kind = kind, subclass = NULL)
  }
  out <- list()
  if (isFALSE(sc$comparable)) {
    return(list(rec("undetermined", "starts_unread", paste0(
      "The start check could not read the fit's own objective at its ",
      "point, so the ends of its ", sc$k, " starts could not be compared ",
      "with the fit. Whether a higher point exists is not known"),
      "warning")))
  }
  gain <- format(signif(sc$gain, 3))
  if (identical(refit, "kept")) {
    out <- c(out, list(rec("moved", "starts_moved", paste0(
      "The start check found a point higher than the first fit by ", gain,
      " in log-likelihood (", sc$k, " starts around the default start); ",
      "frm() fitted again from it and reports that fit, with its own ",
      "standard errors and verdicts"), "message")))
  } else if (identical(refit, "failed")) {
    out <- c(out, list(rec("short", "starts_refit", paste0(
      "The start check found a point higher than the fit by ", gain,
      " in log-likelihood, but the fit from that point stopped with an ",
      "error", if (length(error)) paste0(" (", error, ")"),
      ": the fit reported is the first one, and it may not be the maximum"),
      "warning")))
  } else if (identical(refit, "lost")) {
    out <- c(out, list(rec("short", "starts_refit", paste0(
      "The start check found a point higher than the fit by ", gain,
      " in log-likelihood, but the fit from that point did not end above ",
      "the first one: the fit reported is the first one, and it may not ",
      "be the maximum"), "warning")))
  } else if (identical(refit, "irregular")) {
    # the refit, not the starts, is what failed: the same reason as a
    # refit that stopped or fell back
    out <- c(out, list(rec("short", "starts_refit", paste0(
      "The start check found a point higher than the fit by ", gain,
      " in log-likelihood, but the fit from that point is not at a ",
      "maximum by its own checks (", paste(why, collapse = "; "),
      "). The fit reported is the first one, and it may not be the ",
      "maximum"), "warning")))
  }
  # starts that all end below the fit are not evidence against it: the
  # ALD, a nonlinear body's pole, a gp() field and a fit the user's tape
  # holds ill-conditioned are reached by a fit's restarts, probes and
  # profile starts, which a start does not have, and that reading warned
  # on fits at the maximum
  if (isFALSE(sc$agree) && isTRUE(sc$moved) &&
        !refit %in% c("unreached", "refused", "irregular")) {
    # it says what the starts know: one of them found the point. A thin
    # search is not a wrong fit, and nothing in the fit's own state tells
    # a lone maximum that is the maximum from one that is not
    tol <- paste0(" (within ", format(cert_starts_tol), " in log-likelihood)")
    lone <- if (identical(refit, "kept")) {
      paste0("The start check moved the fit to a higher maximum that only ",
             "one of its ", sc$k, " starts around the default start ",
             "reached", tol)
    } else {
      paste0("Only one of the ", sc$k, " starts of the start check around ",
             "the default start reached its highest point", tol)
    }
    out <- c(out, list(rec("short", "starts_disagree", paste0(
      lone, ". The search may be thin there: another start may find a ",
      "higher point"), "warning")))
  }
  out
}

#' The evidence of a start check for `fit$cert$evidence$starts`.
#'
#' @noRd
cert_starts_evidence <- function(sc, refit = "none") {
  if (is.null(sc)) return(NULL)
  list(k = sc$k, moved = sc$moved, gain = sc$gain, reach = sc$reach,
       agree = sc$agree, comparable = sc$comparable %||% TRUE,
       tape = sc$tape, rejected = sc$rejected,
       failed = sc$failed, refit = refit, value = sc$value_fit,
       values = sc$values, seconds = sc$seconds, runs = sc$runs)
}

#' A buffer for the warnings and messages of a fit that the start check
#' may replace (`on` FALSE: nothing is held, as under `verbose`, whose
#' progress lines must come as the fit runs).
#'
#' @noRd
cert_hold_buffer <- function(on) {
  b <- new.env(parent = emptyenv())
  b$on <- isTRUE(on)
  b$conds <- list()
  b
}

#' Evaluate `expr`, holding its warnings and messages in `buf`. On an
#' error, what was held is said before the error goes on when `replay`.
#'
#' @noRd
cert_hold <- function(buf, expr, replay = TRUE) {
  if (!isTRUE(buf$on)) return(expr)
  withCallingHandlers(
    expr,
    warning = function(w) {
      buf$conds <- c(buf$conds, list(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      buf$conds <- c(buf$conds, list(m))
      invokeRestart("muffleMessage")
    },
    error = function(e) if (replay) cert_replay(buf))
}

#' Say what `buf` held, in order, with the classes it was raised with.
#'
#' @noRd
cert_replay <- function(buf) {
  conds <- buf$conds
  buf$conds <- list()
  for (cnd in conds) {
    if (inherits(cnd, "warning")) warning(cnd) else message(cnd)
  }
  invisible(NULL)
}

#' The reasons of the certificate whose verdict says the fit runs toward
#' a limit or an edge of the parameters (separation, a Frechet nu at its
#' edge, ordbeta cutpoints, a prior's infinite end, a pole of a nonlinear
#' body that bounds the gap). A
#' start check would only follow such a fit there, and its refit would
#' replace the verdict, so the verdict stands. The verdict is about that
#' one limit or edge; it does not say that no higher maximum exists
#' elsewhere.
#' A reason whose verdict covers stops short of a maximum as well
#' (gev_xi_edge near its edge, quad_runoff, open_end_stop) is not one, nor
#' is a family's limiting case ("limit"): its supremum is the limit
#' model's maximum, which can be below another, and fits that carried the
#' limit fit's boundary message stopped below the maximum. Nor is a gp()
#' length scale at its white limit ("gp_white"): the likelihood is level
#' along that one block's length scale only, and fits with such a block
#' stopped below a maximum most starts reach. Nor is a gap that the data
#' do not place ("nl_pole_refused"): fits that carried it stopped below
#' the maximum, which the refused gap's fit was below too. The route
#' refuses such a gap's fit itself (cert_starts_gap_refused()).
#' Nor is a nonlinear body's ridge to its linear limit ("nl_limit"): the
#' ridge has no maximum, but the body can have an interior maximum above
#' it, which starts reach (a Michaelis-Menten fit 8.31 below one on 13 of
#' 20 draws).
#'
#' @noRd
cert_starts_nomax_reasons <- c("separation", "frechet_nu_edge",
                               "ordbeta_no_max", "prior_unbounded_local",
                               "nl_pole_wall")

#' The no-maximum verdicts among `recs`, the records of `fit`, by reason:
#' those of cert_starts_nomax_reasons, and "ald_local" where the ALD's
#' search read the likelihood rising toward a limit (`ald_cert$nomax`).
#'
#' @noRd
cert_starts_nomax <- function(fit, recs) {
  why <- vapply(recs, function(r) r[["reason"]] %||% "", "")
  hit <- intersect(why, cert_starts_nomax_reasons)
  if (isTRUE(fit$opt$ald_cert$nomax)) hit <- c(hit, "ald_local")
  hit
}

#' Does `fit` sit in a gap that the rows' poles leave in a nonlinear body,
#' where frm()'s own pole check (nl_pole_escape()) refuses a fit: the
#' standard error of the gap's coefficient is not below the span of the
#' poles (nl_hole_se()), so the data do not place the pole. Returns the
#' gap (`name`, `lo`, `hi`, `se`, `span`) or `NULL`.
#'
#' @noRd
cert_starts_gap_refused <- function(fit) {
  frame <- fit$frame
  pn <- names(fit$opt$par)
  est <- fit$estimates
  for (lp in frame[["linpreds"]] %||% list()) {
    if (is.null(lp[["nl_body"]])) next
    dens <- nl_denoms(lp[["nl_body"]])
    if (!length(dens)) next
    bc <- nl_body_coefs(frame, lp)
    y <- nl_pole_response(frame, lp)
    for (par in names(bc$coefs)) {
      pos <- which(pn == par)
      if (length(pos) != length(frame[["par_template"]][[par]])) next
      for (at in bc$coefs[[par]]) {
        c0 <- est[[par]][at]
        for (wl in nl_pole_walls(frame, lp, est, par, at, dens, y)) {
          hs <- rbind(wl$holes, wl$jumps)
          for (h in seq_len(NROW(hs))) {
            lo <- unname(hs[h, "lo"])
            hi <- unname(hs[h, "hi"])
            if (!(c0 > lo && c0 < hi)) next
            ck <- list(j = pos[at], span = wl$hi - wl$lo)
            s <- nl_hole_se(fit, ck)
            if (!isTRUE(s < ck$span)) {
              return(list(name = par_template_names(
                frame[["par_template"]][[par]], par)[at],
                lo = lo, hi = hi, se = s, span = ck$span))
            }
          }
        }
      }
    }
  }
  NULL
}

#' Why the fit from a higher end is not at a maximum by its own local
#' checks, those frm() runs on every fit and rates short: a convergence
#' verdict (the code or the gradient, check_convergence()'s
#' `conv_classes`) or a Laplace approximation that does not hold (a
#' quantile_elf() sawtooth, gp_laplace_message()). A Hessian that is not
#' positive definite is not among them: frm() rates it, and a maximum on a
#' boundary, at "se" or "edge", and the sdreport that would show it exists
#' only once the standard errors are read. A character vector of the
#' reasons, empty where none says so.
#'
#' @noRd
cert_starts_irregular <- function(fb) {
  cache <- fb$cache
  cc <- if (is.environment(cache)) cache$conv_classes else NULL
  out <- character(0)
  if (any(cc %in% c("code", "gradient", "gradient_nonfinite"))) {
    out <- c(out, "it did not converge")
  }
  lap <- "laplace_sawtooth" %in% cc ||
    !is.null(tryCatch(gp_laplace_message(fb), error = function(e) NULL))
  if (lap) out <- c(out, "the Laplace approximation does not hold there")
  out
}

#' The start check and route B on the fit frm() made: `fit` and the
#' certificate records it raised (`recs`; `re_recs` those of the model's
#' structure, which a refit of the same model keeps), `k` starts, `held`
#' the first fit's warnings and messages (cert_hold()), and `refit` a
#' function of a start template that fits the model again as frm() does.
#' Where an end is higher, the fit from it is reported with its own
#' records where it ends above the first at a regular maximum. Where it
#' fails or does not end above the first, the first fit is reported,
#' short ("failed", "lost"). Where an end read on an anchored rule is not
#' reached by its refit, the first fit is reported and the gain is not
#' evidence ("unreached"). Where the refit ends above the first in a gap
#' whose fit frm() refuses (cert_starts_gap_refused()), the first fit is
#' reported with its own records ("refused"). Where the refit ends above
#' the first but its own checks do not place it at a maximum
#' (cert_starts_irregular()) where the first fit passes them, the first
#' fit is reported, short ("irregular"). Returns `list(fit, records)`.
#'
#' @noRd
cert_starts_route <- function(fit, recs, re_recs, k, held, refit) {
  if (!inherits(fit, "frmtmb_fit") || is.null(fit$opt) ||
        !length(fit$opt$par)) {
    cert_replay(held)
    return(list(fit = fit, records = recs))
  }
  # a fit whose own verdict says it runs to a limit or an edge keeps that
  # verdict: a start only follows it further, and the refit's records
  # replaced the verdict (an ALD quantile run out to 0 and a nonlinear
  # body's pole wall reported "moved", without it)
  nomax <- cert_starts_nomax(fit, recs)
  # and no start ends above a maximum that ald_polish() has proved the
  # highest: the check took half of such a fit's time at 5000 rows
  if (length(nomax) || isTRUE(fit$opt$ald_cert$global)) {
    if (length(nomax) && is.environment(fit$cache)) {
      fit$cache$cert_starts_nomax <- nomax
    }
    cert_replay(held)
    return(list(fit = fit, records = recs))
  }
  sc <- tryCatch(cert_start_check(fit, k), error = function(e) NULL)
  if (is.null(sc)) {
    cert_replay(held)
    return(list(fit = fit, records = recs))
  }
  how <- "none"
  err <- NULL
  why <- character(0)
  if (isTRUE(sc$moved)) {
    tpl <- outer_into_template(fit$estimates, sc$par, fit$frame)
    # a whole template: its `b` is the random effects, so a nonlinear
    # parameter named `b` is no collision to warn of (make_start())
    attr(tpl, "frmtmb_whole_template") <- TRUE
    held_b <- cert_hold_buffer(held$on)
    t0 <- proc.time()[["elapsed"]]
    colb <- tryCatch(cert_hold(held_b, cert_collect(refit(tpl)),
                               replay = FALSE),
                     error = function(e) e)
    sc$seconds[["refit"]] <- proc.time()[["elapsed"]] - t0
    fb <- if (!inherits(colb, "error")) colb$value
    how <- if (!inherits(fb, "frmtmb_fit") || is.null(fb$opt)) {
      err <- if (inherits(colb, "error")) conditionMessage(colb)
      "failed"
    } else if (isTRUE(fb$opt$objective <
                        fit$opt$objective - cert_starts_tol)) {
      "kept"
    } else if (identical(sc$tape, "anchored")) {
      # an anchored reading is not the fit's objective: on a nested
      # quadrature fit the rule anchored at an end with a near-zero inner
      # sd read it higher, where an independent integral read it equal to
      # the fit. There the refit's end is the reading, wherever it is. On
      # the user's or the centered tape the end's value is the objective
      # itself, so a refit that does not end above the first is evidence
      # of a short fit ("lost")
      "unreached"
    } else {
      "lost"
    }
    # a point frm() would refuse is not one the check may report: on a
    # pole body's gap where the data do not place the pole, the likelihood
    # can rise without end, and frm() refuses that fit itself
    if (identical(how, "kept") &&
          !is.null(tryCatch(cert_starts_gap_refused(fb),
                            error = function(e) NULL))) {
      how <- "refused"
    }
    # a higher value is not a higher maximum where the refit's own checks
    # say it is not one: an unconverged stop or a spike the Laplace
    # approximation reads too high would replace a regular maximum. Where
    # the first fit fails the same checks, the two are alike and the
    # higher one is reported, with its own verdicts
    if (identical(how, "kept")) {
      why <- cert_starts_irregular(fb)
      if (length(why) && !all(why %in% cert_starts_irregular(fit))) {
        how <- "irregular"
      } else {
        why <- character(0)
      }
    }
    if (identical(how, "kept")) {
      # the gain said is the one the refit reached
      sc$gain <- fit$opt$objective - fb$opt$objective
      fit <- fb
      recs <- c(re_recs, colb$records)
      held <- held_b
    }
  }
  if (is.environment(fit$cache)) {
    fit$cache$cert_starts <- cert_starts_evidence(sc, how)
  }
  cert_replay(held)
  list(fit = fit,
       records = c(recs, cert_starts_records(sc, how, err, why)))
}
