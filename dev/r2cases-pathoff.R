# One fit path switched off over its cases (round R2, lane r2cases part 2;
# the pruning round after R2 retires a path whose switch-off loses no
# draw). For each path named, runs the corpus's run.R on the path's cases
# twice in this process, every ulp draw:
# - arm "on": the library as it is, with the 18 paths and the helpers
#   that show their triggers traced. Per call inside the user's frm()
#   (not the dry-run tape, summary() or diagnose()) it records whether
#   the path's trigger FIRED and whether the path ACTED (the rules in
#   po_tab below), and the objective it gained.
# - arm "off": the path's function replaced in frmtmb's namespace by the
#   "off" body of po_tab, with a counter of its calls. No package change.
# Each arm is scored by the corpus's own rules (run.R) against the case's
# reference, as dev/r2cases-smoothsd.R does.
#   bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R <lib> <path> <out-dir>
# <lib>: a library path, or "<lane lib>;<base lib>". <path>: a path name,
# several separated by commas, "all", or "table" (no fits: the switch-off
# table from the outputs already in <out-dir>). Run from the worktree
# root. FC_MAX_DRAWS caps the draws (run.R), for a trigger probe.
# Writes <out-dir>/<path>/{on,off}/ (run.R's layout), events-on.tsv,
# calls-off.tsv and onoff.tsv; "table" writes <out-dir>/pathoff-table.tsv.
# The last line printed is "PATHOFF DONE ..." or "PATHOFF TABLE DONE ...".
a <- commandArgs(TRUE)
lib <- a[1]
which_paths <- a[2]
out <- a[3]
source("dev/fitcorpus/lib.R")

# ------------------------------------------------------------------ table
# One row per path. `fns`: the functions switched off. `off`: the body each
# gets, an expression in its own arguments. `why`: the reason for that
# definition. `fire`: the trigger, read from the call (`fr`: the call's
# record, with `kid`, what its traced callees returned) and its value
# `rv`. `act`: whether the path changed what the fit returns (`inp`, the
# point it was given, read on entry). `cases`: the design cases (source
# names the path) and the corpus cases on which lane dstarts saw it act
# (dev/dstarts-findings.md, "Join: failing DEFECT cases"), or on which the
# 0.88.0 baseline's trace saw it run (fit_recovery_starts).
moved <- function(rv, inp) {
  po <- po_point_out(rv)
  !is.null(po) && !is.null(inp) && (length(po$par) != length(inp$par) ||
                                      any(po$par != inp$par, na.rm = TRUE))
}
kid_ran <- function(fr, k) isTRUE(fr$kid[[k]]$n > 0)
kid_some <- function(fr, k) isTRUE(fr$kid[[k]]$some)
po_tab <- list(
  frechet_ridge_gain = list(
    off = quote(NULL),
    why = paste("NULL is the caller's branch for a probe it cannot read:",
                "frechet_fit_check() then says the near-edge message, not",
                "the edge verdict"),
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) is.numeric(rv) && length(rv) == 1L &&
      is.finite(rv) && rv >= 0,
    cases = "d-po-frechet-edge"),
  gev_xi_slope = list(
    off = quote(NULL),
    why = paste("NULL is the caller's branch for a slope it cannot read:",
                "gev_fit_check() says the edge check message"),
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) is.numeric(rv) && length(rv) == 1L &&
      is.finite(rv),
    cases = "d-po-gev-edge"),
  quad_sd_up_escape = list(
    off = quote(NULL),
    why = "NULL is what it returns when the restart gains nothing",
    fire = function(fr, rv) kid_some(fr, "sd_up_start"),
    act = function(rv, inp) !is.null(rv),
    cases = "d-po-quadsd-sn"),
  elf_quad_attempt = list(
    off = quote(NULL),
    why = paste("NULL is the rule's refusal: frm() fits by the Laplace",
                "approximation, as a call with quadrature = FALSE"),
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) !is.null(rv),
    cases = c("c-po-elfquad-ri", "d-po-elfquad-crossed")),
  escape_stationary = list(
    off = quote(opt),
    why = "the identity on its input: no escape start is run",
    fire = function(fr, rv) kid_some(fr, "stationary_escapes"),
    act = function(rv, inp) moved(rv, inp),
    cases = c("c-po-escst-sn", "c-po-escst-sn-a0")),
  open_end_rescue = list(
    off = quote({
      if (!is.null(opt$rescue_error)) frm_stop(opt$rescue_error)
      if (user_optimizer(optimizer)) return(opt)
      opt$open_refit <- FALSE
      open_end_probe(obj, function(p) obj$fn(p), opt, bounds, opt$objective)
    }),
    why = paste("its own branch where the refit is not kept: a failed box",
                "run raises its error, else the box stop goes to",
                "open_end_probe(), which alone decides a refusal; no refit",
                "in the open chart"),
    fire = function(fr, rv) kid_ran(fr, "open_end_coords"),
    act = function(rv, inp) isTRUE(rv$open_refit) || moved(rv, inp),
    cases = c("d-po-open-g05", "c-po-open-beta22", "c-po-open-gpois")),
  nl_fit_off_saddle = list(
    # the function with its restart loop removed: what it does when no
    # restart is kept (best NULL), so its verdicts stay
    off = quote({
      hq <- new.env(parent = emptyenv())
      hq$w <- list()
      hold <- function(w) {
        hq$w[[length(hq$w) + 1L]] <- w
        invokeRestart("muffleWarning")
      }
      hold_limit <- function(m) {
        hq$w[[length(hq$w) + 1L]] <- m
        invokeRestart("muffleMessage")
      }
      release <- function() {
        for (w in hq$w) if (inherits(w, "message")) message(w) else warning(w)
      }
      hold_edge <- function(m) {
        if (inherits(m, "message") &&
              cert_has_reason(m, c("limit", "gp_basis", "gp_white"))) {
          hold_limit(m)
        }
      }
      fit <- tryCatch(withCallingHandlers(run(start, TRUE), warning = hold,
                                          frmtmb_cert_edge = hold_edge),
                      error = function(e) {
                        release()
                        stop(e)
                      })
      held <- hq$w
      use_curv <- is.null(prior) || NROW(prior) == 0L
      look <- nl_saddle_find(fit, use_curvature = use_curv)
      on_saddle <- length(look$saddle) > 0L
      flagged <- nl_flat_warning(held)
      bodies <- look$saddle
      if (!on_saddle && is.null(start) && flagged) {
        for (lp in frame[["linpreds"]]) {
          if (is.null(lp[["nl_body"]])) next
          bc <- nl_body_coefs(frame, lp)
          if (length(bc$coefs)) {
            bodies[[length(bodies) + 1L]] <-
              list(lp = lp, coefs = bc$coefs, seen = bc$seen)
          }
        }
      }
      if (!length(bodies)) {
        nl_local_message(frame, fit, look$local)
        release()
        return(fit)
      }
      left <- look$saddle
      if (!length(left)) {
        release()
        return(fit)
      }
      ll0 <- as.numeric(logLik_penalized(fit))
      llw <- if (fit_penalized(fit)) "penalized log-likelihood" else
        "log-likelihood"
      nl_local_message(frame, fit, look$local)
      release()
      nl_saddle_warning(frame, left, ll0, llw)
      fit
    }),
    why = paste("the function with its restart loop removed (no",
                "nl_restart_round()): the first fit, nl_saddle_find(),",
                "nl_local_message() and, on a saddle, nl_saddle_warning(),",
                "as in its own branch where no restart is kept"),
    fire = function(fr, rv) kid_ran(fr, "nl_restart_round"),
    act = function(rv, inp) FALSE,
    act_fr = function(fr, rv) isTRUE(fr$kid[["nl_restart_round"]]$best),
    cases = c("c-po-saddle-cum", "c-po-saddle-acat")),
  mo_search = list(
    off = quote(opt),
    why = "the identity on its input (control mo_search = FALSE skips it too)",
    fire = function(fr, rv) kid_some(fr, "mo_search_terms"),
    act = function(rv, inp) moved(rv, inp),
    cases = c("c-po-mo-s54", "c-po-mo-s38")),
  prior_conflict_escape = list(
    off = quote(opt),
    why = "the identity on its input: no restart at the prior's location",
    fire = function(fr, rv) kid_ran(fr, "optimize_obj"),
    act = function(rv, inp) moved(rv, inp),
    cases = c("c-po-prior-b", "c-po-prior-icpt")),
  mixture_starts = list(
    off = quote(NULL),
    why = "NULL is its return when it runs no start: the default fit stands",
    fire = function(fr, rv) !is.null(rv) || kid_ran(fr, "optimize_obj"),
    act = function(rv, inp) isTRUE(rv$moved),
    cases = c("c-po-mix-swap", "c-po-mix-ten")),
  elf_sawtooth_mark = list(
    off = quote(fit$opt),
    why = "the fit's opt unchanged: no scan, no code 1",
    fire = function(fr, rv) isTRUE(fr$fin),
    act = function(rv, inp) !is.null(inp) &&
      !identical(as.integer(rv$convergence), as.integer(inp$code)),
    fin = function(env) {
      f <- get("fit", envir = env)
      fams <- vapply(f$spec$responses, function(r) {
        r$family[["family"]] %||% ""
      }, "")
      any(fams == "quantile_elf") && length(f$obj$env$random) > 0L &&
        !isTRUE(f$quadrature) && is.null(f$importance)
    },
    cases = c("d-po-elfsaw-ri", "d-po-elfquad-crossed")),
  elf_scan_late = list(
    off = quote(fit),
    why = "the identity on its input: the refit is not scanned",
    fire = function(fr, rv) kid_ran(fr, "elf_sawtooth_mark"),
    act = function(rv, inp) !is.null(rv$opt$elf_scan$message),
    cases = "c-po-elflate-nl"),
  nonfinite_not_converged = list(
    off = quote(res),
    why = "the identity on its input: the code stays 0",
    fire = function(fr, rv) !is.null(fr$inp) &&
      !identical(as.integer(rv$convergence), as.integer(fr$inp$code)),
    act = function(rv, inp) !is.null(inp) &&
      !identical(as.integer(rv$convergence), as.integer(inp$code)),
    cases = "c-po-nonfin-userbox"),
  sd_up_escape = list(
    off = quote(NULL),
    why = "NULL is what it returns when the restart gains nothing",
    fire = function(fr, rv) kid_some(fr, "sd_up_start"),
    act = function(rv, inp) !is.null(rv),
    cases = c("c-po-sdup-poly7", "c-po-sdup-start20", "d-slope-grbyz")),
  nl_basis_descent = list(
    off = quote(opt),
    why = "the identity on its input: no second descent, the basis kept",
    fire = function(fr, rv) isTRUE(fr$kid[["opt_basis"]]$nl),
    act = function(rv, inp) moved(rv, inp),
    cases = c("c-po-nlbasis-w1e6", "c-po-nlbasis-gomp", "d-nl-pole-ownside",
              "d-nl-ridge-weakprior")),
  natural_finish = list(
    off = quote(opt),
    why = "the identity on its input: the false-convergence stop stands",
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) !is.null(rv$natural_finish),
    cases = c("c-po-natfin-poly8", "d-slope-prior")),
  fit_recovery_starts = list(
    off = quote(list()),
    why = "no recovery start: the optimizer's error is raised",
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) length(rv) > 0L,
    cases = c("d-nl-pole-reslope", "d-nb-cens-start40",
              "d-wt-reml-scale1e-3")),
  optimizer_from_best = list(
    off = quote(stop(e)),
    why = "the optimizer's error raised as it came, no restart from the best",
    fire = function(fr, rv) TRUE,
    act = function(rv, inp) !is.null(rv),
    cases = c("d-nl-pole-reslope", "d-nb-cens-start40",
              "d-wt-reml-scale1e-3"))
)
# What each arm reaches on a case whose value the corpus does not score
# (c-po-mix-ten: the path's target is the best non-degenerate maximum,
# which no reference route can be held to): the fit's logLik and the
# components that are step functions of their predictors (the test's
# reading, tests/testthat/test-mixture-starts.R: sharpen > -0.1).
mix_info <- function(fit) {
  dg <- frmtmb:::mixture_ord_degeneracy(fit, "y")
  step <- dg$component[(dg$sharpen > -0.1) %in% TRUE]
  list(loglik = as.numeric(stats::logLik(fit)),
       step = paste(step, collapse = ";"))
}
po_fitinfo <- list("c-po-mix-ten" = mix_info, "c-po-mix-swap" = mix_info)

# callees whose value shows a trigger: `n` calls, `some` a value that is
# not NULL or empty, `nl` opt_basis()'s body flag, `best` a restart round
# that kept a fit
po_kids <- c("sd_up_start", "stationary_escapes", "open_end_coords",
             "mo_search_terms", "optimize_obj", "run_optimizer",
             "nl_restart_round", "opt_basis")

if (identical(which_paths, "table")) {
  rows <- list()
  for (p in names(po_tab)) {
    pd <- file.path(out, p)
    f_oo <- file.path(pd, "onoff.tsv")
    if (!file.exists(f_oo)) next
    oo <- fc_read_tsv(f_oo)
    ev <- if (file.exists(file.path(pd, "events-on.tsv")))
      fc_read_tsv(file.path(pd, "events-on.tsv")) else NULL
    ev <- if (!is.null(ev) && nrow(ev)) ev[ev$path == p, ] else NULL
    co <- if (file.exists(file.path(pd, "calls-off.tsv")))
      fc_read_tsv(file.path(pd, "calls-off.tsv")) else NULL
    tb <- function(v) {
      t <- table(v)
      paste(names(t), t, sep = "=", collapse = " ")
    }
    dk <- function(x) length(unique(paste(x$id, x$k)))
    fired <- if (is.null(ev)) ev else ev[as.logical(ev$fired), ]
    acted <- if (is.null(ev)) ev else ev[as.logical(ev$acted), ]
    gn <- if (is.null(acted)) numeric(0) else
      suppressWarnings(as.numeric(acted$gain))
    ch <- oo$outcome_on != oo$outcome_off
    gd <- suppressWarnings(as.numeric(oo$gap_off) - as.numeric(oo$gap_on))
    # a case whose value is not scored (po_fitinfo): what each arm reached
    fi <- ""
    if ("loglik_on" %in% names(oo)) {
      x <- oo[!is.na(oo$loglik_on) | !is.na(oo$loglik_off), ]
      dl <- suppressWarnings(as.numeric(x$loglik_off) -
                               as.numeric(x$loglik_on))
      nz <- function(v) sum(!is.na(v) & nzchar(v))
      fi <- sprintf(paste("%s: step-function draws on %d, off %d; logLik",
                          "off - on from %s to %s"),
                    paste(unique(x$id), collapse = ","), nz(x$step_on),
                    nz(x$step_off), format(min(dl, na.rm = TRUE), digits = 4),
                    format(max(dl, na.rm = TRUE), digits = 4))
    }
    rows[[p]] <- data.frame(
      path = p, cases = length(unique(oo$id)), draws = nrow(oo),
      fire_draws = if (is.null(fired)) 0L else dk(fired),
      fire_calls = if (is.null(fired)) 0L else nrow(fired),
      act_draws = if (is.null(acted)) 0L else dk(acted),
      gain_max = if (any(is.finite(gn))) max(gn[is.finite(gn)]) else NA,
      off_calls = if (is.null(co) || !nrow(co)) 0L else
        sum(as.integer(co$calls)),
      outcomes_on = tb(oo$outcome_on), outcomes_off = tb(oo$outcome_off),
      draws_outcome_changed = sum(ch, na.rm = TRUE),
      gap_off_minus_on_max = if (any(is.finite(gd))) max(gd[is.finite(gd)])
        else NA,
      unscored_cases = fi,
      off = paste(deparse(po_tab[[p]]$off, width.cutoff = 500L),
                  collapse = " "),
      why = po_tab[[p]]$why, stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  fc_write_tsv(tab, file.path(out, "pathoff-table.tsv"))
  cat("| path | cases | draws | fired (draws/calls) | acted draws | max gain |",
      "off calls | outcomes on | outcomes off | changed | max gap off - on |\n")
  cat("|---|---|---|---|---|---|---|---|---|---|---|\n")
  for (i in seq_len(nrow(tab))) {
    r <- tab[i, ]
    cat(sprintf("| %s | %d | %d | %d/%d | %d | %s | %d | %s | %s | %d | %s |\n",
                r$path, r$cases, r$draws, r$fire_draws, r$fire_calls,
                r$act_draws, format(r$gain_max, digits = 3), r$off_calls,
                r$outcomes_on, r$outcomes_off, r$draws_outcome_changed,
                format(r$gap_off_minus_on_max, digits = 3)))
  }
  for (i in seq_len(nrow(tab))) {
    if (nzchar(tab$unscored_cases[i])) {
      cat("unscored,", tab$path[i], "-", tab$unscored_cases[i], "\n")
    }
  }
  cat("PATHOFF TABLE DONE", nrow(tab), "paths of", length(po_tab), "\n")
  quit(save = "no")
}

fc_setup(lib)
ns <- asNamespace("frmtmb")
paths <- if (identical(which_paths, "all")) names(po_tab) else
  strsplit(which_paths, ",", fixed = TRUE)[[1]]
bad <- setdiff(paths, names(po_tab))
if (length(bad)) stop("no such path in po_tab: ", paste(bad, collapse = ", "))

# ------------------------------------------------------------ the tracer
po_env <- new.env()
po_reset <- function() {
  po_env$stack <- list()
  po_env$ev <- list()
  po_env$off <- list()
  po_env$fi <- list()
}
po_reset()

# the case and draw of the user's frm() call (run.R's `cs$fit(d)`), or
# NULL outside it: the dry-run tape is `cs$fit(d, dry_run = ...)`, and
# summary() and diagnose() are called on the fit
po_draw <- function() {
  user <- FALSE
  for (cl in sys.calls()) {
    if (is.call(cl) && length(cl) == 2L && identical(cl[[1]], quote(cs$fit)) &&
          identical(cl[[2]], quote(d))) {
      user <- TRUE
      break
    }
  }
  if (!user) return(NULL)
  for (fr in rev(sys.frames())) {
    if (exists("cs", envir = fr, inherits = FALSE) &&
          exists("k", envir = fr, inherits = FALSE) &&
          exists("ref", envir = fr, inherits = FALSE)) {
      return(list(id = get("cs", envir = fr)$id, k = get("k", envir = fr)))
    }
  }
  NULL
}

# From lane dstarts (dev/dstarts-1b-lib.R): an argument is read on entry
# only when reading it cannot run code, a value or a promise of a symbol
# or of a `$` / `[[` extraction. A promise of a call
# (elf_scan_late(gp_end_warn(nl_fit_probed(...)))) would run the whole fit
# inside the tracer, where R turns tracing off.
po_safe_arg <- function(nm, env) {
  if (!exists(nm, envir = env, inherits = FALSE)) return(FALSE)
  ex <- do.call(substitute, list(as.name(nm), env))
  !is.language(ex) || is.name(ex) ||
    (is.call(ex) && as.character(ex[[1]])[1] %in% c("$", "[["))
}
po_point_in <- function(env) {
  for (nm in c("opt", "res")) {
    if (po_safe_arg(nm, env)) {
      v <- tryCatch(get(nm, envir = env), error = function(e) NULL)
      if (is.list(v) && is.numeric(v$par))
        return(list(par = as.numeric(v$par), f = v$objective %||% NA,
                    code = v$convergence %||% NA))
    }
  }
  if (po_safe_arg("fit", env)) {
    v <- tryCatch(get("fit", envir = env), error = function(e) NULL)
    if (inherits(v, "frmtmb_fit") && is.numeric(v$opt$par))
      return(list(par = as.numeric(v$opt$par), f = v$opt$objective %||% NA,
                  code = v$opt$convergence %||% NA))
  }
  NULL
}
po_point_out <- function(rv) {
  if (is.null(rv)) return(NULL)
  if (inherits(rv, "frmtmb_fit")) return(list(par = as.numeric(rv$opt$par),
                                              f = rv$opt$objective %||% NA))
  if (is.list(rv)) {
    if (is.numeric(rv$par)) return(list(par = as.numeric(rv$par),
                                        f = rv$objective %||% NA))
    if (is.list(rv$opt) && is.numeric(rv$opt$par))
      return(list(par = as.numeric(rv$opt$par), f = rv$opt$objective %||% NA))
  }
  NULL
}

.po_enter <- function(key, env) {
  e <- po_env
  fin <- NA
  if (!is.null(po_tab[[key]]$fin) && po_safe_arg("fit", env)) {
    fin <- tryCatch(po_tab[[key]]$fin(env), error = function(err) NA)
  }
  inp <- if (key %in% names(po_tab))
    tryCatch(po_point_in(env), error = function(err) NULL)
  e$stack[[length(e$stack) + 1L]] <- list(key = key, inp = inp, fin = fin,
                                         kid = list())
  invisible()
}
.po_exit <- function(key, rv) {
  e <- po_env
  n <- length(e$stack)
  if (!n || !identical(e$stack[[n]]$key, key)) return(invisible())
  fr <- e$stack[[n]]
  e$stack[[n]] <- NULL
  if (n > 1L) {
    # what this callee returned, for its caller's trigger
    pk <- e$stack[[n - 1L]]$kid[[key]] %||% list(n = 0L, some = FALSE,
                                                 nl = FALSE, best = FALSE)
    pk$n <- pk$n + 1L
    pk$some <- pk$some || (!is.null(rv) && length(rv) > 0L)
    pk$nl <- pk$nl || isTRUE(tryCatch(rv$nl, error = function(err) NULL))
    pk$best <- pk$best ||
      !is.null(tryCatch(rv$best, error = function(err) NULL))
    e$stack[[n - 1L]]$kid[[key]] <- pk
  }
  tb <- po_tab[[key]]
  if (is.null(tb)) return(invisible())
  dr <- po_draw()
  if (is.null(dr)) return(invisible())
  fired <- isTRUE(tryCatch(tb$fire(fr, rv), error = function(err) NA))
  acted <- isTRUE(tryCatch(tb$act(rv, fr$inp), error = function(err) NA)) ||
    (!is.null(tb$act_fr) &&
       isTRUE(tryCatch(tb$act_fr(fr, rv), error = function(err) NA)))
  po <- tryCatch(po_point_out(rv), error = function(err) NULL)
  gain <- suppressWarnings(as.numeric(fr$inp$f %||% NA) -
                             as.numeric(po$f %||% NA))
  if (length(gain) != 1L) gain <- NA_real_
  e$ev[[length(e$ev) + 1L]] <- data.frame(
    id = dr$id, k = dr$k, path = key, fired = fired, acted = acted,
    gain = if (acted) gain else NA_real_, stringsAsFactors = FALSE)
  invisible()
}

# frm()'s exit on a case of po_fitinfo: the outermost call exits last, so
# the last record of a draw is the fit run.R scores
.po_fit_exit <- function(rv) {
  if (!inherits(rv, "frmtmb_fit")) return(invisible())
  dr <- po_draw()
  if (is.null(dr) || is.null(po_fitinfo[[dr$id]])) return(invisible())
  x <- tryCatch(po_fitinfo[[dr$id]](rv), error = function(err) {
    list(loglik = NA_real_, step = paste("ERROR", conditionMessage(err)))
  })
  po_env$fi[[paste(dr$id, dr$k)]] <- data.frame(
    id = dr$id, k = dr$k, loglik = x$loglik, step = x$step,
    stringsAsFactors = FALSE)
  invisible()
}
po_fit_traced <- FALSE
po_fit_trace <- function(ids) {
  if (!any(ids %in% names(po_fitinfo))) return(invisible())
  po_fit_traced <<- tryCatch({
    # the cases call the exported frm() (package:frmtmb), which a trace
    # in the namespace does not reach
    suppressMessages(trace("frm", where = as.environment("package:frmtmb"),
                           print = FALSE,
                           exit = quote(.po_fit_exit(returnValue(NULL)))))
    TRUE
  }, error = function(e) FALSE)
}
po_fit_untrace <- function() {
  if (po_fit_traced) {
    suppressMessages(untrace("frm", where = as.environment("package:frmtmb")))
  }
  po_fit_traced <<- FALSE
}

po_traced <- character(0)
po_trace_install <- function() {
  for (nm in c(names(po_tab), po_kids)) {
    if (!exists(nm, envir = ns, inherits = FALSE)) next
    ok <- tryCatch({
      suppressMessages(trace(nm, where = ns, print = FALSE,
        tracer = bquote(.po_enter(.(nm), environment())),
        exit = bquote(.po_exit(.(nm), returnValue(NULL)))))
      TRUE
    }, error = function(e) FALSE)
    if (ok) po_traced <<- c(po_traced, nm)
  }
}
po_trace_remove <- function() {
  for (nm in po_traced) suppressMessages(untrace(nm, where = ns))
  po_traced <<- character(0)
}

# the off body, with a count of its calls inside the user's frm()
po_hit <- function(nm) {
  dr <- po_draw()
  if (is.null(dr)) return(invisible())
  po_env$off[[length(po_env$off) + 1L]] <- data.frame(
    id = dr$id, k = dr$k, fn = nm, stringsAsFactors = FALSE)
  invisible()
}
po_saved <- new.env()
po_switch_off <- function(p) {
  f <- get(p, envir = ns)
  assign(p, f, envir = po_saved)
  g <- f
  body(g) <- bquote({
    .(po_hit)(.(p))
    .(po_tab[[p]]$off)
  })
  unlockBinding(p, ns)
  assign(p, g, envir = ns)
  lockBinding(p, ns)
}
po_switch_on <- function() {
  for (p in ls(po_saved)) {
    unlockBinding(p, ns)
    assign(p, get(p, envir = po_saved), envir = ns)
    lockBinding(p, ns)
  }
  rm(list = ls(po_saved), envir = po_saved)
}

run_arm <- function(od, ids) {
  unlink(file.path(od, "rows"), recursive = TRUE)
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  # run.R reads its arguments with commandArgs(TRUE); this one is found
  # first in the global environment, where source() evaluates run.R. Its
  # own trace is off ("0"): this script's replaces it
  assign("commandArgs", function(trailingOnly = FALSE) c(lib, od, ids, "0"),
         envir = globalenv())
  on.exit(rm("commandArgs", envir = globalenv()), add = TRUE)
  source("dev/fitcorpus/run.R", local = new.env(parent = globalenv()))
  fc_read_tsv(file.path(od, "results.tsv"))
}

bind <- function(l, cols) {
  if (!length(l)) {
    return(as.data.frame(setNames(replicate(length(cols), character(0),
                                            simplify = FALSE), cols)))
  }
  do.call(rbind, l)
}

for (p in paths) {
  if (!exists(p, envir = ns, inherits = FALSE)) {
    cat("PATHOFF SKIP", p, ": not in this build\n")
    next
  }
  pd <- file.path(out, p)
  dir.create(pd, showWarnings = FALSE, recursive = TRUE)
  ids <- paste(po_tab[[p]]$cases, collapse = ",")
  cat("== path", p, "cases", ids, "\n")
  cat("   off:", deparse(po_tab[[p]]$off, width.cutoff = 500L), "\n")
  po_reset()
  po_trace_install()
  po_fit_trace(po_tab[[p]]$cases)
  if (po_fit_traced) cat("   frm() traced for the fit-info cases\n")
  cat("== arm on, traced", length(po_traced), "functions\n")
  on <- tryCatch(run_arm(file.path(pd, "on"), ids),
                 finally = { po_trace_remove(); po_fit_untrace() })
  ev <- bind(po_env$ev, c("id", "k", "path", "fired", "acted", "gain"))
  fc_write_tsv(ev, file.path(pd, "events-on.tsv"))
  fi_on <- bind(unname(po_env$fi), c("id", "k", "loglik", "step"))
  po_reset()
  po_switch_off(p)
  po_fit_trace(po_tab[[p]]$cases)
  if (po_fit_traced) cat("   frm() traced for the fit-info cases\n")
  cat("== arm off\n")
  off <- tryCatch(run_arm(file.path(pd, "off"), ids),
                  finally = { po_switch_on(); po_fit_untrace() })
  fi_off <- bind(unname(po_env$fi), c("id", "k", "loglik", "step"))
  co <- bind(po_env$off, c("id", "k", "fn"))
  if (nrow(co)) {
    co <- stats::aggregate(list(calls = rep(1L, nrow(co))),
                           by = list(id = co$id, k = co$k, fn = co$fn),
                           FUN = sum)
  } else {
    co <- data.frame(id = character(0), k = character(0), fn = character(0),
                     calls = integer(0))
  }
  fc_write_tsv(co, file.path(pd, "calls-off.tsv"))

  m <- merge(on[c("id", "k", "outcome", "gap", "wcls")],
             off[c("id", "k", "outcome", "gap", "wcls")],
             by = c("id", "k"), suffixes = c("_on", "_off"))
  m <- m[order(m$id, as.integer(m$k)), ]
  mine <- ev[ev$path == p, ]
  fd <- unique(paste(mine$id[as.logical(mine$fired)],
                     mine$k[as.logical(mine$fired)]))
  ad <- unique(paste(mine$id[as.logical(mine$acted)],
                     mine$k[as.logical(mine$acted)]))
  m$fired <- paste(m$id, m$k) %in% fd
  m$acted <- paste(m$id, m$k) %in% ad
  if (nrow(fi_on) || nrow(fi_off)) {
    fi_on$k <- as.character(fi_on$k)
    fi_off$k <- as.character(fi_off$k)
    m$k <- as.character(m$k)
    fi <- merge(fi_on, fi_off, by = c("id", "k"), all = TRUE,
                suffixes = c("_on", "_off"))
    m <- merge(m, fi, by = c("id", "k"), all.x = TRUE)
    m <- m[order(m$id, as.integer(m$k)), ]
  }
  fc_write_tsv(m, file.path(pd, "onoff.tsv"))
  cat("\nid k fired acted outcome_on gap_on | outcome_off gap_off\n")
  for (i in seq_len(nrow(m))) {
    cat(sprintf("%s %s %s %s %s %.6g | %s %.6g\n", m$id[i], m$k[i],
                m$fired[i], m$acted[i], m$outcome_on[i],
                as.numeric(m$gap_on[i]), m$outcome_off[i],
                as.numeric(m$gap_off[i])))
  }
  f <- function(v) {
    t <- table(v)
    paste(names(t), t, sep = "=", collapse = " ")
  }
  if ("loglik_on" %in% names(m)) {
    cat("\nid k logLik_on step_on | logLik_off step_off (step: components that are step functions)\n")
    for (i in seq_len(nrow(m))) {
      if (is.na(m$loglik_on[i]) && is.na(m$loglik_off[i])) next
      cat(sprintf("%s %s %.10g [%s] | %.10g [%s]\n", m$id[i], m$k[i],
                  as.numeric(m$loglik_on[i]), m$step_on[i],
                  as.numeric(m$loglik_off[i]), m$step_off[i]))
    }
  }
  cat("\nper case: fired draws, acted draws; outcomes on / off\n")
  for (id in unique(m$id)) {
    x <- m[m$id == id, ]
    cat(sprintf("%-24s fired %2d acted %2d on: %-30s off: %s\n", id,
                sum(x$fired), sum(x$acted), f(x$outcome_on),
                f(x$outcome_off)))
  }
  cat("PATHOFF DONE", p, length(unique(m$id)), "cases,", nrow(m), "draws;",
      "fired on", length(fd), "draws,", sum(as.logical(mine$fired)),
      "calls; acted on", length(ad), "draws; outcome changed on",
      sum(m$outcome_on != m$outcome_off), "draws\n")
}
cat("PATHOFF ALL DONE", paste(paths, collapse = ","), "\n")
