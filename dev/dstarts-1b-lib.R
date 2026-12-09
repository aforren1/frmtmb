# Lane dstarts, phase 1b: shared code of the join, decide and policy runs.
# It sources the fit corpus of lane dcorpus from a read-only copy
# (dev/dstarts-corpus-out/fitcorpus, copied from
# frmtmb-wt-dcorpus/dev/fitcorpus; baseline-088.tsv md5
# dd240fc1b6a966df7225f026dac7d761) and reuses its run_draw() and
# read_ref() from run.R unchanged, so a draw is classified exactly as the
# baseline classifies it.
#
# What it adds:
# - ds_trace_install(): traces the 54 paths of
#   dev/design-d089/dstarts-triage.tsv and 5 helpers (restart_result,
#   autoscale_decide, autoscale_starts_plans, autoscale_prefit_verdict,
#   stats::nlminb). Per call it records whether the path ACTED: it
#   returned a point other than the one it was given (opt$par, res$par,
#   fit$opt$par or obj$par on entry against the returned point), or a
#   path-specific signal (ds_special). The objective gain is recorded
#   where both values exist. Only calls inside the user's frm() are
#   counted (not summary(), diagnose() or the dry-run tape).
# - Warnings raised inside frm() are attributed to the innermost traced
#   path on the stack.
# - ds_disable(): replaces a path in the namespace by a body that returns
#   its input unchanged (ds_off), for the "decides" runs.
fc_dir <- "dev/dstarts-corpus-out/fitcorpus"
source(file.path(fc_dir, "lib.R"))
fc_root <- function() fc_dir
local({
  src <- parse(file.path(fc_dir, "run.R"), keep.source = FALSE)
  for (e in src) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% c("read_ref", "run_draw", "cols")) {
      eval(e, envir = globalenv())
    }
  }
})
refdir <- file.path(fc_dir, "data", "refs")
traced <- FALSE   # the corpus's own trace stays off; ours replaces it
base_rows <- fc_read_tsv(file.path(fc_dir, "data", "baseline-088.tsv"))

tri <- read.delim("dev/design-d089/dstarts-triage.tsv", stringsAsFactors = FALSE)
ds_paths <- tri$key[tri$role == "path"]
ds_group <- setNames(tri$group[tri$role == "path"], ds_paths)
ds_extra <- c("frmtmb::restart_result", "frmtmb::autoscale_decide",
              "frmtmb::autoscale_starts_plans",
              "frmtmb::autoscale_prefit_verdict", "stats::nlminb")
short <- function(k) sub("^frmtmb::", "", k)

ds_env <- new.env()
ds_reset <- function() {
  ds_env$on <- FALSE
  ds_env$stack <- list()
  ds_env$calls <- list(); ds_env$acted <- list(); ds_env$gain <- list()
  ds_env$sec <- list(); ds_env$warn <- character(0)
}
ds_reset()

# no point comparison: the path makes the point (the optimizer, a start
# builder, a whole route) or reports only
ds_na <- c("optimize_obj", "run_optimizer", "make_start", "start_ls_plan",
           "unit_theta_start", "nl_domain_start", "prior_start_inside",
           "prior_nl_starts", "frmtmb.latent::hmm_warn_symmetric_start",
           "quad_fit", "quad_nest_fit", "importance_fit", "autoscale_prefit",
           "autoscale_choose", "check_map_unbounded", "conv_headroom",
           "fit_end_checks", "nl_fit_off_saddle", "frechet_ridge_gain",
           "gev_xi_slope", "mixture_ord_degenerate_check", "mi_laplace_note",
           "gp_end_warn", "nlminb", "stats::nlminb", "frm_allfit",
           "frmtmb.latent::hmm_starts")

# An argument is read on entry only when reading it cannot run code: a
# value, or a promise of a symbol or of a `$` / `[[` extraction. A
# promise of a call (elf_scan_late(gp_end_warn(nl_fit_probed(...))))
# would run the whole fit inside the tracer, where R turns tracing off.
ds_safe_arg <- function(nm, env) {
  if (!exists(nm, envir = env, inherits = FALSE)) return(FALSE)
  ex <- do.call(substitute, list(as.name(nm), env))
  !is.language(ex) || is.name(ex) ||
    (is.call(ex) && as.character(ex[[1]])[1] %in% c("$", "[["))
}
ds_point_in <- function(env) {
  for (nm in c("opt", "res")) {
    if (ds_safe_arg(nm, env)) {
      v <- tryCatch(get(nm, envir = env), error = function(e) NULL)
      if (is.list(v) && is.numeric(v$par))
        return(list(par = as.numeric(v$par), f = v$objective %||% NA,
                    code = v$convergence %||% NA))
    }
  }
  if (ds_safe_arg("fit", env)) {
    v <- tryCatch(get("fit", envir = env), error = function(e) NULL)
    if (inherits(v, "frmtmb_fit") && is.numeric(v$opt$par))
      return(list(par = as.numeric(v$opt$par), f = v$opt$objective %||% NA,
                  code = v$opt$convergence %||% NA))
  }
  if (ds_safe_arg("obj", env)) {
    v <- tryCatch(get("obj", envir = env), error = function(e) NULL)
    if (is.list(v) && is.numeric(v$par))
      return(list(par = as.numeric(v$par), f = NA, code = NA))
  }
  NULL
}
ds_point_out <- function(rv) {
  if (is.null(rv)) return(NULL)
  if (inherits(rv, "frmtmb_fit")) return(list(par = as.numeric(rv$opt$par),
                                              f = rv$opt$objective %||% NA))
  if (is.list(rv)) {
    if (is.numeric(rv$par)) return(list(par = as.numeric(rv$par),
                                        f = rv$objective %||% NA))
    if (is.list(rv$opt) && is.numeric(rv$opt$par))
      return(list(par = as.numeric(rv$opt$par), f = rv$opt$objective %||% NA))
    if (inherits(rv$fit, "frmtmb_fit"))
      return(list(par = as.numeric(rv$fit$opt$par),
                  f = rv$fit$opt$objective %||% NA))
  }
  NULL
}
ds_special <- function(s, rv, inp) {
  switch(s,
    mixture_starts = isTRUE(rv$moved),
    autoscale_starts = isTRUE(attr(rv, "autoscale_start")),
    autoscale_prefit_verdict = identical(rv, "choose") || isTRUE(rv),
    autoscale_decide = !is.null(rv),
    autoscale_starts_plans = !is.null(rv),
    nonfinite_not_converged = !identical(rv$convergence, inp$code),
    elf_sawtooth_mark = !identical(rv$convergence, inp$code),
    elf_scan_late = !is.null(rv$opt$elf_scan$message),
    check_convergence = !isTRUE(inp$code == 0) && isTRUE(rv$at_max),
    fit_recovery_starts = length(rv) > 0,
    optimizer_from_best = !is.null(rv),
    nl_pole_escape = !is.null(rv$fit),
    nl_pole_escape_on = !is.null(rv$fit),
    elf_quad_attempt = !is.null(rv),
    nl_flat_message = !is.null(rv),
    nl_limit_message = !is.null(rv),
    NULL)
}

.ds_enter <- function(key, env) {
  e <- ds_env
  if (!isTRUE(e$on)) return(invisible())
  e$calls[[key]] <- (e$calls[[key]] %||% 0L) + 1L
  outer <- !any(vapply(e$stack, function(f) identical(f$key, key), NA))
  e$stack[[length(e$stack) + 1L]] <- list(key = key, t0 = proc.time()[[3]],
    inp = tryCatch(ds_point_in(env), error = function(err) NULL),
    outer = outer)
}
.ds_exit <- function(key, rv) {
  e <- ds_env
  if (!isTRUE(e$on) || !length(e$stack)) return(invisible())
  n <- length(e$stack)
  fr <- e$stack[[n]]
  if (!identical(fr$key, key)) return(invisible())  # not ours
  e$stack[[n]] <- NULL
  if (fr$outer) e$sec[[key]] <- (e$sec[[key]] %||% 0) +
    (proc.time()[[3]] - fr$t0)
  s <- short(key)
  sp <- tryCatch(ds_special(s, rv, fr$inp), error = function(err) NA)
  a <- if (!is.null(sp)) isTRUE(sp) else if (s %in% ds_na ||
                                             is.null(fr$inp)) NA else {
    po <- ds_point_out(rv)
    !is.null(po) && (length(po$par) != length(fr$inp$par) ||
                     any(po$par != fr$inp$par, na.rm = TRUE))
  }
  if (isTRUE(a)) {
    e$acted[[key]] <- (e$acted[[key]] %||% 0L) + 1L
    po <- tryCatch(ds_point_out(rv), error = function(err) NULL)
    g <- suppressWarnings(as.numeric(fr$inp$f) - as.numeric(po$f))
    if (length(g) == 1L && is.finite(g))
      e$gain[[key]] <- (e$gain[[key]] %||% 0) + g
  }
  invisible()
}

ds_trace_install <- function() {
  done <- character(0)
  for (key in c(ds_paths, ds_extra)) {
    pkg <- sub("::.*$", "", key); nm <- sub("^.*::", "", key)
    if (!pkg %in% loadedNamespaces()) next
    ns <- asNamespace(pkg)
    if (!exists(nm, envir = ns, inherits = FALSE)) next
    ok <- tryCatch({
      suppressMessages(trace(nm, where = ns, print = FALSE,
        tracer = bquote(.ds_enter(.(key), environment())),
        exit = bquote(.ds_exit(.(key), returnValue(NULL)))))
      TRUE
    }, error = function(e) FALSE)
    if (ok) done <- c(done, key)
  }
  done
}

# the user's frm() call only: dry runs, summary() and diagnose() are not
# counted; a warning is attributed to the innermost traced path
ds_wrap_fit <- function(cs) {
  f0 <- cs$fit
  cs$fit <- function(d, ...) {
    if ("dry_run" %in% names(list(...))) return(f0(d, ...))
    ds_env$on <- TRUE
    on.exit(ds_env$on <- FALSE, add = TRUE)
    withCallingHandlers(f0(d, ...), warning = function(w) {
      st <- ds_env$stack
      who <- if (length(st)) short(st[[length(st)]]$key) else "(none)"
      ds_env$warn <- c(ds_env$warn, paste0(who, ":", fc_cond_class(w)))
    })
  }
  cs
}

ds_trace_string <- function() {
  ks <- names(ds_env$calls)
  if (!length(ks)) return("")
  paste0(short(ks), "=", unlist(ds_env$calls[ks]), "/",
         vapply(ks, function(k) ds_env$acted[[k]] %||% 0L, 0L), "/",
         vapply(ks, function(k) formatC(ds_env$gain[[k]] %||% 0, format = "g",
                                        digits = 4), ""), "/",
         vapply(ks, function(k) formatC(ds_env$sec[[k]] %||% 0, format = "g",
                                        digits = 3), ""), collapse = ";")
}

# ---------------------------------------------------------------- disable
# The body each path gets when it is switched off: its input unchanged.
ds_off <- list(
  gp_second_descent = quote(opt), nl_basis_descent = quote(opt),
  escape_stationary = quote(opt), mo_search = quote(opt),
  newton_polish = quote(opt), prior_conflict_escape = quote(opt),
  natural_finish = quote(opt), open_end_rescue = quote(opt),
  gp_start_scan = quote(obj),
  sd_up_escape = quote(NULL), quad_sd_up_escape = quote(NULL),
  smooth_sd_refit = quote(NULL), nl_sign_probe = quote(NULL),
  nl_pole_escape = quote(NULL), nl_pole_escape_on = quote(NULL),
  mixture_starts = quote(NULL), ald_polish = quote(NULL),
  autoscale_route_b = quote(NULL),
  autoscale_decide = quote(NULL), autoscale_starts_plans = quote(NULL),
  nl_fit_off_saddle = quote(run(start, TRUE)),
  restart_result = quote(NULL),
  fit_recovery_starts = quote(list()),
  optimizer_from_best = quote(stop(e)),
  elf_quad_attempt = quote(NULL))
# a switch named in the decide table and the functions it replaces
ds_switch <- list(
  gp_second_descent = "gp_second_descent", nl_basis_descent = "nl_basis_descent",
  escape_stationary = "escape_stationary", mo_search = "mo_search",
  newton_polish = "newton_polish", prior_conflict_escape = "prior_conflict_escape",
  natural_finish = "natural_finish", open_end_rescue = "open_end_rescue",
  gp_start_scan = "gp_start_scan", sd_up_escape = "sd_up_escape",
  quad_sd_up_escape = "quad_sd_up_escape", smooth_sd_refit = "smooth_sd_refit",
  nl_sign_probe = "nl_sign_probe",
  nl_pole_escape = c("nl_pole_escape", "nl_pole_escape_on"),
  mixture_starts = "mixture_starts", ald_polish = "ald_polish",
  autoscale_route_b = "autoscale_route_b",
  autoscale = c("autoscale_decide", "autoscale_starts_plans"),
  autoscale_starts = "autoscale_starts_plans",
  nl_fit_off_saddle = "nl_fit_off_saddle",
  restart_loop = "restart_result",
  fit_recovery_starts = "fit_recovery_starts",
  optimizer_from_best = "optimizer_from_best",
  elf_quad_attempt = "elf_quad_attempt")
ds_saved <- new.env()
ds_disable <- function(sw) {
  ns <- asNamespace("frmtmb")
  for (nm in ds_switch[[sw]]) {
    f <- get(nm, envir = ns)
    if (is.null(ds_saved[[nm]])) assign(nm, f, envir = ds_saved)
    g <- f; body(g) <- ds_off[[nm]]
    utils::assignInNamespace(nm, g, ns = "frmtmb")
  }
}
ds_restore <- function() {
  for (nm in ls(ds_saved)) {
    utils::assignInNamespace(nm, get(nm, envir = ds_saved), ns = "frmtmb")
  }
  rm(list = ls(ds_saved), envir = ds_saved)
}

ds_row_df <- function(r) {
  x <- lapply(cols, function(cn) {
    v <- r[[cn]]
    if (is.null(v) || !length(v)) NA else v[1]
  })
  names(x) <- cols
  as.data.frame(x, stringsAsFactors = FALSE)
}
# one draw of one case, classified as run.R classifies it
ds_run <- function(cs, k, ref) {
  r <- tryCatch(run_draw(cs, k, ref), error = function(e) {
    list(id = cs$id, kind = cs$kind, k = k, status = "error",
         err_class = "harness", err_msg = substr(conditionMessage(e), 1, 200))
  })
  r$ref_settled <- if (is.null(ref)) NA else isTRUE(ref$meta$settled)
  r$no_max <- if (is.null(ref)) NA else isTRUE(ref$meta$no_max)
  r$value_settled <- if (is.null(ref)) NA else isTRUE(ref$meta$value_settled)
  r$se_settled <- if (is.null(ref)) NA else isTRUE(ref$meta$se_settled)
  r$se_scored <- if (is.null(ref)) NA else !isFALSE(ref$meta$se_scored)
  r$short_floor <- if (is.null(ref)) NA else
    as.numeric(ref$meta$short_floor %||% 0)
  r$outcome <- fc_classify(r)
  r
}
ds_base <- function(id, k) base_rows[base_rows$id == id & base_rows$k == k, ]
