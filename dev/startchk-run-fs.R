# Lane startchk: run.R of dev/startchk-corpus with every fit given
# frmtmb_control(starts = FC_STARTS) (set FC_STARTS). Opt-in evidence only.
# Fits every case of a subset on a library over its ulp draws and writes
# one row per case and draw.
#   Rscript dev/startchk-corpus/run.R <library> <out-dir> [subset] [trace]
# Run from the worktree root. <subset>: all (default), quick, DEFECT,
# CONTROL, or ids separated by commas. [trace]: 1 (default) traces the
# functions fc_trace_pattern matches; 0 does not.
# Each case writes <out-dir>/rows/<id>.tsv; at the end the rows of every
# case in <out-dir>/rows are bound into <out-dir>/results.tsv, so shards
# run in separate processes (dev/startchk-corpus/run-all.sh) merge the same way.
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
subset <- if (length(a) >= 3) a[3] else "all"
traced <- if (length(a) >= 4) a[4] != "0" else TRUE
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
cases <- fc_load_cases(subset)
dir.create(file.path(out, "rows"), showWarnings = FALSE, recursive = TRUE)
refdir <- file.path(fc_root(), "data", "refs")

read_ref <- function(id) {
  mf <- file.path(refdir, paste0(id, ".meta.tsv"))
  tf <- file.path(refdir, paste0(id, ".tsv"))
  if (!file.exists(mf) || !file.exists(tf)) return(NULL)
  meta <- fc_read_tsv(mf)
  tab <- fc_read_tsv(tf)
  list(meta = meta, tab = tab)
}

# one draw of one case
run_draw <- function(cs, k, ref) {
  d <- fc_draw_data(cs, k)
  invisible(gc(reset = TRUE))
  if (traced) fc_trace_reset()
  t0 <- as.numeric(Sys.time())
  # FC_STARTS=<k>: the case fitted with frmtmb_control(starts = k), the
  # opt-in evidence
  cap <- fc_capture(cs$fit(d, control = frmtmb_control(
    starts = as.integer(Sys.getenv("FC_STARTS")))))
  fit_sec <- as.numeric(Sys.time()) - t0
  trace_sec <- if (traced) fc_trace_env$outer_time else NA_real_
  trace_calls <- if (traced) fc_trace_summary() else ""
  fit <- cap$value
  row <- list(id = cs$id, kind = cs$kind, k = k, fit_sec = fit_sec,
              trace_sec = trace_sec)
  if (inherits(fit, "error")) {
    row$status <- if (inherits(fit, "frmtmb_error")) "refused" else "error"
    row$err_class <- fc_cond_class(fit)
    row$err_msg <- substr(conditionMessage(fit), 1, 200)
    row$mcls <- paste(unique(cap$mcls), collapse = ";")
    pol <- cap$wcls %in% fc_thr$policy_classes
    row$warned <- any(!pol)
    row$wcls <- paste(unique(cap$wcls[!pol]), collapse = ";")
    row$policy_wcls <- paste(unique(cap$wcls[pol]), collapse = ";")
  } else {
    row$status <- "fit"
    t1 <- as.numeric(Sys.time())
    # the standard errors as the user first meets them: summary() (a
    # check that waited for the first SE use reports here)
    cap2 <- fc_capture({
      s <- summary(fit)
      fc_pkg_se(fit)
    })
    post_sec <- as.numeric(Sys.time()) - t1
    se_pkg <- if (inherits(cap2$value, "error")) NULL else cap2$value
    capd <- fc_capture(diagnose(fit, quiet = TRUE))
    dg <- capd$value
    # policy classes (fc_thr$policy_classes) are said on every fit of a
    # family and are not a verdict on this fit: recorded apart
    wc <- c(cap$wcls, cap2$wcls)
    pol <- wc %in% fc_thr$policy_classes
    row$warned <- any(!pol)
    row$wcls <- paste(unique(wc[!pol]), collapse = ";")
    row$policy_wcls <- paste(unique(wc[pol]), collapse = ";")
    row$mcls <- paste(unique(c(cap$mcls, cap2$mcls)), collapse = ";")
    row$post_sec <- post_sec
    row$post_error <- if (inherits(cap2$value, "error"))
      substr(conditionMessage(cap2$value), 1, 200) else ""
    row$conv <- fit$opt$convergence
    # lane startchk: the start check's evidence, for its cost by part
    se_ <- fit$cert$evidence$starts
    row$starts_ev <- if (is.null(se_)) "" else sprintf(
      "k=%d;moved=%s;reach=%s;agree=%s;tape=%s;rej=%d;failed=%d;refit=%s;gain=%.6g;s_starts=%.4f;s_read=%.4f;s_refit=%.4f",
      se_$k, se_$moved, se_$reach, se_$agree, se_$tape, se_$rejected,
      se_$failed, se_$refit, se_$gain, se_$seconds[["starts"]],
      se_$seconds[["read"]], se_$seconds[["refit"]])
    row$cert_level <- fit$cert$level %||% ""
    row$cert_tier <- fit$cert$scope$tier %||% ""
    # per start: evaluations, the first within 1e-3 of the fit, code, s
    ru_ <- se_$runs
    row$starts_runs <- if (is.null(ru_)) "" else paste(apply(ru_, 1,
      function(r) sprintf("%d:%s:%s:%.3f", as.integer(r[1]),
                          if (is.na(r[2])) "-" else as.integer(r[2]),
                          if (is.na(r[3])) "-" else as.integer(r[3]), r[4])),
      collapse = "|")
    row$conv_msg <- substr(as.character(fit$opt$message %||% ""), 1, 80)
    row$diag <- if (inherits(dg, "error")) {
      paste("ERROR", substr(conditionMessage(dg), 1, 80))
    } else {
      sprintf("conv=%s;gproj=%.3g;headroom=%.3g;pd=%s;bad_se=%d;flat=%d;sep=%d",
              format(dg$convergence), dg$grad_proj %||% NA,
              dg$grad_headroom %||% NA, dg$pdHess, length(dg$bad_se),
              length(dg$flat), length(dg$separation))
    }
    row$diag_wcls <- paste(unique(capd$wcls), collapse = ";")
    keys <- fc_outer_keys(fit)
    p_fit <- as.numeric(fit$opt$par)
    fn <- fc_safe_fn(fit$obj)
    row$fn_fit <- fn(p_fit)
    if (!is.null(se_pkg)) {
      # every SE the fit reports, so a run can be scored again under
      # another rule without fitting
      row$se_pkg <- paste0(names(se_pkg), "=", sprintf("%.17g", se_pkg),
                           collapse = ";")
    }
    if (!is.null(ref) && isTRUE(ref$meta$no_max)) {
      # the gap to the supremum the case states, where it states one
      sup <- cs$ref$sup
      if (is.numeric(sup)) row$gap <- row$fn_fit - sup
    } else if (!is.null(ref) && is.list(cs$ref$twin)) {
      # the reference is on the case's own likelihood (ref$twin): the
      # maximum of this draw's data, polished from the reference point
      tw <- cs$ref$twin
      tfn <- tw$fn(d)
      ro <- ref$tab
      pr <- as.numeric(ro$p_ref)
      op <- tryCatch(stats::nlminb(pr, tfn, control = list(rel.tol = 1e-14,
        iter.max = 500)), error = function(e) NULL)
      row$fn_ref_k <- if (is.null(op)) tfn(pr) else min(op$objective, tfn(pr))
      row$gap <- row$fn_fit - row$fn_ref_k
      row$gap_tape <- "twin"
    } else if (!is.null(ref)) {
      tab <- ref$tab
      ro <- tab[tab$outer, ]
      if (identical(ro$key, keys)) {
        p_ref <- as.numeric(ro$p_ref)
        row$fn_ref_k <- fn(p_ref)
        row$gap <- row$fn_fit - row$fn_ref_k
        row$gap_user <- row$gap
        row$gap_tape <- "user"
        if (identical(ref$meta$tape, "centered")) {
          # the gap on the centered tape of this draw's fit, where the
          # values keep their digits (fc_centered()); a draw whose fit has
          # no centered tape is measured on the user's tape (gap_tape)
          cen <- fc_centered(fit)
          if (!is.null(cen)) {
            fc_c <- fc_safe_fn(cen$obj)
            row$gap <- fc_c(cen$pc) - fc_c(as.numeric(ro$p_ref_t))
            row$gap_tape <- "centered"
          } else {
            row$ref_note <- "no centered tape: gap on the user's tape"
          }
        }
        # the SEs settle.R settled (se_use; NA where not settled)
        se_col <- if (!is.null(tab$se_use)) tab$se_use else tab$se_ref
        se_ref <- stats::setNames(suppressWarnings(as.numeric(se_col)),
                                  tab$key)
        sr <- se_ref[keys]
        ok <- is.finite(sr) & sr > 0
        row$par_gap <- if (any(ok)) max(abs(p_fit[ok] - p_ref[ok]) / sr[ok]) else
          NA_real_
        if (!is.null(se_pkg)) {
          kk <- intersect(names(se_pkg), names(se_ref))
          kk <- kk[!is.na(se_ref[kk])]
          sp <- se_pkg[kk]
          sf <- se_ref[kk]
          lost <- !is.finite(sp)
          both <- is.finite(sp) & is.finite(sf) & sf > 0
          row$se_keys_scored <- length(kk)
          row$se_rel <- if (any(both)) max(abs(sp[both] / sf[both] - 1)) else
            NA_real_
          row$se_worst <- if (any(both)) kk[both][which.max(abs(sp[both] /
            sf[both] - 1))] else ""
          row$se_lost <- paste(kk[lost], collapse = ";")
          row$se_lost_wrong <- paste(kk[lost & is.finite(sf)], collapse = ";")
          row$se_finite_wrong <- paste(kk[!lost & is.infinite(sf)],
                                       collapse = ";")
          row$se_lost_right <- sum(lost & is.infinite(sf))
        }
      } else {
        row$ref_note <- "parameter layout differs from the reference"
      }
    }
    if (k == 0) {
      # the core cost on the first draw: the same call's unfitted
      # objective, one nlminb run from its start and TMB's sdreport,
      # with none of the package's starts, escapes or checks
      tb <- as.numeric(Sys.time())
      cb <- fc_capture(cs$fit(d, dry_run = "objective"))
      tape_sec <- as.numeric(Sys.time()) - tb
      if (!inherits(cb$value, "error") && !is.null(cb$value$obj)) {
        ob <- cb$value$obj
        tb <- as.numeric(Sys.time())
        op <- tryCatch(suppressWarnings(stats::nlminb(ob$par, ob$fn, ob$gr,
          control = list(iter.max = 1000, eval.max = 1000))),
          error = function(e) NULL)
        opt_sec <- as.numeric(Sys.time()) - tb
        tb <- as.numeric(Sys.time())
        if (!is.null(op)) tryCatch(suppressWarnings(RTMB::sdreport(ob,
          par.fixed = op$par)), error = function(e) NULL)
        sdr_sec <- as.numeric(Sys.time()) - tb
        row$core_sec <- tape_sec + opt_sec + sdr_sec
        if (!is.null(op) && !is.null(row$fn_ref_k)) {
          row$bare_gap <- fc_safe_fn(ob)(op$par) - row$fn_ref_k
        }
      }
    }
  }
  row$trace_calls <- trace_calls
  row$r_heap_mb <- sum(gc()[, 6])
  row$peak_wset_mb <- fc_peak_mb()
  row
}

cols <- c("id", "kind", "k", "status", "outcome", "gap", "gap_tape", "gap_user",
          "no_max",
          "par_gap", "se_rel",
          "se_worst", "se_lost", "se_lost_wrong", "se_finite_wrong",
          "se_lost_right", "se_keys_scored", "warned", "wcls", "policy_wcls",
          "mcls", "err_class", "err_msg",
          "conv", "conv_msg", "diag", "diag_wcls", "fn_fit", "fn_ref_k",
          "ref_settled", "value_settled", "se_settled", "se_scored",
          "short_floor", "ref_beaten", "ref_note", "fit_sec", "post_sec",
          "trace_sec", "trace_share", "core_sec", "bare_gap", "r_heap_mb",
          "peak_wset_mb",
          "post_error", "se_pkg", "trace_calls", "mechanism", "family_group",
          "extension", "re", "method", "frmtmb", "starts_ev", "cert_level", "cert_tier",
          "starts_runs")

# the extensions the cases attach are loaded first, so their functions
# are traced too
for (p in unique(unlist(lapply(cases, `[[`, "packages")))) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
if (traced) {
  tr <- fc_trace_install()
  cat("traced", length(tr), "functions\n")
  writeLines(tr, file.path(out, "traced-functions.txt"))
}

for (cs in cases) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  ref <- read_ref(cs$id)
  tcase <- as.numeric(Sys.time())
  nd <- cs$draws
  # FC_MAX_DRAWS caps the draws of a check run (case authoring); unset
  # in the baseline
  md <- suppressWarnings(as.integer(Sys.getenv("FC_MAX_DRAWS", "")))
  if (!is.na(md)) nd <- min(nd, md)
  rows <- lapply(seq_len(nd) - 1L, function(k) {
    r <- tryCatch(run_draw(cs, k, ref), error = function(e) {
      list(id = cs$id, kind = cs$kind, k = k, status = "error",
           err_class = "harness", err_msg = substr(conditionMessage(e), 1,
                                                   200))
    })
    r$ref_settled <- if (is.null(ref)) NA else isTRUE(ref$meta$settled)
    r$no_max <- if (is.null(ref)) NA else isTRUE(ref$meta$no_max)
    r$value_settled <- if (is.null(ref)) NA else
      isTRUE(ref$meta$value_settled)
    r$se_settled <- if (is.null(ref)) NA else isTRUE(ref$meta$se_settled)
    r$se_scored <- if (is.null(ref)) NA else !isFALSE(ref$meta$se_scored)
    r$short_floor <- if (is.null(ref)) NA else
      as.numeric(ref$meta$short_floor %||% 0)
    r
  })
  df <- do.call(rbind, lapply(rows, function(r) {
    r$outcome <- fc_classify(r)
    r$ref_beaten <- is.finite(r$gap %||% NA) && r$gap < -fc_thr$ref_beaten
    r$trace_share <- if (is.finite(r$trace_sec %||% NA) &&
                         is.finite(r$fit_sec %||% NA) && r$fit_sec > 0)
      r$trace_sec / r$fit_sec else NA_real_
    r$mechanism <- cs$mechanism %||% ""
    r$family_group <- cs$family_group %||% ""
    r$extension <- cs$extension %||% ""
    r$re <- cs$re %||% ""
    r$method <- cs$method %||% ""
    r$frmtmb <- as.character(utils::packageVersion("frmtmb"))
    x <- lapply(cols, function(cn) {
      v <- r[[cn]]
      if (is.null(v) || !length(v)) NA else v[1]
    })
    names(x) <- cols
    as.data.frame(x, stringsAsFactors = FALSE)
  }))
  for (j in c("gap", "gap_user", "fn_fit", "fn_ref_k")) {
    df[[j]] <- fc_num(df[[j]])
  }
  fc_write_tsv(df, file.path(out, "rows", paste0(cs$id, ".tsv")))
  tab <- table(df$outcome)
  cat(sprintf("%-40s %5.1f s  %s\n", cs$id, as.numeric(Sys.time()) - tcase,
              paste(names(tab), tab, sep = "=", collapse = " ")))
}

# bind every case's rows in the out-dir
fs <- list.files(file.path(out, "rows"), "[.]tsv$", full.names = TRUE)
all <- do.call(rbind, lapply(fs, function(f) {
  x <- fc_read_tsv(f)
  x[] <- lapply(x, as.character)
  x
}))
fc_write_tsv(all, file.path(out, "results.tsv"))
cat("RUN DONE", length(cases), "cases;", nrow(all), "rows in results.tsv\n")
