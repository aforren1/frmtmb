# The boundary test of each reference (README "References"): a
# random-effect parameter (key theta:*) at least boundary_min units from 0
# on the optimizer scale is moved a further boundary_shift units away from
# 0 (an sd toward 0 or infinity, a correlation parameter toward its limit),
# every other parameter held, and the objective read again on the
# reference's tape. Where it changes by at most `reach`, the likelihood is
# flat toward the limit: the reference point is wherever the optimizer
# stopped on the way there, and the parameter's SE is infinite whatever a
# Hessian at that point reads (c-ber-crossed-b's theta_2 read 4049.89 by
# A and 4049.83 by B at a log sd near -10). Writes data/refs/<id>.bnd.tsv.
#   Rscript dev/fitcorpus/boundary.R <library> <subset>
# Run from the worktree root, after reference.R.
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
cases <- fc_load_cases(if (length(a) >= 2) a[2] else "all")
refdir <- file.path(fc_root(), "data", "refs")
for (cs in cases) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  mf <- file.path(refdir, paste0(cs$id, ".meta.tsv"))
  tf <- file.path(refdir, paste0(cs$id, ".tsv"))
  if (!file.exists(mf) || !file.exists(tf)) next
  meta <- fc_read_tsv(mf)
  if (isTRUE(meta$no_max) ||
        !isTRUE(meta$tape %in% c("user", "centered", "anchored"))) next
  tab <- fc_read_tsv(tf)
  tab <- tab[tab$outer %in% c(TRUE, "TRUE"), ]
  res <- tryCatch({
    d <- cs$data(cs$seed)
    if (identical(meta$tape, "centered")) {
      fit <- suppressWarnings(suppressMessages(cs$fit(d)))
      cen <- fc_centered(fit)
      obj <- cen$obj
      p <- as.numeric(tab$p_ref_t)
    } else if (identical(meta$tape, "anchored")) {
      obj <- fc_quad_obj(suppressWarnings(suppressMessages(cs$fit(d))))
      p <- as.numeric(tab$p_ref)
    } else {
      obj <- suppressWarnings(suppressMessages(
        cs$fit(d, dry_run = "objective")))$obj
      p <- as.numeric(tab$p_ref)
    }
    fn <- fc_safe_fn(obj)
    f0 <- fn(p)
    out <- data.frame(id = cs$id, key = tab$key, p = p, shift_diff = NA_real_,
                      at_limit = FALSE)
    for (i in grep("^theta:", tab$key)) {
      if (!is.finite(p[i]) || abs(p[i]) < fc_thr$boundary_min) next
      q <- p
      q[i] <- p[i] + sign(p[i]) * fc_thr$boundary_shift
      dlt <- fn(q) - f0
      # the reference value again: an inner solve from the moved point
      f0b <- fn(p)
      out$shift_diff[i] <- dlt
      out$at_limit[i] <- is.finite(dlt) && abs(dlt) <= fc_thr$reach &&
        abs(f0b - f0) <= fc_thr$ref_beaten
    }
    out
  }, error = function(e) {
    cat(sprintf("%-36s BOUNDARY ERROR %s\n", cs$id, conditionMessage(e)))
    NULL
  })
  if (is.null(res)) next
  res$p <- fc_num(res$p)
  fc_write_tsv(res, file.path(refdir, paste0(cs$id, ".bnd.tsv")))
  lim <- res$key[res$at_limit]
  cat(sprintf("%-36s tape %-8s at limit: %s\n", cs$id, meta$tape,
              if (length(lim)) paste(lim, collapse = ", ") else "none"))
}
cat("BOUNDARY DONE", length(cases), "cases\n")
