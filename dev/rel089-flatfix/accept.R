# rel089 flat fix: the flat corpus measurement (lane dcert's [CERT 6.4]
# draws) on the merged build with the fix (rellib-r30), with the merged
# build's function before the fix read on the same fit in the same
# process (dev/rel089-flatfix/cert-flat-before.R, sourced into an
# environment whose parent is the namespace; it is wired with no
# explained parameters, as cert_build() called it).
#   Rscript dev/rel089-flatfix/accept.R <case-id> <max-draws> <out-dir>
# Run from the release tree's root; reads dev/fitcorpus/ of this tree.
# Per draw: frm() (timed); the certificate's level, reasons and flat
# evidence (the wired verdict); the before-fix function's verdict; the
# standard errors of the parameters the flat verdict names.
a <- commandArgs(TRUE)
id <- a[1]
maxd <- as.integer(a[2])
out <- normalizePath(a[3], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    " pid", Sys.getpid(), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
sec <- function(expr) {
  t0 <- as.numeric(Sys.time())
  v <- tryCatch(expr, error = function(e) e)
  list(v = v, s = as.numeric(Sys.time()) - t0)
}
probe <- function(k) {
  d <- fc_draw_data(cs, k)
  x <- sec(fc_capture(cs$fit(d)))
  cap <- x$v
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, k = k, fit_sec = x$s,
            wcls = paste(cap$wcls, collapse = ";"),
            mcls = paste(cap$mcls, collapse = ";"))
  if (!inherits(fit, "frmtmb_fit")) {
    r$status <- "error"
    return(r)
  }
  r$status <- "fit"
  fl <- fit$cert$evidence$flat
  r$level <- fit$cert$level
  r$reasons <- paste(names(fit$cert$reasons), collapse = ";")
  r$new_run <- isTRUE(fl$run)
  r$new_ratio <- format(fl$ratio %||% NA_real_, digits = 17)
  r$new_flat <- isTRUE(fl$flat)
  r$new_coords <- fl$coords %||% NA_character_
  r$new_pars <- paste(fl$pars, collapse = ";")
  r$new_sec <- fl$seconds %||% NA_real_
  r$new_evals <- attr(fl, "evals") %||% NA_integer_
  r$new_se_first <- isTRUE(fl$se_first)
  ou <- attr(fl$pars, "outer")
  se <- tryCatch(sqrt(diag(ns$sdr_of(fit)$cov.fixed)), error = function(e) NULL)
  on <- ns$outer_par_names(fit)
  if (length(ou) && length(se) == length(on)) {
    r$new_pars_se_nan <- sum(!is.finite(se[on %in% ou]))
    r$other_se_finite <- sum(is.finite(se[!on %in% ou]))
    r$other_n <- sum(!on %in% ou)
  }
  o <- sec(old$cert_flat_check(fit))
  r$old_run <- isTRUE(o$v$run)
  r$old_ratio <- format(o$v$ratio %||% NA_real_, digits = 17)
  r$old_flat <- isTRUE(o$v$flat)
  r$old_pars <- paste(o$v$pars, collapse = ";")
  r$old_sec <- o$s
  r
}
cols <- c("id", "kind", "k", "status", "fit_sec", "wcls", "mcls", "level",
          "reasons", "new_run", "new_ratio", "new_flat", "new_coords",
          "new_pars", "new_sec", "new_evals", "new_se_first", "new_pars_se_nan", "other_se_finite",
          "other_n", "old_run", "old_ratio", "old_flat", "old_pars", "old_sec")
nd <- min(cs$draws, maxd)
rows <- lapply(seq_len(nd) - 1L, function(k) {
  r <- tryCatch(probe(k), error = function(e) {
    list(id = cs$id, kind = cs$kind, k = k, status = "harness",
         wcls = substr(conditionMessage(e), 1, 200))
  })
  x <- lapply(cols, function(cn) {
    v <- r[[cn]]
    if (is.null(v) || !length(v)) NA else v[1]
  })
  names(x) <- cols
  as.data.frame(x, stringsAsFactors = FALSE)
})
fc_write_tsv(do.call(rbind, rows), file.path(out, paste0(cs$id, ".tsv")))
cat("ACCEPT DONE", cs$id, nd, "draws\n")
