# Lane dcert (design round d089), phase 1b punch round 1: the curvature of
# each outer coordinate in ABSOLUTE units, which the unit-diagonal scaling
# of dev/dcert-probe.R hides (a coordinate with H_jj = 9.6e-7 reads a
# scaled diagonal of 1).
#
#   Rscript dev/dcert-probe-abs.R <case-id> <max-draws> <out-dir>
# Run from the worktree root; reads the corpus READ-ONLY (as
# dev/dcert-probe.R does) and writes <out-dir>/<case-id>.tsv.
#
# Per draw: refit, the outer Hessian H of fc_hess_ad() at the fit's point
# (the AD Hessian without random effects, else the Richardson Jacobian of
# the AD gradient), taken to the optimizer's coordinates (H_u = H u u',
# u = par_units), and
#   hdiag_min   the smallest diagonal of H_u
#   n_flat6     how many diagonals of H_u are below 1e-6
#   eig_abs_min the smallest eigenvalue of H_u
# The test "abs_flat" flags a draw with a diagonal of H_u below 1e-6, or a
# smallest eigenvalue of H_u below 1e-6 (dev/dcert-tests.R).

a <- commandArgs(TRUE)
id <- a[1]
maxd <- as.integer(a[2])
out <- normalizePath(a[3], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
`%||%` <- function(a, b) if (is.null(a)) b else a
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))

one <- function(k) {
  d <- fc_draw_data(cs, k)
  cap <- fc_capture(cs$fit(d))
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, k = k)
  if (inherits(fit, "error")) { r$status <- "error"; return(r) }
  r$status <- "fit"
  p <- as.numeric(fit$opt$par)
  np <- length(p)
  r$fn_fit <- format(fc_safe_fn(fit$obj)(p), digits = 17)
  if (!np) return(r)
  u <- rep_len(as.numeric(fit$par_units %||% 1), np)
  t0 <- as.numeric(Sys.time())
  H <- tryCatch(fc_hess_ad(fit$obj, p), error = function(e) NULL)
  r$h_sec <- as.numeric(Sys.time()) - t0
  if (is.null(H) || !all(is.finite(H))) { r$h_note <- "no finite H"; return(r) }
  Hu <- H * outer(u, u)
  dg <- diag(Hu)
  keys <- fc_outer_keys(fit)
  r$hdiag_min <- min(dg)
  r$hdiag_min_key <- keys[which.min(dg)]
  r$n_flat6 <- sum(dg < 1e-6)
  r$eig_abs_min <- min(eigen((Hu + t(Hu)) / 2, symmetric = TRUE,
                             only.values = TRUE)$values)
  r
}
cols <- c("id", "kind", "k", "status", "fn_fit", "h_sec", "h_note",
          "hdiag_min", "hdiag_min_key", "n_flat6", "eig_abs_min")
rows <- lapply(seq_len(min(cs$draws, maxd)) - 1L, function(k) {
  r <- tryCatch(one(k), error = function(e)
    list(id = cs$id, kind = cs$kind, k = k, status = "harness",
         h_note = substr(conditionMessage(e), 1, 120)))
  x <- lapply(cols, function(cn) { v <- r[[cn]]; if (is.null(v)) NA else v[1] })
  names(x) <- cols
  as.data.frame(x, stringsAsFactors = FALSE)
})
fc_write_tsv(do.call(rbind, rows), file.path(out, paste0(cs$id, ".tsv")))
cat("PROBE-ABS DONE", cs$id, "\n")
