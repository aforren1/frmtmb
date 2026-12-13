# Lane dsynth (design round d089): shared code of the dsynth runs.
#
# It reads the fit corpus of lane dcorpus READ-ONLY from its worktree
# (frmtmb-wt-dcorpus/dev/fitcorpus: cases, lib.R, run.R, references and
# data/baseline-088.tsv), with that tree as the working directory for
# lib.R's relative paths, and writes only under this lane's worktree
# (absolute paths). It reuses run.R's read_ref() and `cols` unchanged,
# so a draw is read as the baseline reads it.
#
# Library: rellib-r29 (frmtmb 0.88.0 at bb39de74), read-only.
ds_tree <- "C:/Users/adf44/source/r/frmtmb-wt-dsynth"
ds_corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus"
setwd(ds_corpus)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
`%||%` <- function(a, b) if (is.null(a)) b else a
local({
  src <- parse("dev/fitcorpus/run.R", keep.source = FALSE)
  for (e in src) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% c("read_ref", "cols")) {
      eval(e, envir = globalenv())
    }
  }
})
refdir <- file.path(fc_root(), "data", "refs")
ds_base_rows <- fc_read_tsv(file.path(fc_root(), "data", "baseline-088.tsv"))
ds_base <- function(id, k) {
  ds_base_rows[ds_base_rows$id == id & as.integer(ds_base_rows$k) == k, ,
               drop = FALSE]
}
ds_ns <- asNamespace("frmtmb")
ds_tm <- function(expr) {
  t0 <- as.numeric(Sys.time())
  v <- tryCatch(expr, error = function(e) e)
  list(v = v, sec = as.numeric(Sys.time()) - t0)
}

# The start frm() builds with no user `start` (make_start(frame, NULL,
# prior entries), as fit_assembled() builds it): copied from lane
# dstarts's dev/dstarts-1b-policy-cold.R.
ds_cold_start <- function(u, ob) {
  pe <- if (length(u$prior)) tryCatch(ds_ns$resolve_prior_input(
    list(frame = u$frame, spec = u$spec), u$prior)$entries,
    error = function(e) NULL)
  tpl <- ds_ns$make_start(u$frame, NULL, pe)
  p <- ds_ns$outer_from_template(tpl, ob, u$frame)
  if (is.null(p) || length(p) != length(ob$par)) stop("no cold start")
  as.numeric(p)
}

# Lane dcert's local curvature readings at a point p of objective obj
# (dev/dcert-probe.R and dev/dcert-probe-abs.R, same formulas): the
# Hessian of fc_hess_ad() (AD without random effects, else the
# Richardson Jacobian of the AD gradient); `emr` the smallest eigenvalue
# of the unit-diagonal Hessian over its largest (-Inf when a diagonal is
# not positive, NA when no finite Hessian); in the optimizer's
# coordinates (H scaled by the fit's par_units, `u`), the smallest
# diagonal and the smallest eigenvalue. dcert's eig_flat6 is
# emr in [-1e-6, 1e-6); its abs_flat is hdiag < 1e-6 or eig_abs < 1e-6.
ds_curv <- function(obj, p, u = 1) {
  saved <- ds_ns$obj_state_save(obj)
  on.exit(ds_ns$obj_state_restore(obj, saved), add = TRUE)
  x <- ds_tm(fc_hess_ad(obj, p))
  out <- list(h_sec = x$sec, emr = NA_real_, hdiag = NA_real_,
              eig_abs = NA_real_, h_note = "")
  H <- if (is.matrix(x$v)) x$v else NULL
  if (is.null(H)) { out$h_note <- "no Hessian"; return(out) }
  if (!all(is.finite(H))) { out$h_note <- "Hessian not finite"; return(out) }
  if (all(diag(H) > 0)) {
    D <- sqrt(diag(H))
    S <- H / outer(D, D)
    e <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
    out$emr <- min(e) / max(abs(e))
  } else {
    out$emr <- -Inf
    out$h_note <- "a diagonal entry <= 0"
  }
  u <- rep_len(as.numeric(u), length(p))
  Hu <- H * outer(u, u)
  out$hdiag <- min(diag(Hu))
  out$eig_abs <- min(eigen((Hu + t(Hu)) / 2, symmetric = TRUE,
                           only.values = TRUE)$values)
  out
}

ds_txt <- function(x) gsub("[\t\r\n]+", " ", paste(substr(x, 1, 160),
                                                    collapse = " || "))
