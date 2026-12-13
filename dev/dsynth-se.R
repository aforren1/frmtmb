# Lane dsynth (design round d089): the SE verdict without the
# convergence switch.
#
#   Rscript dev/dsynth-se.R <case-id> <draws, comma-separated>
# Run from this lane's worktree root; writes dev/dsynth-out/se/<id>.tsv.
#
# 0.88.0 skips the fit-time SE analysis whenever check_convergence()
# raised a warning (fit$cache$se_explained = "convergence", R/fit.R
# 2228-2231), and sdr_rescue_hessian() then keeps sdreport()'s inverse
# (lane dcert: 72 of 120 SE-wrong DEFECT draws). This script asks what
# the package's own analysis says when it is not skipped. Per draw:
#   1. frm() as the case calls it, then summary() and the package's SEs
#      (fc_pkg_se()), as run.R does; the baseline's scoring of those SEs
#      is redone here (se_rel, se_lost_wrong, se_finite_wrong) so the
#      row checks itself against data/baseline-088.tsv.
#   2. The package's own fit-time analysis, built if it waited or was
#      skipped: se_fit_analysis(fit, force = TRUE) (the cached analysis
#      where the fit made one). Its `shown` covariance (lost rows NaN)
#      gives the outer SEs; inner coefficients of a REML or profile fit
#      keep the package's SEs. Its lost reasons are recorded.
#   3. Those SEs scored against the reference by run.R's own rule.
# No package code is changed: the script calls the package's functions
# on the returned fit.
a <- commandArgs(TRUE)
id <- a[1]
draws <- as.integer(strsplit(a[2], ",", fixed = TRUE)[[1]])
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
out <- file.path(ds_tree, "dev", "dsynth-out", "se")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
ref <- read_ref(id)
tab <- ref$tab
se_col <- if (!is.null(tab$se_use)) tab$se_use else tab$se_ref
se_ref <- stats::setNames(suppressWarnings(as.numeric(se_col)), tab$key)
score <- function(se) {
  kk <- intersect(names(se), names(se_ref))
  kk <- kk[!is.na(se_ref[kk])]
  sp <- se[kk]; sf <- se_ref[kk]
  lost <- !is.finite(sp)
  both <- is.finite(sp) & is.finite(sf) & sf > 0
  list(n = length(kk),
       se_rel = if (any(both)) max(abs(sp[both] / sf[both] - 1)) else NA_real_,
       worst = if (any(both)) kk[both][which.max(abs(sp[both] / sf[both] - 1))]
         else "",
       lost_wrong = paste(kk[lost & is.finite(sf)], collapse = ";"),
       finite_wrong = paste(kk[!lost & is.infinite(sf)], collapse = ";"))
}
se_wrong <- function(s) {
  nzchar(s$lost_wrong) || nzchar(s$finite_wrong) ||
    (is.finite(s$se_rel) && s$se_rel > fc_thr$se_rel)
}
rows <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  b <- ds_base(id, k)
  cap <- fc_capture(cs$fit(d))
  fit <- cap$value
  r <- list(id = id, kind = cs$kind, k = k,
            base_outcome = if (nrow(b)) b$outcome else NA,
            base_warned = if (nrow(b)) b$warned else NA,
            base_gap = if (nrow(b)) b$gap else NA)
  if (inherits(fit, "error")) {
    r$status <- "refused"
  } else {
    r$status <- "fit"
    cap2 <- fc_capture({ s <- summary(fit); fc_pkg_se(fit) })
    se_pkg <- if (inherits(cap2$value, "error")) NULL else cap2$value
    r$se_explained <- as.character(fit$cache$se_explained %||% "")
    r$conv_classes <- paste(fit$cache$conv_classes %||% "", collapse = ";")
    keys <- fc_outer_keys(fit)
    s0 <- if (!is.null(se_pkg)) score(se_pkg) else NULL
    r$pkg_se_rel <- s0$se_rel %||% NA
    r$pkg_lost_wrong <- s0$lost_wrong %||% ""
    r$pkg_finite_wrong <- s0$finite_wrong %||% ""
    r$pkg_se_wrong <- if (is.null(s0)) NA else se_wrong(s0)
    sdr <- fit$cache$sdr
    r$pkg_lost <- if (length(sdr$se_lost)) paste(paste0(names(sdr$se_lost),
      ":", sdr$se_lost), collapse = ";") else ""
    had <- !is.null(fit$cache$se_fit_an)
    x <- ds_tm(ds_ns$se_fit_analysis(fit, force = TRUE))
    an <- x$v
    r$an_cached <- had
    r$an_sec <- x$sec
    if (inherits(an, "error") || is.null(an)) {
      r$an_note <- if (inherits(an, "error"))
        ds_txt(conditionMessage(an)) else "no analysis"
    } else {
      r$an_tier <- an$tier
      r$an_lost <- if (length(an$lost)) paste(paste0(names(an$lost), ":",
        an$lost), collapse = ";") else ""
      sh <- an$shown
      if (is.matrix(sh) && nrow(sh) == length(keys)) {
        v <- diag(sh)
        se_an <- stats::setNames(ifelse(is.finite(v) & v >= 0, sqrt(v), NaN),
                                 keys)
        if (!is.null(se_pkg)) {
          extra <- setdiff(names(se_pkg), keys)
          se_an <- c(se_an, se_pkg[extra])
        }
        s1 <- score(se_an)
        r$an_n <- s1$n
        r$an_se_rel <- s1$se_rel
        r$an_worst <- s1$worst
        r$an_lost_wrong <- s1$lost_wrong
        r$an_finite_wrong <- s1$finite_wrong
        r$an_se_wrong <- se_wrong(s1)
      } else {
        r$an_note <- "shown has another layout"
      }
    }
  }
  rows[[length(rows) + 1L]] <- as.data.frame(lapply(r, function(v)
    if (is.null(v) || !length(v)) NA else v[1]), stringsAsFactors = FALSE)
  cat(sprintf("%s k=%d done\n", id, k))
}
all_cols <- unique(unlist(lapply(rows, names)))
rows <- lapply(rows, function(x) { for (cn in setdiff(all_cols, names(x)))
  x[[cn]] <- NA; x[all_cols] })
fc_write_tsv(do.call(rbind, rows), file.path(out, paste0(id, ".tsv")))
cat("DSYNTH SE CASE DONE", id, "\n")
