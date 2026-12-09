# Reviewer, lane dcond phase 1b (d089). One case per process.
#   Rscript dev/dcond-rev-1b.R <id> <mode> <draws> <out.rds> [ctrl]
# modes:
#   start   rule_A and rule_B (the lane's arms, dev/dcond-rev-1b-arms.R =
#           verbatim copy of dev/dcond-join.R) from 0.88.0's own start
#           (fit$obj$par, the start the reported run was handed) on the
#           fit's tape, beside the lane's from the unfitted tape's start
#   draws   the five arms as the lane runs them, on the given draws
#   ablate  the package with one piece switched off (ctrl: "noauto" =
#           frmtmb_control(autoscale = FALSE), "nobasis" =
#           options(frmtmb.opt_basis = FALSE)), scored as run.R scores
#           0.88.0, on the given draws
#   ref     at the settled reference point: the package's own Hessian
#           (fit_outer_hessian) and the natural-step Hessian in par_units,
#           each eigenvalue against the objective's second differences
#           along its vector (largest step where three halvings agree to
#           2 percent)
args <- commandArgs(TRUE)
id <- args[1L]; mode <- args[2L]
draws <- as.integer(strsplit(args[3L], ",")[[1L]]); outf <- args[4L]
ctrl <- if (length(args) >= 5) args[5L] else ""
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
Sys.setenv(NOT_CRAN = "true")
source(file.path(corpus, "lib.R"))
fc_root <- function() corpus
fc_setup("C:/Users/adf44/source/r/rellib-r29")
source("dev/dcond-measure-lib.R")
source("dev/dcond-rev-1b-arms.R")
ns <- asNamespace("frmtmb")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cs <- fc_load_case(file.path(corpus, "cases", paste0(id, ".R")))
for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
ref <- list(meta = fc_read_tsv(file.path(corpus, "data", "refs", paste0(id, ".meta.tsv"))),
            tab = fc_read_tsv(file.path(corpus, "data", "refs", paste0(id, ".tsv"))))
m <- ref$meta
row <- list(value_settled = isTRUE(m$value_settled), se_settled = isTRUE(m$se_settled),
            no_max = isTRUE(m$no_max), ref_tape = m$tape,
            short_floor = as.numeric(m$short_floor %||% 0), se_scored = !isFALSE(m$se_scored))
ro <- ref$tab[ref$tab$outer, ]
pkg_score <- function(fit, cap) {
  cap2 <- fc_capture({ s <- summary(fit); fc_pkg_se(fit) })
  wc <- c(cap$wcls, cap2$wcls); pol <- wc %in% fc_thr$policy_classes
  r <- c(row, list(status = "fit", warned = any(!pol)))
  fn <- fc_safe_fn(fit$obj); p_ref <- as.numeric(ro$p_ref)
  r$gap <- fn(as.numeric(fit$opt$par)) - fn(p_ref)
  if (identical(m$tape, "centered")) {
    cen <- fc_centered(fit)
    if (!is.null(cen)) { fcn <- fc_safe_fn(cen$obj)
      r$gap <- fcn(cen$pc) - fcn(as.numeric(ro$p_ref_t)) }
  }
  se_pkg <- if (inherits(cap2$value, "error")) NULL else cap2$value
  se_col <- if (!is.null(ref$tab$se_use)) ref$tab$se_use else ref$tab$se_ref
  se_ref <- stats::setNames(suppressWarnings(as.numeric(se_col)), ref$tab$key)
  if (!is.null(se_pkg)) {
    kk <- intersect(names(se_pkg), names(se_ref)); kk <- kk[!is.na(se_ref[kk])]
    sp <- se_pkg[kk]; sf <- se_ref[kk]; lost <- !is.finite(sp)
    both <- is.finite(sp) & is.finite(sf) & sf > 0
    r$se_rel <- if (any(both)) max(abs(sp[both] / sf[both] - 1)) else NA
    r$se_lost_wrong <- paste(kk[lost & is.finite(sf)], collapse = ";")
    r$se_finite_wrong <- paste(kk[!lost & is.infinite(sf)], collapse = ";")
  }
  list(outcome = fc_classify(r), gap = r$gap, se_rel = r$se_rel %||% NA, warned = r$warned)
}
truth_obj <- function(fn, f0, p0, tv) {
  cf <- function(s) (fn(p0 + s * tv) + fn(p0 - s * tv) - 2 * f0) / s^2
  for (s in 10^seq(2, -7, by = -0.5)) {
    c1 <- tryCatch(cf(s), error = function(e) NA); c2 <- tryCatch(cf(s / 2), error = function(e) NA)
    c3 <- tryCatch(cf(s / 4), error = function(e) NA)
    if (all(is.finite(c(c1, c2, c3))) && abs(f0 - fn(p0 + s * tv)) > 1e-7 &&
        abs(c1 - c2) <= 0.02 * abs(c2) && abs(c2 - c3) <= 0.02 * abs(c3)) return(c3)
  }
  NA_real_
}
out <- list()
for (k in draws) {
  d <- fc_draw_data(cs, k)
  if (mode == "ablate") {
    if (ctrl == "nobasis") options(frmtmb.opt_basis = FALSE)
    cap <- if (ctrl == "noauto") fc_capture(cs$fit(d, control = frmtmb_control(autoscale = FALSE))) else
      fc_capture(cs$fit(d))
    options(frmtmb.opt_basis = NULL)
    fit <- cap$value
    if (inherits(fit, "error")) { out[[paste(k)]] <- list(outcome = "ERROR", msg = conditionMessage(fit)); next }
    sc <- pkg_score(fit, cap)
    sc$autoscaled <- isTRUE(fit$autoscaled); sc$basis <- !is.null(fit$obj$env$.frmtmb_opt_basis)
    sc$routeb <- !is.null(fit$opt$prefit_point)
    cat(sprintf("%s k %d ablate %s: %s gap %.3g se_rel %.3g | autoscaled %s basis %s routeb %s\n",
                id, k, ctrl, sc$outcome, sc$gap, sc$se_rel, sc$autoscaled, sc$basis, sc$routeb))
    out[[paste(k)]] <- sc
    next
  }
  cap <- fc_capture(cs$fit(d)); fit <- cap$value
  if (inherits(fit, "error")) { cat(id, k, "package error\n"); next }
  keys <- fc_outer_keys(fit)
  bd <- fc_bounds(fit, length(keys))
  if (mode == "ref") {
    p_ref <- stats::setNames(as.numeric(ro$p_ref), names(fit$opt$par))
    fr <- fit; fr$opt$par <- p_ref; fr$obj$fn(p_ref)
    est <- fr$obj$env$parList(p_ref)
    for (nm in intersect(names(fit$estimates), names(est)))
      if (length(est[[nm]]) == length(fit$estimates[[nm]])) {
        names(est[[nm]]) <- names(fit$estimates[[nm]]); fr$estimates[[nm]] <- est[[nm]] }
    bnd <- fit$cache$bounds; fr$cache <- new.env(parent = emptyenv()); fr$cache$bounds <- bnd
    fn <- function(p) as.numeric(fr$obj$fn(p)); gr <- function(p) as.numeric(fr$obj$gr(p))
    f0 <- fn(p_ref); np <- length(p_ref)
    cat(sprintf("%s at p_ref: max|grad| %.3g, fn %.10g\n", id, max(abs(gr(p_ref))), f0))
    h <- suppressWarnings(ns$fit_outer_hessian(fr))
    Hp <- h$Hq %||% h$H
    Tp <- if (!is.null(h$J)) h$J else if (!is.null(h$Hq)) diag(rep_len(fit$par_units %||% 1, np), np) else diag(1, np)
    u <- rep_len(fit$par_units %||% 1, np); Tu <- diag(u, np)
    Hu <- natH(gr, p_ref, Tu)
    for (nm in c("package", "units_natstep")) {
      H <- if (nm == "package") Hp else Hu; T <- if (nm == "package") Tp else Tu
      ev <- eigen((H + t(H)) / 2, symmetric = TRUE)
      tr <- vapply(seq_len(np), function(j) truth_obj(fn, f0, p_ref, drop(T %*% ev$vectors[, j])), 0)
      df <- data.frame(system = nm, k = seq_len(np), lambda = signif(ev$values, 4), truth = signif(tr, 4),
                       ok = abs(ev$values - tr) <= 0.25 * abs(tr))
      print(df, row.names = FALSE)
      out[[nm]] <- df
    }
    next
  }
  arms <- if (mode == "start") c("rule_A", "rule_B") else c("bare", "rule_A", "rule_B")
  cb <- fc_capture(cs$fit(d, dry_run = "objective")); ob <- cb$value$obj
  res <- list(k = k, base = NA)
  for (arm in arms) {
    a <- run_arm(arm, ob, as.numeric(ob$par), bd$lower, bd$upper)
    res[[arm]] <- as.character(score_arm(a))
  }
  if (mode == "start") {
    ps <- as.numeric(fit$obj$par)
    res$start_diff <- max(abs(ps - as.numeric(ob$par)))
    for (arm in arms) {
      a <- run_arm(arm, fit$obj, ps, bd$lower, bd$upper)
      oc <- score_arm(a)
      res[[paste0(arm, "_pkgstart")]] <- as.character(oc)
      res[[paste0(arm, "_pkgstart_gap")]] <- attr(oc, "gap") %||% NA
    }
  } else {
    pf <- as.numeric(fit$opt$par)
    for (arm in c("pkg_B", "pkg_SE")) res[[arm]] <- as.character(score_arm(run_arm(arm, fit$obj, pf, bd$lower, bd$upper)))
  }
  cat(id, "k", k, paste(names(res), unlist(lapply(res, function(x) if (is.numeric(x)) signif(x, 3) else x)),
                        sep = "=", collapse = " "), "\n")
  out[[paste(k)]] <- res
}
saveRDS(out, outf)
cat("DONE", id, mode, "\n")
