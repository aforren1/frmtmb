# Lane dcert (design round d089): every function of core and the
# extensions that computes, repairs, reads or reports a standard error,
# and every function of the convergence verdicts, with its route, size,
# first doc sentence, static callers and the conditions it raises.
#
# Run from the worktree root, after dev/dcert-classes-scan.R:
#   Rscript dev/dcert-functions.R
# Writes dev/design-d089/dcert-se-functions.tsv,
#        dev/dcert-out/functions-summary.txt, dev/dcert-out/optimizers.txt
#        and dev/dcert-out/se-reasons.txt (pasted into the findings).
#
# Completeness, by construction (punch round 1 replaced a name pattern):
#   (a) every top-level function, found by R's parser, of
#       R/se-check.R, R/se-reparam.R, R/joint-sparse.R and R/sandwich.R;
#   (b) every top-level function in R/ or extensions/*/R whose code
#       (comments removed) names a standard-error quantity: one of the
#       tokens in `se_tok` below (the lost-SE record, the covariance and
#       the joint covariance, sdreport and its fields, the Hessian the SE
#       check builds, the SE routines by prefix); a function that only
#       reads vcov(), se.fit or Est.Error is a reader, not listed;
#   (c) every exclusive helper: a function of the same package that is
#       called, and whose every caller is already a member, to a fixed
#       point (a helper that exists only to serve SE code);
#   (d) the convergence-verdict functions of `pick` (by name; they are
#       verdicts, not SE routes);
#   (e) two functions by hand (see `by_hand`), which take the covariance
#       as an argument and so escape (a) to (c).
# The script stops if a function gets no route, and checks that the 34
# functions the review named are all in.

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
root <- normalizePath(".", winslash = "/")
od <- file.path(root, "dev", "dcert-out")

whole <- c("R/se-check.R", "R/se-reparam.R", "R/joint-sparse.R",
           "R/sandwich.R")
se_tok <- paste0(
  "se_lost|se_null|se_fit_an|se_analysis|se_axis|se_deferred|se_explained|",
  "cov_fixed_prop|cov_fixed_raw|cov_fixed_root|cov[.]fixed|",
  "jointPrecision|diag[.]cov[.]random|par[.]random|pdHess|",
  "sdreport|sdr_of|sdr_joint_of|hessian_fixed|cov_from_hessian|",
  "fit_outer_hessian|fd_hessian|get_joint_cov|joint_cov|joint_root|",
  "warned_nonfinite_cov|sdr[$]|cov_fixed|",
  "se_boundary|se_edge|se_limit|se_tier")
pick <- paste0(
  "^(check_convergence|grad_verdict|grad_headroom|grad_warning_msg|",
  "grad_bound_active|bound_held_by_step|conv_.*|newton_room|headroom_.*|",
  "fit_outer_gr|fit_outer_box|obj_he_cached|",
  "ald_polish|ald_global_case|ald_.*_search|ald_cert.*|ald_cens_sep|",
  "ald_conv_clause|ald_local_message|",
  "elf_sawtooth_mark|elf_scan_late|elf_laplace_scan|",
  "diagnose.*|flat_pars|flat_par_.*|fit_has_nlpars|",
  "re_check_act|check_re_structure|fit_end_.*|fit_se_waits|",
  "discrete_loglik_warning|gp_end_.*|gp_basis_message|gp_stop_doubted|",
  "gp_exact_white.*|gp_white_dirs|",
  "nl_flat_message|nl_flat_warning|nl_stop_warning|",
  "latres_limit_.*|latres_laplace_report|latres_disp_report|",
  "check_map_unbounded|imp_ess_warning|",
  "quad_unsettled_warn|quad_unanchored_warn|quad_runoff_warn|",
  "quad_nest_check_bound|mi_laplace_note|hmm_starts)$")

# every top-level function of a file, from the parser
fns <- function(f) {
  ex <- parse(file.path(root, f), keep.source = TRUE)
  sr <- attr(ex, "srcref")
  x <- readLines(file.path(root, f), warn = FALSE)
  rows <- list()
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (!(is.call(e) && (identical(e[[1L]], as.name("<-")) ||
                         identical(e[[1L]], as.name("="))) &&
          is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function")))) {
      next
    }
    nm <- paste(deparse(e[[2L]]), collapse = "")
    l1 <- sr[[i]][1L]
    l2 <- sr[[i]][3L]
    code <- x[l1:l2]
    code <- sub("#.*$", "", code[!grepl("^[[:space:]]*#", code)])
    j <- l1 - 1L
    d <- character()
    while (j >= 1L && grepl("^#'", x[j])) { d <- c(x[j], d); j <- j - 1L }
    d <- sub("^#' ?", "", d)
    d <- d[!grepl("^@", d)]
    s <- trimws(paste(d, collapse = " "))
    m <- regmatches(s, regexpr("^.*?[.?!](\\s|$)", s, perl = TRUE))
    doc <- gsub("[\t\r\n]", " ", trimws(substr(if (length(m)) m else s,
                                               1L, 240L)))
    rows[[length(rows) + 1L]] <- list(
      file = f, line = l1, fn = nm, n_lines = l2 - l1 + 1L, doc = doc,
      code = paste(code, collapse = "\n"),
      calls = unique(all.names(e[[3L]])))
  }
  rows
}
allf <- sub(paste0(root, "/"), "",
            c(Sys.glob(file.path(root, "R", "*.R")),
              Sys.glob(file.path(root, "extensions", "*", "R", "*.R"))),
            fixed = TRUE)
rows <- unlist(lapply(allf, fns), recursive = FALSE)
A <- data.frame(file = vapply(rows, `[[`, "", "file"),
                line = vapply(rows, `[[`, 0L, "line"),
                fn = vapply(rows, `[[`, "", "fn"),
                n_lines = vapply(rows, `[[`, 0L, "n_lines"),
                doc = vapply(rows, `[[`, "", "doc"),
                stringsAsFactors = FALSE)
code <- vapply(rows, `[[`, "", "code")
calls <- lapply(rows, `[[`, "calls")
cat("top-level functions parsed:", nrow(A), "in", length(allf), "files\n")

why <- character(nrow(A))
why[A$file %in% whole] <- "a"
tok <- grepl(se_tok, code, perl = TRUE) & why == ""
why[tok] <- "b"
# (f) the S3 SE entry points: every method of a covariance generic (vcov,
# get_vcov, get_varcov) in any package, by its name (phase 1b: the rebuild
# had dropped vcov.frmtmb_fit and the interop entry points). Their
# exclusive helpers follow in (c), which runs after this.
s3_gen <- c("vcov", "get_vcov", "get_varcov")
s3 <- why == "" & grepl(paste0("^(", paste(s3_gen, collapse = "|"),
                               ")[.][A-Za-z0-9_.]+$"), A$fn)
why[s3] <- "f"
# (c) exclusive helpers, to a fixed point: a function of the same package
# that something calls, where every caller is already a member
pkg <- ifelse(startsWith(A$file, "extensions/"),
              sub("^extensions/([^/]+)/.*$", "\\1", A$file), "frmtmb")
callers_of <- lapply(seq_len(nrow(A)), function(i) {
  which(pkg == pkg[i] & seq_len(nrow(A)) != i &
          vapply(calls, function(cl) A$fn[i] %in% cl, NA))
})
repeat {
  add <- which(why == "" & lengths(callers_of) > 0L &
                 vapply(callers_of, function(k) all(why[k] != ""), NA))
  if (!length(add)) break
  why[add] <- "c"
}
why[why == "" & grepl(pick, A$fn)] <- "d"
# (e) by hand: SE functions that (a) to (d) do not reach, because they take
# the covariance as an argument (`V`, `jc`) and name no SE quantity, and
# have a caller outside the SE code. Found by the review's list; any other
# such function is a gap of this construction.
by_hand <- c("vcov_brms_block", "joint_pos_map")
why[why == "" & A$fn %in% by_hand & pkg == "frmtmb"] <- "e"
S <- A[why != "", ]
S$why <- why[why != ""]

# route: by name first (first match wins), then by file
routes <- c(
  "^(check_convergence|conv_se_all_finite|conv_at_max_tol)$" = "C1 check_convergence: code and gradient verdict",
  "^(conv_headroom|conv_headroom_clause|newton_room|headroom_.*)$" = "C2 Newton headroom (is the stop the maximum)",
  "^(grad_verdict|grad_headroom|grad_warning_msg|grad_bound_active|bound_held_by_step|fit_outer_box|fit_outer_gr)$" = "C3 gradient verdict with bounds",
  "^(se_boundary_stop|se_boundary_stop_rest)$" = "C4 boundary stop (gradient above tol at an end)",
  "^(elf_.*)$" = "C5 quantile_elf sawtooth scan (global search)",
  "^(ald_polish|ald_global_case|ald_.*_search|ald_cert.*|ald_conv_clause|ald_local_message)$" = "C6 asym_laplace proof: local, global proof or global search",
  "^(hmm_starts)$" = "C7 frmtmb.latent hmm_starts() verdict",
  "^(separation_check|sep_.*|ald_cens_sep)$" = "S9 separation certificate",
  "^(ald_.*)$" = "S10 asym_laplace kink route and certificate",
  "^(diagnose.*|flat_pars|flat_par_.*|fit_has_nlpars|singular_from_se|log_sd_theta_index|smooth_edf)$" = "D diagnose() and its readers",
  "^(fit_outer_hessian.*|outer_hessian_ad|outer_fd_steps|fd_hessian|fd_hessian_noise|obj_he_cached|obj_state_.*|sdr_outer_point)$" = "S1 outer Hessian build (AD or differences)",
  "^(se_check|se_fit_analysis.*|se_check_at_fit|se_report|se_deferred_report|se_muffled_inside|se_flush_deferred|se_explained_pars|se_relabel|re_check_act|fit_se_waits|fit_end_.*)$" = "S0 fit-time SE check driver, deferral and reporting",
  "^(cov_usable|cov_from_hessian|cov_from_hessian0|se_tier3_could_act)$" = "S2 tiers 1 and 2 (solve, unit-diagonal solve)",
  "^(se_tier3|se_line_probe|se_quiet|se_obj_curv|se_linear_pars|se_lp_outer_pos)$" = "S3 tier 3 (bound, nonfinite, flat, concave)",
  "^(se_ridge_.*|se_curvature_real)$" = "S4 tier 3 curved-ridge test",
  "^(se_design_null|se_mo_gaps|se_mo_null|se_null_drop_held|se_null_boundary)$" = "S5 exact null spaces, mo() gaps, held nulls",
  "^(se_axis_.*|se_span_remeasure)$" = "S6 re-measure of unresolved rows by the objective",
  "^(se_edge_sd|se_edge_cor|se_cor_.*|se_row_at_edge|se_pull_back|se_sd_at_zero|se_bound_held|se_edge_probed|se_at_edge|se_edge_off|se_row_curved|se_sd_.*|se_block_ridge_edge|se_boundary_.*|se_par_grouped)$" = "S7 boundary certificate (variance at 0, correlation at +-1)",
  "^(se_edge_limit|se_limit_.*|se_range_.*)$" = "S8 limit certificate (coefficient run to the end of its range)",
  "^(sdr_.*)$" = "S11 sdreport repair and lost-SE bookkeeping (se_lost)",
  "^(se_lost_.*|ill_short_clause|se_pred_warn)$" = "S12 lost-SE messages and prediction SE warnings",
  "^(jc_.*|get_joint_cov|joint_.*|jcs_.*|sp_.*|sparse_.*|as.matrix.frm_joint_sparse|re_alias_.*|re_joint_cov|re_centered_exact)$" = "S13 joint covariance, its repairs and nonestimable directions",
  "^(prefit_cov.*|prefit_outer_hessian|autoscale_sdreport)$" = "S14 autoscale / pre-fit covariance mapping",
  "^(se_reparam.*|reparam_.*|hess_needs_reparam|outer_re_.*|warn_cov_.*|cov_reparam.*|ord_shift|design_whitener|beta_whiten.*|square_root_rows|root_inv_quad|cov_products_lossy|as.matrix.frm_joint_root)$" = "S15 reparameterized covariance (ill-conditioned design, factor)",
  "^(warn_nonfinite_cov|solve_joint_precision|vcov\\.frmtmb_fit|vcov_estimated|vcov_brms_block|par_est_se|sdr_of|sdr_joint_of)$" = "S16 post-fit readers (vcov, summary) and their warnings",
  "^(gp_.*)$" = "G gp() verdicts and marginal covariance",
  "^(nl_.*)$" = "N nonlinear verdicts and SEs",
  "^(latres_.*)$" = "L latent residual reports and SEs",
  "^(check_re_structure|check_map_unbounded|imp_ess_warning|quad_.*|mi_laplace_note|discrete_loglik_warning)$" = "F other fit-time verdicts")
file_routes <- c(
  "^R/sandwich[.]R$" = "S17 cluster-robust covariance (vcov_cluster())",
  "^R/(predict|predict-brms|conditional-effects|conditional-smooths|curve.*|me|simulate.*|brms-shapes|frm-linpred)[.]R$" = "P1 prediction SE readers",
  "^R/(confint|bootstrap|profile.*|hypothesis.*)[.]R$" = "P2 intervals, profiles and hypotheses",
  "^R/interop[.]R$" = "P3 emmeans and marginaleffects readers",
  "^R/(methods-fit|sugar|brms-postfit|brms-methods.*)[.]R$" = "P4 summary, vcov, ranef, coef readers",
  "^extensions/" = "X extension SE readers",
  "." = "O other SE readers in core")
S$route <- NA_character_
for (re in names(routes)) {
  hit <- is.na(S$route) & grepl(re, S$fn)
  S$route[hit] <- routes[[re]]
}
for (re in names(file_routes)) {
  hit <- is.na(S$route) & grepl(re, S$file)
  S$route[hit] <- file_routes[[re]]
}
if (anyNA(S$route)) stop("unrouted: ", paste(S$fn[is.na(S$route)],
                                             collapse = ", "))

# the 34 functions the review named as missing (dev/dcert-rev-sefn-named.txt)
named <- c("ald_sdr_refuse", "joint_block_matrix", "joint_probe",
           "joint_probe_rows", "joint_reader_check", "joint_probe_rows_of",
           "hyp_par_cov", "se_null_boundary", "nl_hole_se", "gp_marginal_cov",
           "vcov_brms_block", "re_centered_exact", "re_joint_cov",
           "joint_cov_repair", "joint_root_limit", "joint_cov_white_inner",
           "joint_cov_repair_meta", "joint_cov_lift", "joint_cov_lift_alias",
           "joint_move_aliases", "re_alias_null", "joint_null_add",
           "re_alias_dirs", "joint_cov_marginal", "joint_coef_labels",
           "joint_pos_map", "joint_precision", "cluster_guard",
           "cluster_scores", "cluster_scores_at", "cluster_scores_on",
           "vcov_cluster", "cluster_sandwich_full", "cluster_root")

# conditions each function raises directly
RS <- utils::read.delim(file.path(od, "scan-raisers.tsv"), quote = "",
                        stringsAsFactors = FALSE, comment.char = "")
S$raises <- vapply(seq_len(nrow(S)), function(i) {
  r <- RS[RS$file == S$file[i] & RS$top == S$fn[i], ]
  if (!nrow(r)) return("")
  cls <- ifelse(is.na(r$class_arg), "-", gsub("\\s+", "", r$class_arg))
  paste0(r$fn, "(", substr(cls, 1, 60), ")", collapse = ";")
}, "")
# static callers: how many functions name it (as a call or as a value)
S$callers <- vapply(S$fn, function(f) {
  sum(vapply(calls, function(cl) f %in% cl, NA)) - 1L
}, 0L)
S <- S[order(S$route, S$file, S$line),
       c("route", "why", "file", "line", "fn", "n_lines", "callers",
         "raises", "doc")]
write.table(S, file.path(root, "dev", "design-d089", "dcert-se-functions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

sink(file.path(od, "functions-summary.txt"))
cat("top-level functions parsed:", nrow(A), "in", length(allf),
    "files (core and extensions)\n")
cat("functions inventoried:", nrow(S), " lines:", sum(S$n_lines), "\n")
cat("by rule: (a) whole file", sum(S$why == "a"), "; (b) names an SE",
    "quantity", sum(S$why == "b"), "; (c) exclusive helper", sum(S$why == "c"),
    "; (d) verdict by name", sum(S$why == "d"), "; (e) by hand",
    sum(S$why == "e"), "; (f) S3 covariance method", sum(S$why == "f"), "\n")
s3_named <- c("vcov.frmtmb_fit", "vcov.frmtmb_multiple", "get_vcov.frmtmb_fit",
              "get_varcov.frmtmb_fit", "interop_user_vcov", "interop_user_re")
cat("the six S3 entry points the phase 1b re-check named, in the table:",
    sum(s3_named %in% S$fn), "of 6; missing:",
    paste(setdiff(s3_named, S$fn), collapse = ", "), "\n")
cat("S3 covariance methods:", paste(sort(S$fn[S$why == "f"]),
                                    collapse = ", "), "\n")
cat("verdict functions matched by `pick` but already in by (a) to (c):",
    sum(grepl(pick, S$fn) & S$why != "d"), "\n")
cat("the review's 34 named functions in the table:", sum(named %in% S$fn),
    "of", length(named), " missing:",
    paste(setdiff(named, S$fn), collapse = ", "), "\n")
agg <- aggregate(cbind(n = 1, lines = S$n_lines) ~ route, data = S, FUN = sum)
print(agg[order(agg$route), ], row.names = FALSE)
cat("whole-file function counts:",
    paste(whole, vapply(whole, function(f) sum(A$file == f), 0L),
          collapse = "; "), "\n")
cat("extension functions in the table, by package:\n")
ex <- S$file[startsWith(S$file, "extensions/")]
print(table(sub("^extensions/([^/]+)/.*$", "\\1", ex)))
sink()
cat(readLines(file.path(od, "functions-summary.txt")), sep = "\n")

# the lost-SE reasons, from the package's own list: the loop vector of
# se_lost_clauses() (R/se-check.R), with ald_se_reason evaluated
ns <- asNamespace("frmtmb")
lc <- body(get("se_lost_clauses", ns))
loopvec <- NULL
walk <- function(e) {
  if (is.call(e)) {
    if (identical(e[[1L]], as.name("for")) &&
        identical(e[[2L]], as.name("r"))) {
      loopvec <<- e[[3L]]
    }
    for (k in as.list(e)[-1L]) if (!missing(k)) walk(k)
  }
}
walk(lc)
reasons <- eval(loopvec, ns)
lim <- reasons[startsWith(reasons, "limit_")]
top <- unique(c(sub("^limit_.*$", "limit", reasons)))
sink(file.path(od, "se-reasons.txt"))
cat("se_lost_clauses() loop entries:", length(reasons), "\n ",
    paste(reasons, collapse = ", "), "\n")
cat("top-level reasons (limit_* as one):", length(top), "\n ",
    paste(top, collapse = ", "), "\n")
cat("limit kinds:", length(lim), "\n ",
    paste(sub("^limit_", "", lim), collapse = ", "), "\n")
# a reason set outside se_lost_clauses(): the joint covariance's own
pl <- readLines(file.path(root, "R", "predict.R"))
pr <- grep("rep[(]\"repair\"", pl)
cat("\"repair\" set in R/predict.R at line(s):", paste(pr, collapse = ", "),
    "(the joint covariance's repair; not in se_lost_clauses())\n")
cat("reasons with the joint covariance's:", length(top) + 1L, "\n")
sink()
cat(readLines(file.path(od, "se-reasons.txt")), sep = "\n")

# Which packages run an optimizer of their own: calls (parser tokens, so a
# name inside a string does not count) of base and add-on optimizers and
# of optimHess(), in core and in each extension.
opt_names <- c("nlminb", "optim", "optimize", "optimise", "nlm", "uniroot",
               "bobyqa", "nloptr", "optimHess")
count_opt <- function(fs) {
  out <- list()
  for (f in fs) {
    pd <- utils::getParseData(parse(file.path(root, f), keep.source = TRUE))
    h <- pd$text[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text %in% opt_names]
    if (length(h)) out[[f]] <- table(factor(h, levels = opt_names))
  }
  if (!length(out)) return(NULL)
  m <- do.call(rbind, out)
  m[, colSums(m) > 0, drop = FALSE]
}
sink(file.path(od, "optimizers.txt"))
cat("optimizer calls (parser tokens) in core R/:\n")
print(count_opt(allf[startsWith(allf, "R/")]))
oe <- count_opt(allf[startsWith(allf, "extensions/")])
cat("optimizer calls in extensions/*/R:", if (is.null(oe)) 0 else sum(oe),
    "\n")
if (!is.null(oe)) print(oe)
sink()
cat(readLines(file.path(od, "optimizers.txt")), sep = "\n")
cat("DONE functions\n")
