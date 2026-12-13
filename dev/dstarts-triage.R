# Lane dstarts, phase 1a: triage of every candidate of
# dev/dstarts-inventory.R into a path, a helper of a path, a start hook, or
# out with a reason. Every candidate must get exactly one decision; the
# script stops otherwise. Then it checks the completeness rules:
#   1. every function with a direct optimizer call is a path or a helper,
#      or out with a reason;
#   2. every caller of optimize_obj() and run_optimizer() is a path or a
#      helper;
#   3. every function that calls a fit closure (run, fit_of, restart, ...)
#      is a path or a helper;
#   4. every tape build (MakeADFun) is in a path, a helper, or out;
# Writes dev/design-d089/dstarts-triage.tsv and prints counts.
# Run: Rscript dev/dstarts-triage.R  (after dev/dstarts-inventory.R)

out <- "dev/dstarts-out"
fns <- read.delim(file.path(out, "functions.tsv"), stringsAsFactors = FALSE)
cand <- read.delim(file.path(out, "candidates.tsv"), stringsAsFactors = FALSE)
edges <- read.delim(file.path(out, "edges.tsv"), stringsAsFactors = FALSE)
sites <- read.delim(file.path(out, "sites.tsv"), stringsAsFactors = FALSE)

# ---- groups (by mechanism) ----
groups <- c(
  G1 = "cold start from the data (initializers, start tables)",
  G2 = "warm start through a change of scale (autoscale pre-fit and starts)",
  G3 = "recovery after the optimizer fails (other start, best point)",
  G4 = "same-point restart, second descent and Newton polish",
  G5 = "directional escape from a stationary point or a boundary",
  G6 = "dispersed multi-start (jitter, swaps, sign patterns, optimizers)",
  G7 = "family-specific global search",
  G8 = "integration-rule re-anchoring (quadrature, importance)",
  G9 = "stop acceptance (which point and which code a stop reports)",
  G10 = "fit-end probe that reports and does not move the fit")

# ---- paths: name = group ----
P <- c(
  # G1
  make_start = "G1", start_ls_plan = "G1", unit_theta_start = "G1",
  nl_domain_start = "G1", prior_start_inside = "G1", prior_nl_starts = "G1",
  `frmtmb.latent::hmm_warn_symmetric_start` = "G1",
  # G2
  autoscale_prefit = "G2", autoscale_choose = "G2", autoscale_starts = "G2",
  autoscale_route_b = "G2",
  # G3
  fit_recovery_starts = "G3", optimizer_from_best = "G3",
  open_end_rescue = "G3",
  # G4
  optimize_obj = "G4", natural_finish = "G4", nl_basis_descent = "G4",
  newton_polish = "G4",
  # G5
  escape_stationary = "G5", sd_up_escape = "G5", quad_sd_up_escape = "G5",
  smooth_sd_refit = "G5", prior_conflict_escape = "G5", mo_search = "G5",
  nl_fit_off_saddle = "G5",
  # G6
  mixture_starts = "G6", nl_sign_probe = "G6",
  `frmtmb.latent::hmm_starts` = "G6", frm_allfit = "G6",
  # G7
  gp_start_scan = "G7", gp_second_descent = "G7", nl_pole_escape = "G7",
  nl_pole_escape_on = "G7", ald_polish = "G7", elf_sawtooth_mark = "G7",
  elf_scan_late = "G7",
  # G8
  quad_fit = "G8", quad_settle = "G8", quad_nest_fit = "G8",
  importance_fit = "G8", elf_quad_attempt = "G8",
  # G9
  run_optimizer = "G9", nonfinite_not_converged = "G9",
  check_convergence = "G9", conv_headroom = "G9", check_map_unbounded = "G9",
  # G10
  nl_flat_message = "G10", nl_limit_message = "G10",
  frechet_ridge_gain = "G10", gev_xi_slope = "G10",
  mixture_ord_degenerate_check = "G10", mi_laplace_note = "G10",
  gp_end_warn = "G10", fit_end_checks = "G10")

# ---- helpers: name = parent path ----
H <- c(
  resolve_start_component = "make_start", start_claimed_idx = "make_start",
  nl_start_collision_msg = "make_start", start_ls_one = "start_ls_plan",
  nl_start_message = "fit_recovery_starts",
  fit_error_context = "fit_recovery_starts",
  autoscale_prefit_converged = "autoscale_prefit",
  autoscale_prefit_verdict = "autoscale_prefit",
  autoscale_fit_sound = "autoscale_choose",
  autoscale_starts_plans = "autoscale_starts",
  autoscale_tape_noise = "autoscale_route_b",
  autoscale_centered_value = "autoscale_starts",
  autoscale_map = "autoscale_prefit", centered_tape0 = "autoscale_route_b",
  prefit_jacobian = "autoscale_route_b",
  open_end_probe = "open_end_rescue", open_end_finish = "open_end_rescue",
  open_end_failed = "open_end_rescue", open_end_hold = "open_end_rescue",
  restart_result = "optimize_obj", restart_rel_tol = "optimize_obj",
  obj_settle = "optimize_obj", obj_state_at = "optimize_obj",
  stationary_escapes = "escape_stationary", escape_track = "escape_stationary",
  escape_pullback = "escape_stationary",
  stationary_escape_keep = "escape_stationary",
  sd_up_start = "sd_up_escape", smooth_sd_start = "smooth_sd_refit",
  mo_search_terms = "mo_search", simplex_face_leave = "mo_search",
  nl_saddle_starts = "nl_fit_off_saddle", nl_restart_round = "nl_fit_off_saddle",
  nl_coef_curved = "nl_fit_off_saddle", nl_fit_probed = "nl_sign_probe",
  nl_probe_scale = "nl_sign_probe", nl_probe_gain = "nl_sign_probe",
  mixture_starts_pick = "mixture_starts", mixture_starts_count = "mixture_starts",
  mixture_starts_draws = "mixture_starts",
  mixture_starts_units = "mixture_starts", mixture_starts_warn = "mixture_starts",
  mixture_starts_signal = "mixture_starts",
  mixture_swap_settle = "mixture_starts",
  mixture_starts_weight = "mixture_starts",
  mixture_swap_distinct = "mixture_starts",
  mixture_ord_swap_starts = "mixture_starts",
  mixture_ord_start_class = "mixture_starts",
  `frmtmb.latent::hmm_starts_scale` = "frmtmb.latent::hmm_starts",
  `frmtmb.latent::hmm_starts_tol` = "frmtmb.latent::hmm_starts",
  `frmtmb.latent::hmm_starts_evals` = "frmtmb.latent::hmm_starts",
  `frmtmb.latent::hmm_starts_relist` = "frmtmb.latent::hmm_starts",
  `frmtmb.latent::hmm_starts_modes` = "frmtmb.latent::hmm_starts",
  `frmtmb.latent::print.frmtmb_hmm_starts` = "frmtmb.latent::hmm_starts",
  allfit_optimizers = "frm_allfit",
  gp_marginal_max = "gp_start_scan", gp_marginal_opt = "gp_start_scan",
  gp_marginal_joint_max = "gp_start_scan",
  gp_marginal_polish = "gp_start_scan", gp_ar_descend = "gp_start_scan",
  gp_start_working = "gp_start_scan",
  gp_body_start = "gp_start_scan", gp_start_scan_units = "gp_start_scan",
  gp_body_relin = "gp_start_scan", gp_relin_pfit = "gp_start_scan",
  gp_mean_relin = "gp_start_scan", gp_relin_start = "gp_start_scan",
  gp_mean_relin_par = "gp_start_scan", gp_profile_relin = "gp_start_scan",
  gp_hsgp_relin = "gp_start_scan", gp_relin_regular = "gp_start_scan",
  gp_inner_pd = "gp_start_scan",
  nl_pole_walls = "nl_pole_escape", nl_mono_walls = "nl_pole_escape",
  nl_pole_holes = "nl_pole_escape", nl_pole_jumps = "nl_pole_escape",
  nl_pole_response = "nl_pole_escape", nl_wall_rises = "nl_pole_escape",
  nl_pole_pressed = "nl_pole_escape", nl_far_at_max = "nl_pole_escape",
  nl_rows_refit = "nl_pole_escape", nl_pole_carried = "nl_pole_escape",
  nl_pole_from = "nl_pole_escape", nl_pole_message = "nl_pole_escape",
  nl_pole_where = "nl_pole_escape", nl_pole_warning = "nl_pole_escape",
  nl_refit_held = "nl_pole_escape",
  nl_pole_refused_message = "nl_pole_escape",
  nl_pole_carried_warning = "nl_pole_escape",
  nl_pole_wall_warning = "nl_pole_escape",
  ald_local = "ald_polish", ald_case_search = "ald_polish",
  ald_held_ok = "ald_polish", ald_qmodel_search = "ald_polish",
  elf_laplace_scan = "elf_sawtooth_mark",
  quad_unsettled_warn = "quad_settle", quad_unanchored_message = "quad_settle",
  quad_unanchored_warn = "quad_settle",
  solved_par_list = "quad_fit", quad_nest_anchor = "quad_nest_fit",
  quad_nest_guard = "quad_nest_fit", quad_nest_probe_anchor = "quad_nest_fit",
  imp_plan = "importance_fit", imp_anchor_slopes = "importance_fit",
  nlminb_trial_fn = "run_optimizer", nlminb_best_par = "run_optimizer",
  headroom_off_flat = "conv_headroom",
  autoscale_decide = "autoscale_prefit",
  autoscale_note_unscaled = "autoscale_prefit",
  elf_quad_route = "elf_quad_attempt",
  prior_conflict_message = "prior_conflict_escape",
  # found by the row readers, not seeded (dev/dstarts-findings.md)
  ald_quantile_search = "ald_polish", ald_scale_search = "ald_polish",
  ald_global_case = "ald_polish", ald_case_one = "ald_polish",
  gp_marginal_joint = "gp_start_scan", gp_marginal_alts = "gp_start_scan",
  quad_keep_best = "quad_fit", frechet_fit_check = "frechet_ridge_gain",
  gev_fit_check = "gev_xi_slope",
  # punch round 1: the stop-final verdicts check_convergence() reads
  # (rule 6) and four mixture swap helpers the review found
  se_boundary_stop = "check_convergence", grad_verdict = "check_convergence",
  grad_headroom = "check_convergence",
  separation_check = "check_convergence", ald_cens_sep = "check_convergence",
  ald_local_message = "check_convergence",
  autoscale_fit_boundary = "autoscale_route_b",
  mixture_swap_inner = "mixture_starts",
  mixture_swap_candidates = "mixture_starts",
  mixture_swap_assignments = "mixture_starts",
  mixture_swap_signal = "mixture_starts")

# ---- start hooks: functions a table names as a start slot ----
K <- c("thres_start", "ordbeta_starts", "dm_phi_start", "simplex_phi_start",
       "mixture_mu_start", "mixture_ord_start_spread",
       "mixture_ord_shared_start", "autocor_start", "gp_start",
       "hsgp_start", "rr_start", "frmtmb.spatial::car_start",
       "frmtmb.spatial::sar_start", "frmtmb.spatial::spde_start",
       "frmtmb.eam::ddm_ndt_init_time", "frmtmb.eam::ddm_st_init_time")

# ---- out: explicit name = reason ----
O <- c(
  frm = "entry; calls fit_assembled() and nl_fit_probed(); order section",
  fit_assembled = "the orchestrator; its call order is the order section",
  frmtmb_control = "argument constructor (starts, restarts, grad_tol); options table",
  update.frmtmb_fit = "user-level refit through frm(); a cold full fit (start only when the user or the original call gave one, R/confint.R:3239-3240); runs every path",
  drop1.frmtmb_fit = "user-level refits through frm() with no start (R/confint.R:2689-2704); cold full fits that run every path",
  print.frmtmb_allfit = "print method of frm_allfit(); copies each refit's code",
  diagnose = "diagnose(): post-fit report; copies the code (dcert)",
  anova_refit_ml = "REML to ML refit through fit_assembled() with a template; warm-start caller",
  anova.frmtmb_fit = "calls anova_refit_ml(); warm-start caller",
  influence.frmtmb_fit = "deletion refits through fit_assembled() with a template; warm-start caller",
  `refit.frmtmb_fit` = "new-response refit through fit_assembled() with a template; warm-start caller",
  emm_call = "builds a call that names frm; no fit",
  as_frmtmb_family = "family coercion; the edge to frm() is a reference to its name",
  `frmtmb.sample::sample_assemble` = "objective for the sampler (dry_run); no optimizer",
  `frmtmb.sample::frm_sample` = "sampler; its init is the ML estimate, not an outer start search",
  `frmtmb.sample::update.frmtmb_draws` = "resamples; no optimizer",
  `frmtmb.sample::prior_augmented_obj` = "sampler objective at the ML estimates",
  `frmtmb.sample::ncp_objective` = "sampler objective",
  `frmtmb.sample::ncp_start_pars` = "sampler init on the non-centered scale",
  `frmtmb.sample::sample_multiple` = "samples each imputed fit",
  `frmtmb.sample::check_laplace` = "samples a fit to compare SEs (dcert)",
  `frmtmb.sample::as_tmbstan` = "sampler front end",
  boot_refits = "bootstrap refits through refit(); warm-start caller",
  frm_multiple = "multiple imputation: one frm() per data set",
  dev_at_pooled = "frm_multiple(): deviance at pooled estimates; post-fit",
  gp_marginal_outer_gr = "outer gradient for the SE check (se-check.R:74); not a start (dcert)",
  quad_reanchored_fn = "objective for the SE check probes under quadrature (dcert)",
  gev_xi_chart_start = "sampler chart start (mo_sample_pars); not the optimizer",
  `frmtmb.eam::gddm_start_point` = "model term: the diffusion's starting point, not an optimizer start",
  `frmtmb.eam::gddm_start_uniform` = "model term: the diffusion's starting point, not an optimizer start",
  `frmtmb.eam::gddm_start_term` = "model term: the diffusion's starting point, not an optimizer start",
  check_custom_family = "AD check of a user density; tapes test values",
  profile_run = "confint() profile; moves no fit (dcert)",
  mi_retape = "retapes an mi() fit's objective after a value change; no start choice",
  imp_fit_proposal = "rebuilds a fitted proposal for post-fit methods",
  cluster_scores_on = "sandwich scores; post-fit",
  frmtmb_register_covstruct = "registry: validates a block's start slot; the slots are hooks",
  frmtmb_register_autocor = "registry: validates a term's start slot; the slots are hooks",
  check_structure_fit = "refuses options for a structured likelihood; reads the start, chooses none",
  opt_basis = "coordinates for the optimizer (dcond)",
  opt_coords = "coordinates for the optimizer (dcond)",
  nl_par_units = "optimizer units (dcond)",
  predictor_par_units = "optimizer units (dcond)",
  predictor_par_units_resp = "optimizer units (dcond)",
  autoscale_units = "optimizer units (dcond)",
  smooth_fx_units = "optimizer units (dcond)",
  autoscale_sdreport = "standard errors (dcert)",
  outer_re_hessian = "Hessian for SEs (dcert, dcond)",
  prefit_outer_hessian = "Hessian for SEs on a centered tape (dcert, dcond)",
  prefit_cov = "covariance for SEs (dcert)",
  prefit_cov_boundary = "covariance for SEs (dcert)",
  prefit_cov_gp_white = "covariance for SEs (dcert)",
  fit_outer_gr = "gradient for the convergence check on route (b) (dcert)",
  joint_probe = "reader-precision probe for SEs (dcert)",
  joint_probe_rows = "reader-precision probe for SEs (dcert)",
  joint_probe_rows_of = "reader-precision probe for SEs (dcert)",
  sep_certificate_nl = "separation certificate (dcert)",
  diagnose_flat = "diagnose(); post-fit (dcert)",
  se_edge_probed = "SE probe predicate (dcert)", se_probe_fn = "SE probe objective (dcert)",
  sdr_outer_point = "sdreport point (dcert)",
  fd_hessian = "SE Hessian (dcert)",
  mi_laplace_row_errors = "Laplace error of mi() values; reported by mi_laplace_note()",
  mi_laplace_tk = "Laplace correction term; reported by mi_laplace_note()",
  latres_tk = "Laplace correction of a latent residual; reported (dcert)",
  latres_shift_tk = "Laplace correction of a latent residual; reported (dcert)",
  gp_laplace_tk = "Laplace correction of a gp fit; reported (dcert)",
  draw_logratio = "predict() draw law; post-fit",
  gp_field_draw = "predict() draw; post-fit",
  VarCorr.frmtmb_fit = "post-fit accessor",
  insight_param_scale = "post-fit accessor",
  quad_check_blocks = "quadrature scope refusal",
  ce_profile_eta_ci = "conditional_effects() profile band; post-fit",
  mixture_ord_fit_check = "family fit-end check; thresholds and disc, not a start",
  mixture_multimodal_refusals = "refuses REML and quadrature for a mixture",
  `frmtmb.eam::gd_solve` = "Fokker-Planck solver inside the density",
  `frmtmb.eam::gd_row_wall` = "model data: the wall each row hit")

# ---- out by rule: regex on the key = reason ----
R <- list(
  c("multiple", "frm_multiple pooling and methods; the name matches 'multi'"),
  c("compat|_rules$|\\.onLoad$|register_(car|sar|spde|aterm)|ln_register_aterms|frmtmb_register_compat|frmtmb_register_aterm",
    "registration or compatibility table; its edge to the optimizer is a name in a string"),
  c("^frmtmb::(se_|jc_|hyp_|fd_|fit_fd_se|reparam_hessian|obj_he_cached|joint_cov_marginal|draw_|pp_|ce_|me_|autocor_cond|arma_cond|predict_b_drawer|interop_|resolve_vcov|logitnormal|brms_|update_adterms|mo_put|lncor_put|get_predicted)",
    "post-fit: SE, delta method, predict, hypothesis or interop (dcert)"),
  c("^frmtmb\\.sample::", "frmtmb.sample: sampling and post-fit draws, no optimizer"),
  c("^frmtmb\\.(eam|ode|coupling|learn|spatial)::", "extension density, solver or data builder; matched a seed by a closure call or a start assignment"),
  c("^frmtmb::(fam_|family_|frmtmb_family|mixture$|mixture_build|mixture_ordinal|multinomial|dirichlet_multinomial|k_defer|check_simplex_extra|xbeta_moments|rhuber_u|dw_moments|hurdle_|ord_sim|ord_log_hazard|acat_general|compois_by_pair|cmp_|discrete_sum_cdf|positive_pair|ad_tree_extreme|spatial_entry|by_dim|gp_position_info|fcor_build|autocor_seam_check)",
    "family or block constructor, density or table; its start slots are counted as hooks"),
  c("^frmtmb::(assemble_frame|me_build_frame|ps_build|ps_data_time|latres_aux|latres_draw|response_mean_gh|brms_coef_table|influence_coef_labels|refit_|fit_refit_data|loo_refit_refusal|keep_missing|frm_reclass|bound_inside|unbounded_cell_pair|beta_whiten_nll|build_importance_objective|imp_refuse_draws|imp_verify|quad_nest_check_bound|quad_nest_objective|quad_nest_verify|nl_check_body_read|nl_guard_gradient|nl_body_coefs|nl_coef_curved_unused|gp_body_relin_applies|gp_marginal_agrees|gp_mean_relin_applies|multi_location|brms_multi_location|\\[\\.)",
    "frame build, data, objective build or a predicate; chooses no start"),
  c("^frmtmb\\.latent::(hmm$|mixture_mvn)", "family constructor; its start slots are counted as hooks"))

key_name <- function(k) ifelse(grepl("^frmtmb::", k), sub("^frmtmb::", "", k), k)
cand$short <- key_name(cand$key)
dec <- data.frame(key = cand$key, role = NA_character_, group = NA_character_,
                  parent = NA_character_, reason = NA_character_,
                  stringsAsFactors = FALSE)
set <- function(i, role, group = NA, parent = NA, reason = NA) {
  if (!is.na(dec$role[i])) stop("two decisions for ", dec$key[i])
  dec[i, c("role", "group", "parent", "reason")] <<-
    list(role, group, parent, reason)
}
for (i in seq_len(nrow(cand))) {
  s <- cand$short[i]
  if (s %in% names(P)) set(i, "path", P[[s]])
  else if (s %in% names(H)) {
    par <- H[[s]]; set(i, "helper", P[[key_name(par)]], par)
  } else if (s %in% K) set(i, "hook", "G1", "make_start",
                           "start slot of a family or block table")
  else if (s %in% names(O)) set(i, "out", reason = O[[s]])
  else {
    hit <- FALSE
    for (r in R) if (grepl(r[1], cand$key[i])) {
      set(i, "out", reason = r[2]); hit <- TRUE; break
    }
  }
}
# A named path or helper that is not a candidate: the seeds missed it, so
# it joins here and is reported.
named <- c(names(P), names(H), K)
full_key <- ifelse(grepl("::", named), named, paste0("frmtmb::", named))
extra <- setdiff(full_key, cand$key)
miss_fn <- setdiff(extra, fns$key)
if (length(miss_fn)) stop("named but not a function: ",
                          paste(miss_fn, collapse = ", "))
cat("named paths, helpers and hooks the seeds did not reach:",
    length(extra), "\n"); if (length(extra)) print(extra)
for (k in extra) {
  s <- key_name(k)
  role <- if (s %in% names(P)) "path" else if (s %in% names(H)) "helper" else "hook"
  grp <- if (role == "path") P[[s]] else if (role == "helper")
    P[[key_name(H[[s]])]] else "G1"
  par <- if (role == "helper") H[[s]] else if (role == "hook") "make_start" else NA
  dec <- rbind(dec, data.frame(key = k, role = role, group = grp,
                               parent = par, reason = "not seeded; named by reading",
                               stringsAsFactors = FALSE))
}
und <- dec$key[is.na(dec$role)]
cat("candidates without a decision:", length(und), "\n")
if (length(und)) { print(und); quit(status = 1) }

dec <- merge(dec, fns[, c("key", "pkg", "name", "file", "line1", "line2",
                          "nlines")], by = "key")
dec <- dec[order(dec$role, dec$group, dec$file, dec$line1), ]
dir.create("dev/design-d089", showWarnings = FALSE)
write.table(dec, "dev/design-d089/dstarts-triage.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)

# ---- completeness rules ----
inlist <- dec$key[dec$role %in% c("path", "helper", "hook")]
outlist <- dec$key[dec$role == "out"]
chk <- function(label, keys) {
  keys <- unique(keys)
  a <- sum(keys %in% inlist); b <- sum(keys %in% outlist)
  c0 <- setdiff(keys, c(inlist, outlist))
  cat(sprintf("%s: %d functions, %d in the inventory, %d out, %d undecided\n",
              label, length(keys), a, b, length(c0)))
  if (length(c0)) print(c0)
  if (b) print(dec[dec$key %in% keys & dec$role == "out", c("key", "reason")],
               row.names = FALSE)
}
cat("\nCOMPLETENESS\n")
chk("rule 1, direct optimizer call", sites$key[sites$kind == "optimizer"])
chk("rule 2, calls optimize_obj() or run_optimizer()",
    edges$from[edges$to_key %in% c("frmtmb::optimize_obj",
                                   "frmtmb::run_optimizer")])
fitclos <- c("run", "fit_of", "restart", "run_from", "tape_at", "prefit",
             "FUN")
chk("rule 3, calls a fit closure",
    sites$key[sites$kind == "closure_call" & sites$what %in% fitclos])
chk("rule 4, tape build", sites$key[sites$kind == "tape"])
chk("rule 5, callers of frm() or fit_assembled()",
    edges$from[edges$to_key %in% c("frmtmb::frm", "frmtmb::fit_assembled")])
# Rule 6, "decides that a stop is final": a function that writes a stop's
# code or route (b)'s reported point (sites of kind code_set), and every
# function check_convergence() calls on the right of an assignment to
# one of its verdicts (sep, bstop, ald_ok, room, at_max, gp_ok, v: the
# values that accept or reclassify a nonzero code or a large gradient).
verdict_callees <- local({
  r <- fns[fns$key == "frmtmb::check_convergence", ]
  pd <- getParseData(parse(r$file, keep.source = TRUE), includeText = TRUE)
  pd <- pd[pd$line1 >= r$line1 & pd$line2 <= r$line2, ]
  vars <- c("sep", "bstop", "ald_ok", "room", "at_max", "gp_ok", "v")
  out <- character(0)
  for (a in which(pd$token == "LEFT_ASSIGN")) {
    ch <- pd[pd$parent == pd$parent[a], ]
    ch <- ch[order(ch$line1, ch$col1), ]
    if (nrow(ch) < 3 || !ch$text[1] %in% vars) next
    e <- ch[3, ]
    toks <- pd[pd$line1 >= e$line1 & pd$line2 <= e$line2 &
               pd$token == "SYMBOL_FUNCTION_CALL", "text"]
    out <- c(out, toks)
  }
  k <- paste0("frmtmb::", unique(out))
  k[k %in% fns$key]
})
cat("check_convergence() verdict callees:",
    paste(sub("frmtmb::", "", verdict_callees), collapse = ", "), "\n")
chk("rule 6, decides that a stop is final",
    c(sites$key[sites$kind == "code_set"], verdict_callees))

cat("\nCOUNTS\n")
print(table(dec$role))
p <- dec[dec$role == "path", ]
cat("paths by group:\n"); print(table(p$group))
cat("paths by package:\n"); print(table(p$pkg))
