# Lane dsynth (design round d089): the retirement tables of the design.
# No fit. From the worktree root:  Rscript dev/dsynth-retire.R
# Writes dev/design-d089/dsynth-retire-paths.tsv (the 54 paths of lane
# dstarts) and dev/design-d089/dsynth-retire-classes.tsv (the 94
# condition classes of lane dcert), each row with:
#   - the corpus evidence, joined from the lanes' tables (not typed):
#     paths: draws run / acted (dstarts join-per-path.tsv), decide runs
#     and their effects (dstarts decide-all.tsv); classes: draws fired on
#     wrong and right DEFECT draws and on CONTROL draws
#     (dcert-join-classes.tsv), group and scope (dcert-classes.tsv);
#   - the design's fate (typed below, one line per decision, each with
#     its reason). Every path and class gets exactly one fate; the script
#     stops on a missing one.
setwd("C:/Users/adf44/source/r/frmtmb-wt-dsynth")
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, comment.char = "",
                             na.strings = c("NA", ""))
ds <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev"
dc <- "C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089"
inv <- rd(file.path(ds, "design-d089/dstarts-inventory.tsv"))
jp <- rd(file.path(ds, "dstarts-1b-out/join-per-path.tsv"))
dec <- rd(file.path(ds, "dstarts-1b-out/decide-all.tsv"))
cls <- rd(file.path(dc, "dcert-classes.tsv"))
jc <- rd(file.path(dc, "dcert-join-classes.tsv"))
short <- function(k) sub("^frmtmb::", "", k)
inv$path <- short(inv$key)
cat("paths:", nrow(inv), "| classes:", nrow(cls), "\n")

# ------------------------------------------------------------ path fates
# fate: KEEP (stays as is), KEEP-FIX (stays, a filed defect fixed),
# FOLD (stays as code, its verdict is reported through the certificate),
# RETIRE-IF (retired in the named round when its acceptance test passes;
# the corpus alone does not show its design case covered).
pf <- read.table(text = "
path|fate|round|reason
frmtmb.latent::hmm_warn_symmetric_start|KEEP||cold start; not a search
make_start|KEEP||the cold start is the center of the start box (dstarts 8.5)
nl_domain_start|KEEP||cold start
prior_nl_starts|KEEP||cold start
prior_start_inside|KEEP||cold start
start_ls_plan|KEEP||cold start
unit_theta_start|KEEP||cold start
autoscale_choose|KEEP||autoscale decides 4 cases and its ablation makes 2 short (dcond ablate)
autoscale_prefit|KEEP||as autoscale_choose
autoscale_route_b|KEEP||decides 2 cases (SE outcomes)
autoscale_starts|RETIRE-IF|R3|decides 1 case (d-slope-grbyz), which T16 reaches on 5 of 5 draws; filed MEDIUM warning-count clause; its design cases are not in the corpus
fit_recovery_starts|KEEP||acted on 1 draw; no evidence either way
open_end_rescue|KEEP||class present, trigger not met
optimizer_from_best|KEEP||acted on 1 draw
natural_finish|KEEP||acted on 1 draw
newton_polish|KEEP||gains on 3 of 6 decide runs
nl_basis_descent|KEEP||gains on 3 of 12 decide runs
optimize_obj|KEEP||the optimizer
escape_stationary|KEEP-FIX|R1|class present, trigger not met; the HIGH nested-quadrature item (logLik above the maximum) is fixed by re-anchoring after it moves
mo_search|KEEP||no mo() case in the corpus
nl_fit_off_saddle|KEEP||no decide; triggers the nl_pole_escape interaction (dstarts 8.4)
prior_conflict_escape|KEEP||class present, trigger not met
quad_sd_up_escape|KEEP||no quadrature case
sd_up_escape|KEEP||no decide of its own (dstarts 8.4)
smooth_sd_refit|RETIRE-IF|R2|0 acts in 3925 calls, 91 of 743 control seconds; the only corpus-supported candidate (dstarts 8.4); retire after a corpus case of its design (d3b80d43) passes without it
frmtmb.latent::hmm_starts|KEEP-FIX|R1|user-invoked; its refits' conditions are muffled (dcert MEDIUM); its verdict becomes the certificate's
frm_allfit|KEEP||user-invoked; not run by the corpus
mixture_starts|KEEP||class present, trigger not met
nl_sign_probe|KEEP||decides 2 cases
ald_polish|KEEP||the global proof of the T1 subclass
elf_sawtooth_mark|KEEP||no quantile_elf case
elf_scan_late|KEEP||no quantile_elf case
gp_second_descent|RETIRE-IF|R3|gains on 3 decide runs, all on cases that stay short; retired with gp_start_scan
gp_start_scan|RETIRE-IF|R3|acts on 100 draws of 5 gp cases, every one still short; its start makes d-gp-hbypois short; T16 reaches 4 of 5 gp cases on 5 of 5 draws; the corpus has no gp control
nl_pole_escape|KEEP||decides 2 cases; H_16 does not reach d-nl-pole-four, -ownside or -loose-pole
nl_pole_escape_on|KEEP||as nl_pole_escape
elf_quad_attempt|KEEP||no quadrature case
importance_fit|KEEP||no importance case
quad_fit|KEEP||no quadrature case
quad_nest_fit|KEEP-FIX|R1|no quadrature case in the corpus; the HIGH item rests on dstarts's own runs
quad_settle|KEEP||no quadrature case
check_convergence|FOLD|R1|its local verdicts become the certificate's local part; its classes are renamed (class table)
check_map_unbounded|KEEP||no act recorded
conv_headroom|FOLD|R1|part of the local verdict
nonfinite_not_converged|KEEP||class present, trigger not met
run_optimizer|KEEP||the optimizer call
fit_end_checks|KEEP||family checks; no corpus case of the Frechet or GEV class
frechet_ridge_gain|KEEP||no Frechet case
gev_xi_slope|KEEP||no GEV case
gp_end_warn|FOLD|R1|its warning becomes a certificate reason
mi_laplace_note|KEEP||approximation note
mixture_ord_degenerate_check|KEEP||ran on 1 case
nl_flat_message|FOLD|R1|its alias warning becomes frmtmb_cert_undetermined; its blanket SE drop (se_explained = nl_flat) is replaced by a per-parameter one (dcert MEDIUM)
nl_limit_message|FOLD|R1|its class becomes a certificate reason
", sep = "|", header = TRUE, stringsAsFactors = FALSE, strip.white = TRUE,
  quote = "", comment.char = "")
miss <- setdiff(inv$path, pf$path); extra <- setdiff(pf$path, inv$path)
if (length(miss) || length(extra)) stop("paths without a fate: ",
  paste(miss, collapse = ","), " | fates without a path: ", paste(extra, collapse = ","))
jp$path <- short(jp$path)
dec$switch <- as.character(dec$switch)
decs <- do.call(rbind, lapply(split(dec, dec$switch), function(x) data.frame(
  switch = x$switch[1], decide_runs = nrow(x),
  decide_effects = paste(names(table(x$effect)), table(x$effect), sep = "=", collapse = " "),
  stringsAsFactors = FALSE)))
out <- merge(inv[, c("group", "path", "lines_with_helpers", "n_classes")],
             jp[, c("path", "ran", "ran_cases", "acted", "act_cases", "ctl_sec")],
             by = "path", all.x = TRUE)
out <- merge(out, decs, by.x = "path", by.y = "switch", all.x = TRUE)
out <- merge(out, pf, by = "path")
out <- out[order(out$group, out$path), c("group", "path", "lines_with_helpers",
  "ran", "ran_cases", "acted", "act_cases", "ctl_sec", "decide_runs",
  "decide_effects", "fate", "round", "reason")]
write.table(out, "dev/design-d089/dsynth-retire-paths.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
cat("\npath fates:\n"); print(table(out$fate))
cat("lines with helpers by fate:\n"); print(tapply(out$lines_with_helpers, out$fate, sum))

# ----------------------------------------------------------- class fates
# The certificate's classes (design section "The certificate"):
#   frmtmb_cert_short        warning  not certified: the value
#   frmtmb_cert_undetermined warning  not certified: a direction the data
#                                     do not determine
#   frmtmb_cert_se           warning  not certified: standard errors
#   frmtmb_cert_edge         message  certified, with named parameters at
#                                     an edge (their SE does not exist)
#   frmtmb_cert_moved        message  the start check found a higher point
#                                     and the fit reports it
# fate: RENAME-<new class> (retired; its reason becomes a field of the
# new class; BREAKING), KEEP (out of the certificate's scope, or no
# corpus case to move it), KEEP-SUB (kept as a subclass of the new
# class, so code that catches either works).
cf <- read.table(text = "
class|fate|reason
frmtmb_conv_code|RENAME-frmtmb_cert_short|local verdict
frmtmb_conv_gradient|RENAME-frmtmb_cert_short|local verdict
frmtmb_conv_gradient_nonfinite|RENAME-frmtmb_cert_short|local verdict
frmtmb_converged_at_max|RENAME-none|a stop measured at the maximum is certified; no condition
frmtmb_nl_multistart_unsettled|RENAME-frmtmb_cert_short|starts disagree
frmtmb_nl_local|RENAME-frmtmb_cert_short|proved local only
frmtmb_nl_saddle|RENAME-frmtmb_cert_short|stop at a saddle
frmtmb_nl_pole|RENAME-frmtmb_cert_short|stop at a pole
frmtmb_nl_pole_wall|RENAME-frmtmb_cert_short|stop at a pole wall
frmtmb_nl_pole_carried|RENAME-frmtmb_cert_short|pole carried
frmtmb_nl_pole_refused|RENAME-frmtmb_cert_short|escape refused
frmtmb_ald_local|RENAME-frmtmb_cert_short|proved local only
frmtmb_laplace_sawtooth|RENAME-frmtmb_cert_short|a higher point on the sawtooth; no corpus case
frmtmb_autoscale_starts|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_nl_multistart|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_nl_restart|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_nl_pole_start|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_mixture_step_start|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_mixture_swap|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_prior_multistart|RENAME-frmtmb_cert_moved|another start's point reported
frmtmb_boundary_fit|RENAME-frmtmb_cert_edge|grouped sd at 0; keeps its class under check_se = stop
frmtmb_limit_fit|RENAME-frmtmb_cert_edge|coefficient at the end of its range
frmtmb_gp_basis|RENAME-frmtmb_cert_edge|message form only when the starts agree (dcert MEDIUM: certifies short gp fits); warning form to frmtmb_cert_short
frmtmb_gp_white|RENAME-frmtmb_cert_edge|as frmtmb_gp_basis
frmtmb_separation|RENAME-frmtmb_cert_edge|maximum at infinity, raised as a warning as in 0.88.0; not under a proper prior on the coefficient (dsynth SE run, d-sep-linear-prior)
frmtmb_nl_limit|RENAME-frmtmb_cert_undetermined|a direction the data do not determine
frmtmb_joint_lossy|RENAME-frmtmb_cert_se|SE reason
frmtmb_ord_unplaced|RENAME-frmtmb_cert_se|SE reason
frmtmb_ald_no_se|KEEP-SUB|policy class of every asym_laplace fit; subclass of frmtmb_cert_edge
frmtmb_latres_dispersion|KEEP-SUB|subclass of frmtmb_cert_edge
frmtmb_frechet_nu_edge|KEEP-SUB|family edge; subclass of frmtmb_cert_edge; no corpus case
frmtmb_frechet_nu_near_edge|KEEP-SUB|as frmtmb_frechet_nu_edge
frmtmb_gev_xi_edge|KEEP-SUB|as frmtmb_frechet_nu_edge
frmtmb_gev_xi_near_edge|KEEP-SUB|as frmtmb_frechet_nu_edge
frmtmb_gev_xi_nonregular|KEEP-SUB|as frmtmb_frechet_nu_edge
frmtmb_quad_runoff|KEEP|no quadrature case in the corpus
frmtmb_quad_unsettled|KEEP|no quadrature case in the corpus
frmtmb_gp_nugget|KEEP|boundary note; no corpus firing
frmtmb_prior_unbounded_local|KEEP|no corpus firing
frmtmb_ill_design|KEEP|fired on 20 wrong draws, 0 right (dcert 6.3)
frmtmb_discrete_loglik|KEEP|fit failure
frmtmb_fit_error|KEEP|refused level
frmtmb_autoscale_prefit_error|KEEP|refused level
frmtmb_gp_laplace|KEEP|approximation; the corpus does not score it
frmtmb_latres_laplace|KEEP|approximation
frmtmb_mi_laplace_error|KEEP|approximation
frmtmb_quad_unanchored|KEEP|approximation
frmtmb_quad_bound|KEEP|approximation refusal; no quadrature case
frmtmb_quad_kinked|KEEP|approximation refusal; no quadrature case
", sep = "|", header = TRUE, stringsAsFactors = FALSE, strip.white = TRUE,
  quote = "", comment.char = "")
cls$fate <- cf$fate[match(cls$class, cf$class)]
cls$reason <- cf$reason[match(cls$class, cf$class)]
oos <- is.na(cls$fate) & cls$scope %in% c("input", "api", "postfit", "cost")
cls$fate[oos] <- "KEEP"
cls$reason[oos] <- paste0("out of the certificate's scope (", cls$scope[oos], ")")
if (any(is.na(cls$fate))) stop("classes without a fate: ",
  paste(cls$class[is.na(cls$fate)], collapse = ","))
extra <- setdiff(cf$class, cls$class)
if (length(extra)) stop("fates without a class: ", paste(extra, collapse = ","))
oc <- merge(cls[, c("class", "kind", "group", "scope", "fate", "reason")],
            jc[, c("class", "fired_defect_wrong", "fired_defect_right", "fired_control")],
            by = "class", all.x = TRUE)
# punch list item 6: the condition type after the design. The new
# classes: cert_short, cert_undetermined, cert_se warnings; cert_moved a
# message; cert_edge a message where 0.88.0 raised a message, and a
# warning where 0.88.0 raised a warning (so an edge class never changes
# type); KEEP and KEEP-SUB keep their kind.
new_kind <- function(fate, kind) {
  to <- sub("^RENAME-", "", fate)
  ifelse(to %in% c("frmtmb_cert_short", "frmtmb_cert_undetermined", "frmtmb_cert_se"),
    "warning", ifelse(to == "frmtmb_cert_moved", "message",
    ifelse(to == "none", "none", kind)))
}
oc$new_kind <- new_kind(oc$fate, oc$kind)
# gp_basis and gp_white: the message form goes to cert_edge, the warning
# form to cert_short, so both forms stay
oc$new_kind[oc$class %in% c("frmtmb_gp_basis", "frmtmb_gp_white")] <- "message,warning"
oc$type_change <- oc$new_kind != oc$kind
oc <- oc[order(oc$fate, oc$group, oc$class), ]
write.table(oc, "dev/design-d089/dsynth-retire-classes.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
cat("\nclass fates:\n"); print(table(sub("-frmtmb.*", "", oc$fate), oc$scope))
print(table(oc$fate))
cat("classes renamed that fired on the corpus:",
    sum(grepl("^RENAME", oc$fate) & !is.na(oc$fired_defect_wrong)), "\n")
cat("\nclasses whose condition type changes (0.88.0 kind -> design kind):\n")
print(oc[oc$type_change, c("class", "kind", "new_kind", "fate",
                           "fired_defect_wrong", "fired_defect_right")], row.names = FALSE)
cat("DSYNTH RETIRE DONE\n")
