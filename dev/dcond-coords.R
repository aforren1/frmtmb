# Lane dcond (design round d089), phase 1a, item 2: the coordinates map.
#
# For each stage of a fit, the coordinate system it works in, per model
# class. READ from the code at bb39de74 (file:line of the reading in
# `where`); the disagreements marked "run" are measured by
# dev/dcond-coords-probe.R and dev/dcond-axisgap-probe.R, the others are
# readings and hypotheses until run.
#
# Systems:
#   N  the taped outer vector: log sds, correlation charts, raw
#      thresholds, raw intercept, link-scale coefficients (C36..C40)
#   U  N / par_units, the diagonal product of C04, C05, C06, C07
#   B  opt_coords(): q = M^-1 p on each ill-conditioned design block
#      (C09), response unit inside a block, U elsewhere
#   S  the objective divided by the mean case weight when below 1 (C11)
#   O  an open prior end mapped to an infinite coordinate (C12)
#   P  the pre-fit's standardized frame (C02); its tape is the centered
#      tape of C16
#   C  a covariance block's centered coordinates (C17), U elsewhere
#   D  the SE design basis, reparam_basis() defaults (C21)
#   I  unit diagonal at the optimum, D^-1/2 H D^-1/2 (C22, C24)
#   W  integrated beta whitened, beta = T gamma (C27), inner only
#   G  a Gauss-Kronrod rule frozen at an anchor (C34)
#   E  each path's own step or unit (C31, C32, C43)
#
# Run: Rscript dev/dcond-coords.R > dev/dcond-out/coords.md
m <- function(stage, fixed, glmm, autoscale, reml, quad, where) {
  data.frame(stage = stage, fixed_effects_only = fixed, laplace_glmm = glmm,
             autoscale_route_b = autoscale, reml_or_profile = reml,
             quadrature = quad, where = where, stringsAsFactors = FALSE)
}
map <- rbind(
  m("start", "N (family initializers)", "N; sds in the response unit",
    "P's optimum mapped to N", "N; beta in W", "N, then the Laplace optimum",
    "R/fit.R:6794 make_start, R/autoscale.R:2054"),
  m("outer optimizer (nlminb)", "B x U, S, O", "B x U, S, O",
    "P (pre-fit), then B x U on the user's tape",
    "U (beta is inner)", "G frozen; nested: N in a trust box",
    "R/fit.R:4332 optimize_obj, :4668 opt_coords, :4095 run_optimizer"),
  m("outer optimizer (optim, L-BFGS-B)", "B, S; no U", "B, S; no U",
    "as nlminb but no U", "no U", "no U",
    "R/fit.R:4124 optim() gets no parscale"),
  m("outer optimizer (caller's function)", "N", "N", "N", "N", "N",
    "R/fit.R:4599 user_optimizer"),
  m("restart loop in optimize_obj", "|B' g| x units / fs",
    "|B' g| x units / fs", "same", "same", "same", "R/fit.R:4412"),
  m("second descent (nl body)", "B with the body's Jacobian", "same",
    "same", "skipped under W", "skipped", "R/fit.R:4809"),
  m("escapes (stationary, sd, smooth sd, mixture, prior, mo)",
    "through optimize_obj: B x U, S; starts in E",
    "same", "same, on the user's tape", "same", "on G, re-anchored",
    "R/fit.R:5183, :5670, R/fit-smooth-sd.R:52, R/mixture-starts.R:72"),
  m("Newton polish", "N with the AD Hessian; D when ill; S",
    "only when design kappa > 1e5: U (parscale) or D; S", "same",
    "same", "not run", "R/fit.R:5909"),
  m("reported point", "N", "N", "P's optimum mapped (route b) or N", "N",
    "N", "R/fit.R:1985 autoscale_route_b"),
  m("convergence check", "|g_N x U| vs grad_tol", "|g_N x U|",
    "|Ji' g_P x U| (0.88.0)", "|g_N x U|", "|g_N x U| on G",
    "R/fit.R:7741 check_convergence, R/autoscale.R:2695 fit_outer_gr"),
  m("headroom (Newton decrement)", "invariant; H in N (AD) or D",
    "invariant; H in U or C or D", "H in C", "H in U or D", "H on G",
    "R/fit.R:7085, :7316, :7508"),
  m("outer Hessian for SEs", "AD in N", "FD in U, steps outer_fd_steps",
    "FD in C on the centered tape", "FD in U", "AD of G",
    "R/se-check.R:45 fit_outer_hessian, :187 outer_fd_steps"),
  m("SE covariance", "tiers in I; D when unit-diag kappa > 1e8",
    "tiers in I; D", "J Hq^-1 J' (C), else tiers", "tiers in I",
    "tiers in I", "R/se-check.R:393, R/se-reparam.R:912, R/autoscale.R:3046"),
  m("SE axis re-measure", "not asked (AD Hessian is exact)",
    "N with U units", "skipped (Hessian in C)", "N with U units",
    "not asked (AD)", "R/se-check.R:2682"),
  m("SE eigen re-measures", "I", "I", "I", "I", "I",
    "R/se-check.R:2205, :2246, :2603, :2905"),
  m("inner problem", "none", "b in N; grad.tol / max unit (C08)",
    "same", "beta in W; b in N", "integrated by G",
    "R/autoscale.R:2297, R/se-reparam.R:358"),
  m("delta method to the user's scale",
    "E: steps relative to each value; eta steps 1e-5 max(1, |eta|)",
    "E", "E", "E", "E",
    paste("R/brms-shapes.R:555 fit_fd_se, :869;",
          "R/predict.R:4614 mean_eta_grad, :6295 ord_prob_se")),
  m("predict() SEs and draws", "joint covariance in N",
    "joint in N", "sparse solves in C", "sparse solves in W", "joint in N",
    "R/predict.R:18 get_joint_cov, R/joint-sparse.R"),
  m("profile confint", "B (no U)", "B (no U)", "B (no U, no C)", "B",
    "N", "R/confint.R:728 profile_run")
)
dir.create("dev/design-d089", showWarnings = FALSE)
utils::write.table(map, "dev/design-d089/dcond-coords.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE)
cat("<!-- BEGIN coords-map -->\n")
cat("| ", paste(names(map), collapse = " | "), " |\n", sep = "")
cat("|", paste(rep("---", ncol(map)), collapse = "|"), "|\n", sep = "")
for (i in seq_len(nrow(map))) {
  cat("| ", paste(unlist(map[i, ]), collapse = " | "), " |\n", sep = "")
}
cat("<!-- END coords-map -->\n")
