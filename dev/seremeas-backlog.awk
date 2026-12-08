# Lane seremeas: add the CLOSED lines under the items this lane closed and
# the lane's filed items above "## Filed at the 0.87.0 release", keeping
# the file's CRLF line endings.
#   awk -f dev/seremeas-backlog.awk dev/test-backlog.md > out
BEGIN {
  c[5608] = "fixed: a group log sd whose row overflows at zero is \"boundary\" (se_boundary_names()); predict() draws with it held at zero; test-se-axis.R."
  c[5615] = "fixed with 5712: where the repair cannot reach the inner block, the inner rows are NaN with reason \"repair\" and every reader warns; test-se-axis.R."
  c[5656] = "fixed: fitted() warns when the covariance it would propagate is not finite (fd_se_nonfinite_warn()); test-se-axis.R."
  c[5679] = "fixed: a row tier 3 would empty on its floor, or with a diagonal not positive, is asked without a noise estimate; test-se-axis.R."
  c[5692] = "fixed: the gate is the Hessian's best resolution (se_axis_res, 1e4), not the largest diagonal; 0 of 20 draws lose the threshold; test-se-axis.R."
  c[5703] = "fixed: each cross term is judged on sqrt(w_ii |H_jj|); 0 of 20 draws lose the threshold; test-se-axis.R."
  c[5711] = "fixed: a quarter step (gradient and objective) is checked too, and the bound under Taylor's model and its blind spot are documented; the period-2048 mock is refused; test-se-axis.R."
  c[5721] = "fixed: summary() warns where a NaN it shows has nothing lost, and warn_nonfinite_cov() is not used up under frmtmb's own suppressWarnings(); test-se-axis.R."
  c[5726] = "fixed: diagnose()$pdHess is of the measured Hessian and `remeasured` names the rows; test-se-axis.R."
  c[7156] = "fixed for frm_linpred() (fitted(dpar =), conditional_effects() through it) and hypothesis(); predict()'s draws filed; test-se-limit.R."
  n = 0
  f[++n] = "## Filed in the round of 2026-12-05"
  f[++n] = ""
  f[++n] = "### From lane seremeas"
  f[++n] = ""
  f[++n] = "Record: `dev/seremeas-findings.md`."
  f[++n] = ""
  f[++n] = "- **MEDIUM. predict()'s draws at a row a limit direction moves keep a"
  f[++n] = "  finite spread.** The non-local test of a limit direction"
  f[++n] = "  (jc_limit_extrap()) now runs on fitted(), frm_linpred() and"
  f[++n] = "  hypothesis(), not on the draws: on the ZIP `zi ~ x + z` fit of"
  f[++n] = "  test-se-limit.R (seed 31, zi_x at its end) predict() at (x, z) ="
  f[++n] = "  (1, 1), (1, 0.8), (1.5, 0.9) gives Est.Error 1.36, 2.52, 2.54 with no"
  f[++n] = "  warning, where zi goes from about 0.9 to 0 over the level range and"
  f[++n] = "  fitted() is NaN (`dev/seremeas-routes.R lane`). A dpar with a"
  f[++n] = "  reporting hook (a mixture weight) and the category probabilities of"
  f[++n] = "  an ordinal or categorical fit are not asked either."
  f[++n] = "- **LOW. diagnose() says every other standard error is NaN where they"
  f[++n] = "  are finite.** On the cumulative REML fit of x..x^5 with `(1 | g)`"
  f[++n] = "  whose group log sd runs to -354.9 (seed 2), its flat-parameter note"
  f[++n] = "  says \"every other standard error is NaN because the Hessian cannot be"
  f[++n] = "  inverted\" beside seven finite coefficient standard errors"
  f[++n] = "  (`dev/seremeas-cum5.R lane readers 2`)."
  f[++n] = "- **LOW. fitted() shows NA, not NaN, for a standard error lost to a"
  f[++n] = "  covariance that is not finite.** fit_fd_se() returns NULL there and"
  f[++n] = "  its callers fill NA, where frm_linpred() and vcov() show NaN, which"
  f[++n] = "  the package reserves for a lost standard error (the short stop of"
  f[++n] = "  test-se-axis.R)."
  f[++n] = ""
}
/^## Filed at the 0.87\.0 release \(2026-12-05\)/ {
  for (i = 1; i <= n; i++) print f[i] "\r"
}
{
  print
  if (FNR in c) {
    print "  CLOSED in the round of 2026-12-05 (lane seremeas): " c[FNR] "\r"
  }
}
