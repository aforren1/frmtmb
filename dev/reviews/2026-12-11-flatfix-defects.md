# Review: flat-rule defect fixes A to C and the quadrature settle fix D (2026-12-11)

Build: rellib-r30, frmtmb.rdb 2026-12-11 19:11:10 (the 15:36 flat install
plus the 19:10 quadrature install). Tree: frmtmb-wt-rel089, uncommitted.
Reference BLAS, and OpenBLAS 0.3.32 with LAPACK (4 threads, CORETYPE
unset): a copy of R built by dev/ciharden-openblas.sh into
`dev/rel089-flatfix/review/ob/`, because dev/ciharden-out/ was removed.

Scripts: `dev/rel089-flatfix/review/probe11.R` to `probe16.R`, drivers
`driver-v4*.sh`. Logs: `dev/rel089-flatfix/review/out/v4/`. Waiting
standard-error checks were made by mocking `se_check_at_fit()` in the
session (as test-cert-flat.R does), or occur naturally (12 outer
parameters, fewer than 192 evaluations).

## Verdict: MERGEABLE AFTER PUNCH LIST

D is right. C does what it says and clears nothing that the
standard-error check does not name. A and B each hold more than their
verdict covers. A can hide an exact flat direction at fit time. B leaves
finite standard errors that the verdict calls meaningless, and those
numbers depend on the BLAS. Two problems that are older than this diff
showed up while checking B. One is a silent wrong value: a standard error
of 0 on the reference BLAS. Neither blocks this diff. Both go in the
backlog.

## Punch list

**P1 MEDIUM (A). A gp() record holds every block with the same label,
across responses, dpars and nlpars.**
`cert_flat_gp_terms()` matches `group_name`. That is `gp_term_label()`
plus a by-level suffix, which leaves out the response, the dpar, the
nlpar, `c` and `cov`.

Construction (probe13.R, "ys s2, mv, SE check WAITING"):
`mvbf(bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)), bf(y2 ~ gp(x, k = 6)))`.
- ys has two fields that are not white (sd 1.108 each, lscale 0.633). Their
  basis and kernel are identical, so the two sds trade exactly. The
  objective along the sd circle changes by at most 8.5e-14.
- y2's field ends at its white limit. The gp_basis record names
  "gp(x, k = 6)".
- That record holds ys's two sds and length scales. The flat reading
  without the term hold is -9.51e-7, so the test would flag it. With the
  hold it is 0.932.
- The certificate at the fit is "edge". SE first does not run, because the
  reading is no longer flat.
- At the first standard-error use, the standard-error check names
  theta_1 and theta_3 (lost_se). That catch depends on the check's tier 3
  reaching 1e-9 on the alias. In the round-1 probe6 it did not.
- The same fit with the check at the fit gives "se" at the fit.

A fixed effect is never held by A: only the theta positions of gp() and
hsgp blocks are held. A fixed-effect alias therefore stays in the free set.
In the nonlinear alias `yn ~ a * exp(b * z)` with z = 1 and `a ~ gp(x, k = 6)`:
- The objective along (a * c, b - log c, sdgp(a) * c) is flat to 2.8e-14
  (A1solo).
- The standard-error check names a and b. The gp verdict covers sdgp(a).
- Nothing is left unexplained.

Fix: have gp_basis_message() and gp_exact_white_message() carry the
blocks they judged (theta positions, or a label qualified by response,
dpar and nlpar). Hold only those blocks. The record text has the same
ambiguity: "terms gp(x, k = 6), gp(x, k = 6)" (A3, A4) does not say which.
Add a collision case to the test "a gp() verdict's term holds its sd and
length scales". Its forms avoid collisions on purpose
(`gp(x, k = 6)` against `gp(z, k = 6)`).

**P2 MEDIUM (B, needs main's decision). The ord_unplaced record's
step-function component keeps finite standard errors that the warning
calls meaningless.**
probe15.R gives the same numbers on 0.88.0 (rellib-r29) and on the build:

| | reference BLAS | OpenBLAS 0.3.32 |
|---|---|---|
| mu1_Intercept[1] | 1.75e5 | 1.96e4 |
| mu1_Intercept[3] | 7.28e135 | 3.78e4 |
| mu1_x | 4.79e4 | 1.64e4 |

- fixef(), summary() and confint() print intervals from these numbers,
  for example mu1_Intercept[3] within +-1.43e136 on the reference BLAS.
- Everywhere else, a verdict that says a standard error does not exist
  shows NaN: the gp() white limit, a boundary, the flat verdict, a
  separation and a standard error the check lost.
- Before B, three of these were NaN only because the flat test named them
  a second time.

Answer to question 2: no, it is not acceptable. Of the parameters the
record names, those that a step-function component moves (its mu, disc
and thresholds) should be NaN in vcov() and summary(). The reason should
be the record's own, through the path cert_flat_lose() uses. This is the
same behavior as 0.88.0, so it is not a regression. It is still the one
place where a verdict's words and vcov() disagree.

**P3 LOW (B). The record holds every threshold of a component that runs
off, not only the threshold that runs off.**
- The fit names components 2 and 3 for "a threshold no row is near" (1200
  and 735). The record holds all six of their thresholds. The flat test
  then reads 4 of 14 outer parameters: mu2_x, mu3_x, theta1 and theta2.
- The placed thresholds (mu2_Intercept[1], [2], mu3_Intercept[2], [3])
  have standard errors of 0.43 to 1.07 and are identified. With only
  component 1 and the two lost thresholds held, the reading is 0.0162 on
  both BLAS (probe16.R).
- No harm on this fit. Hold only the threshold that each ending names: the
  one no row is near, the collapsed pair, or the cs() pair.

**P4 LOW (D). Two Newton thresholds for one quantity.**
- quad_settle() settles a failure-code stop at a Newton gain of at most
  1e-5 (`quad_settle_tol`), with no allowance for flat directions.
- The fit-end convergence check calls the same tape "at maximum" up to
  `conv_at_max_tol` = 2e-5 plus `flat_bound`.
- For a gain between the two, `frmtmb_quad_unsettled` says "the reported
  estimate is not the maximum" while the certificate says certified with
  a newton check. That warning is not a certificate record, so nothing
  reconciles them.
- Before D, this contradiction covered every failure-code stop. D narrows
  it. Use conv_headroom() or `conv_at_max_tol` in quad_settle(), or make
  the warning a certificate record.

## Answers

### 1. A: can a gp record hold out a truly flat direction it does not explain?

Yes, through a label collision (P1). Within the block it names, no: the
sd and length scales are the white limit's own direction. A fixed effect
is never held by A. An exact intercept alias with the gp mean cannot
occur in the outer objective, because the field's coefficients carry an
N(0, 1) prior. A nonlinear scale alias that moves sdgp is named by the
standard-error check (A1solo).

### 2. B: the mixture pin

Finite but meaningless standard errors under a warning are not
acceptable (P2).

Do mu2's OpenBLAS values come from a direction that was truly flat? No.
- The rule before B named only mu1_x, mu1_Intercept[1] and the first gap,
  on both BLAS (probe11 B, probe12).
- On OpenBLAS, with the flat directions removed (flat_kept_cov()), the
  outer variances of mu2_x and mu2_Intercept[1] are 0.8137 and 1.155. The
  check's own values are 0.902^2 and 1.075^2, the same to 4 digits.
- With component 1 held, the rest reads 0.0162.
- The NaN before came from vcov()'s brms block, not from the outer
  covariance. Under the rule before B, the OpenBLAS outer `cov.fixed` has
  finite mu2 entries. vcov() shows them as NaN because
  `brms_fixef_extra_vcov()` marks a row "lost" (hyp_prop_var(),
  jc_nonest()) when it projects onto the flat null directions above the
  tolerance. The flat eigenvectors carry small, sub-cut mu2 components on
  OpenBLAS and not on the reference BLAS. See Q2 below: it affects every
  flat verdict, not this fit only.

### 3. C: can SE first clear a truly flat fit?

It clears what the forced analysis names, as on a fit whose check runs at
the fit. The verdict then moves from the fit to the first standard-error
use, and from "undetermined" to "se".
- Exact alias of two group sds (probe14.R): `(1 | g) + (1 | g2)`, g2 a
  relabeled g, eight covariates, 80 fits.
  - 61 waiting fits. On 2 of them the natural reading was in the band
    (-9.45e-7, -5.71e-7). SE first ran, the analysis lost theta_1 and
    theta_2 ("flat"), and the fit read "certified" at frm() with nothing
    said. print() and vcov() then gave "se" (lost_se).
  - On the other 59 waiting fits SE first never ran: the natural reading
    was outside the band, so the certificate read "certified" at frm()
    and "se" after the first use. The 19 fits checked at the fit read
    "se" (18) or "undetermined" (1) at frm().
  - All 80 fits are reported at or after the first use; none stays
    certified.
- The polynomial fit `reparam_edge_fit(8, 1)` construction: SE first,
  re-read 1 ("design"), certified at the fit, "edge" after, on both BLAS.
- The nonlinear ridge with the check waiting (seeds 77 and 81, kt 40, both
  BLAS): SE first ran and the fit stayed undetermined, the same as with the
  check at the fit.
- Two same-label gp fields, solo, check waiting (probe13 s1, s2): SE first
  ran, the analysis lost the two sds, "certified" at the fit, "se" after.

I found no case where SE first drops a flat direction that no verdict then
names. The cost is timing: `fit$cert$level` is "certified" until the
first use. That is the documented deferral.

### 4. D: readers of the convergence code

None warns or certifies wrongly on a Newton-settled fit. The estimate is
unchanged: before D the same branches stopped at the same `par`. Only
`settled` changes.

Checked on the skew-normal f1 of test-quadrature-defects.R (probe11 D):
- code 1 ("false convergence (8)"), logLik -244.1004663063, quiet;
- evidence: newton_gain 3.19e-7, at_max TRUE;
- certificate "Certified (local: code, gradient, newton, se, flat)";
- diagnose() prints the code, the Newton gain and the certificate.

Readers:
- **cert_evidence() `code`** (cert.R:719): reported. The level comes from
  the fit-end check.
- **Fit-end convergence check** (fit.R:7999 to 8060): measures the Newton
  room on the fit's tape, which is the rule at the estimate. It is stricter
  than D, because it adds `flat_bound` (see P4).
- **se_boundary_stop()** (se-check.R:5883): measures conv_headroom().
- **Separation text** (se-check.R:4706): appends the message only.
- **diagnose()** (confint.R:1827, 1881): prints the code. The `clean`
  line is not used when a certificate exists.
- **print() and summary()**: the certificate line only.
- **frm_allfit()**: the log-likelihood decides; it shows "agrees; code 1".
- **frm_bootstrap()** (bootstrap.R:140): `converged = code == 0`, so a
  settled replicate counts as not converged. This already held for every
  code-8 stop at a measured maximum.
- **mixture_ord_degenerate_check() would_run** and mixture_starts():
  `code == 0`. Both are older than D and read the code the same way for
  any code-8 stop.
- **Internal decisions** (newton_polish, par_template ranking, gp_start,
  autoscale, fit-open-ends, the restart and natural-finish branches in
  fit.R): they read intermediate optima and run before quad_settle()
  reports.
- **Extensions**: no R file in extensions/*/R reads `opt$convergence`.

The point reported in the gain-within-tol branch is right. `par` is where
`fz` was taped and where the gain is read, so the estimate, the objective,
the gradient and the tape the certificate reads are all at one point.
`op$par` is a stop on a failure code. The rules taped at its two ends
agree within 1e-5, so moving the estimate there gains nothing that can be
measured, and a Newton reading of `op$par` on the rule taped at `par` would
be off its anchor.

### 5. Other

- The evidence checks out. The flatfix-{plain,gated}.sum scans show 586 of
  586 with fail 0 and err 0, and qsfix-{gated,plain}.sum show 55 of 55
  with warn 0. qsfix-flat.sum shows test-cert-flat.R at 1028 passes. In
  joinH.log, the two fixes show the same cost as before. In
  nestq-qsfix-acc.txt the lane has 0 runs above the reference.
- After D, only the 55 quadrature files and 3 flat files ran. That covers
  every test file that names quadrature, extensions included (quad.jobs
  lists eam, latent, sample, spatial).
- NEWS and `?frmtmb-certificate` say that a gp() verdict "holds that
  term's sd and length scales". With P1 open, that is wider than the term.

## Older than this diff (backlog, not blocking)

**Q1 HIGH, silent wrong value.** On the reference BLAS, a threshold the
check lost ("flat") shows a standard error of 0. The mixture's
mu3_Intercept[1] reads 0 in vcov(), and fixef() and summary() give an
interval of zero width [-735.74, -735.74]. It is the same on 0.88.0
(probe15-r29-ref.log). OpenBLAS shows NaN. The path is
`brms_fixef_extra_vcov()`, `tcrossprod(A %*% root)`: the lost rows of the
root are zero, and the `lost` mark from jc_nonest() does not fire on this
BLAS.

**Q2 MEDIUM.** vcov()'s brms block on OpenBLAS sets NaN on rows that a
flat verdict does not name. The cause is jc_nonest()'s projection
tolerance against flat null vectors that carry sub-cut components
(probe12: mu2_x and mu2_Intercept[1] are finite in `cov.fixed`, NaN in
vcov()). This held for every flat verdict in the V3 build. B hides it on
this fit only.

**Q3 LOW.** On fits with random effects, the natural reading misses an
exact variance alias. Of 80 fits of two aliased sds, 55 read at or above
1e-6 and 20 below -1e-6, so only 5 were in the band (probe14). A waiting
fit then reads "certified" until the first use. The deferred check named
the alias on all 80.
