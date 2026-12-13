### The rule (R/cert-flat.R, R/cert.R `cert_build()`, R/se-check.R)

1. One direction, one verdict (kinds B, C). `cert_flat_explained()`: the
   SE check's lost parameters (any reason), se_explained_pars() (fit-end
   verdicts, separation), and the parameters of the certificate's other
   records except "short" and "moved", which cert_build() keeps on the fit
   (`cache$cert_named`). The test reads the Hessian of the rest, those held.
2. Kind A, read where the fit and the SE check judge a direction, only when
   the natural reading is flat and the fit's own Hessian is read (not a
   supplied `hess`): the SE check's tier-4 eigenvalues where it took the
   designs' coordinates; else `cert_flat_design()`, the first-pass
   `reparam_hessian(rich_all = TRUE)` along `reparam_basis()` with every
   full-rank design whitened (`cert_flat_kappa = 1`); last, a direction the
   SE check's tiers 3 or 4 kept (none of the named parameters lost) is
   resolved. `coords` ("natural", "design", "se") says which reading stood.
   Not the refined pass (reparam_hessian_refined()): its second pass scales
   a weak direction to unit curvature by its noise, which makes a flat one
   read curved. Not a Richardson Jacobian along M: on y ~ w1 * w2 at 1e5
   its asymmetry was 0.0107, while reparam_hessian() and M' H_ad M read
   0.999 and 0.985 (`debug-design.R`).
3. SE NaN: `cert_flat_lose()` se_explain()s the named outer parameters and
   keeps them and the flat directions on the fit (`se_flat_named`,
   `se_flat_null`); `sdr_rescue()` (and a kept `cache$sdr`) applies the new
   `sdr_flat_lost()`: NaN rows in what vcov() and summary() show, reason
   "flat", the flat directions added to `se_null`, the propagation
   covariance kept. A first version held the parameters at their estimates
   (sdr_sep_lost(), unit null columns): test-se-lost-re-predict.R then
   lost the SE of a prediction through both aliased terms (2 failures);
   with the directions it keeps it (92 pass).
4. `check_se = "ignore"` skips the flat test (test-se-check.R's waiting
   check builds its fits that way and lets nothing through).
5. `cert_flat_check(fit, hess = NULL)` keeps lane flat's signature (lane
   cert's mocks in test-cert.R call it so; a first version that passed
   `explained =` from cert_build() made test-cert.R fail 3 and error 2).
   It gains an optional `explained`, a result field `coords`, and `pars`
   attributes `outer` and `null`.
6. Withdrawn after measurement: not reading the SE analysis at a stop the
   certificate calls short. It moved two SHORT-WARNED ridge draws back to
   flagged, and made three suites let a flat warning through that the
   first build did not (test-gp-white-limit.R's doubted stop beside a
   gp_basis_undetermined field, test-nl-family.R's bilinear b1 * b2,
   frmtmb.coupling's test-coherence.R at eta 16), scan2 below.

### Deviation for main (decided)

d-gp-hbypois and d-gp-hsgp-sigz: their flat parameters are the ones the
gp_basis edge and the SE check's gpwhite boundary name, so the flat test
does not fire and the level is "edge" with the "Boundary fit" message, as
on 0.88.0. test-gp-white-limit.R pins the same reading as a correct edge,
and no local reading separates the two (`probe-gp.R`). Main decided on
2026-12-10: "one direction, one verdict" stands; the two cases go to the
backlog (MEDIUM, "short of a maximum elsewhere", for R2).

### Measurements

Driver 1 (`driver.sh`, 09:30 to 10:44): accept.R on lane dcert's [CERT 6.4]
draws (`out/accept/`), timing.R on the 151 controls (`out/timing/`), the
whole-suite scan at 2 (`dev/release/rel089-flatfix-scan.log`). Driver 2
(`driver2.sh`, the withdrawn short-stop build): focus files, accept2, scan2.
Driver 3 (`driver3.sh`, final build): the 25 files where the flat test acts
(`focus4.jobs`), and accept.R on the six cases whose verdict the fix changes
or names (`out/accept3/`): verdicts and pars identical to `out/accept/` on
every draw both have (n-skewn-three-bodies ran 20 draws there, 5 in
`out/accept/`). The counts below are `join.R` on `out/accept/`
(`join.log`); kind A is `gap.R` (`gap.log`) on the probe rows of the final
build (`probe-driver.sh v3`).

<!-- BEGIN join -->
<!-- END join -->

<!-- BEGIN gap -->
<!-- END gap -->

Tests on the final build: the 11 files, test-cert-flat.R, test-cert.R,
test-separation-prior.R, test-se-precedence.R, test-quadrature-nested.R,
test-se-lost-re-predict.R and the other files where the flat test acts
(`dev/release/rel089-flatfix-focus4.log`, 25 files): fail 0 err 0 on all
25. Five let warnings through, each a flat verdict on a real alias or
flat direction that the file's allowance predates (scan1 let these and
40 more through):
- test-se-lost-re-predict.R (4): the two aliased group terms (the corpus
  case's construction), the flat verdict on sd_g, sd_g2;
- test-ordbeta.R (1): a mixture whose second component's cutpoints run
  out along a flat direction (xi2, kappa2, 9.7e-8), as the test's own
  comment says;
- test-fit-restart.R (1): a pole carried by one row (a, b, 1.2e-7, beside
  the short verdict);
- test-se-conv.R (1): "an alias under a prior is not taken as flat",
  (Intercept) and x at 4.5e-11, held only by the prior (the reading
  separation_held gives a separation a prior holds);
- test-cs-factor.R (1): mo() beside cs() (mom, thresholds, simplex).
Scan of the whole suite: driver 1's build (586 of 586) had 3 files not
clean: test-codemeta.R, test-cert.R and test-se-lost-re-predict.R, both
fixed (items 3 and 5); scan2 (the withdrawn build, 586 of 586) had only
test-codemeta.R. The final build differs from scan2's by item 6 alone,
and the 25 files it reaches are clean above.

### Backlog lines

- MEDIUM. **A short gp() fit reads, at its point, as a field at its
  basis's white limit.** d-gp-hbypois and d-gp-hsgp-sigz (40 silent
  draws, short of a maximum 1.6 and 35.5 higher elsewhere) give the
  gp_basis edge and the boundary (gpwhite) on exactly the sdgp and lscale
  that the flat test reads at 1.35e-8 and 1.08e-9; test-gp-white-limit.R
  pins the same reading as a correct edge. Nothing at the point separates
  them; a search from other starts would (R2).
- LOW. **The flat verdict falls back to its natural reading where the
  design reading is too asymmetric to trust**, unless the SE check's
  tiers 3 or 4 kept the direction. test-se-reparam.R's nearly
  unidentified body is resolved only by the tier-3 rule.
- LOW. **asym_laplace(): the flat test reads the location's zero AD
  curvature at a kink** on test-se-limit.R's fitted gaussian data
  (ratio 1.2e-8 in the design's coordinates, tier 1, no other record at
  the certificate's build), where ald_no_se says the same direction.
