The one fit gap.R counts as flagged on the final build is test-se-limit.R's
poisson `y ~ x` with two counts 1e-3 apart at x = 15, coefficients that run
off together along a ray level to 1e-6 (a finite maximum): 1.22e-8 in the
design's coordinates, "undetermined", with (Intercept) and x NaN; at a
difference of 1e-4 and 1e-5 the SE check loses the same two as "flat"
(review F3). An earlier version of this paragraph named the file's
asym_laplace() fixture; that one reads -Inf (zero AD diagonal) and is
"edge".

The gap, corrected (review F5). Kind A fits cleared by the design reading
read at least 0.0772 there (test-slope-center.R, `y ~ 1 + (1 + x | g)`; awk
over `out/v3/`). Every true flag on the corpus stands in natural
coordinates (38 draws: 20 d-alias-ri-reml, 18 d-nl-ridge-weakprior at most
6.66e-7), so the factor 1.2e5 an earlier version gave compares two
different readings. In the design's coordinates the reviewer's true
aliases read at most 1.15e-7 in absolute value (alias seeds 2, 4, 7 ML and
5 ML with a zero-variance term, `review/out/probe2.log`): against 0.0772 a
gap of 6.7e5 on that small set, same reading on both sides. The "se"
route has no ratio of its own; after the punch list it clears only where
the SE check's own spectrum has no eigenvalue below 1e-6. 1e-6 is not
moved.

Tests on the build before the punch list: the 11 files and the other files
where the flat test acts (`dev/release/rel089-flatfix-focus4.log`, 25
files): fail 0 err 0 on all 25; five let a correct flat verdict through.
The whole-suite scan of the final build is the consolidator's full tiers
(driver 1's scan, 586 of 586, and scan2 on the withdrawn build ran before
the last edits).

## Flat fix: punch list (review dev/reviews/2026-12-10-flatfix.md)

Main's decisions of 2026-12-10, items 1 to 8.

1. HIGH (F1). "Kept by tiers 3/4" clears a flat reading only where the SE
   check's own spectrum (`an$ev`, at unit diagonal) has no eigenvalue below
   `cert_flat_tol` of its largest. The reviewer's probe6 construction (the
   alias plus `(1 | h)`, h a 12-level factor without variance):
   `dev/rel089-flatfix/punch-probe6.log`, 6 of 6 fits "undetermined"
   (REML seeds 3, 4, 6 and ML 3, 6; ratios 8.72e-9 to -7.74e-11), sd_g and
   sd_g2 named and NaN; ML seed 4 "se" (tier 3 lost the pair itself).
   Pinned in test-cert-flat.R ("an alias beside a group sd at zero is still
   flat", seed 3 REML, 20 ulp draws). test-se-reparam.R's nearly
   unidentified nonlinear body now reads "undetermined" (natural 6.06e-14,
   the SE check's tier-3 spectrum 6.01e-14, its design reading refused for
   asymmetry). The objective along the flat eigenvector
   (`dev/rel089-flatfix/punch1.R`, `punch1.log` (a)) is not constant: it
   rises by 0.51 at 1 percent of the step one reported SE spans, 51 at 10
   percent, 5125 at the full step (relative 8.0e-5, 8.0e-3, 0.80). The
   direction is curved: the verdict there is wrong. Main's instruction for
   this case: stop and report. Not resolved here; the file's allowance is
   not changed, and its fit lets the undetermined warning through.
2. MEDIUM (F2). `sdr_flat_lost()` gives the parameters not otherwise lost
   the inverse of the verdict's Hessian with the flat directions removed
   (`flat_kept_cov()`, `W (W' H W)^-1 W'`, W the complement of the
   directions at unit diagonal), shown and propagated, and a factor where
   the sdreport had one. d-nl-ridge-weakprior draw 0 (`punch1.log` (b)):
   theta_1 0.3048 (0.305 in the review; 15.77 before), c0_x 0.03297, sigma
   0.08333, c0, a and k NaN. d-alias-ri-reml draws 0 to 4 (`punch1.log`
   (c)): sigma 0.04311, theta_1 and theta_2 NaN, fitted() through both
   terms 0.1655 0.16432 0.16694 0.17189 (the review's stub-build values),
   through `(1 | g)` alone NaN, with no group term 0.13077 0.12902 0.13211
   0.13895.
3. LOW (F3). The backlog line names the poisson two-count fit (above and
   below).
4. LOW (F4). NEWS: the folded-edge bullet says a short gp() fit loses the
   "Boundary fit" message only where a check says it is short. The
   "Boundary fit" item in `dev/test-backlog.md` is reopened under its
   CLOSED line.
5. LOW (F5). The gap statement above.
6. LOW (F6). `?frmtmb-certificate` and NEWS no longer say the SE check
   "measured as curved"; R/cert.R's lines reflowed; the step comments in
   `cert_flat_check()` say why; `?frmtmb-certificate` says NA in
   summary()'s random-effect table.
7. The whole-suite scan of the final build is the consolidator's full
   tiers.
8. The five files' allowances add the flat verdict's text
   ("the data do not determine a combination"), each with a comment
   saying why: test-se-lost-re-predict.R, test-se-conv.R, test-cs-factor.R
   (its comment corrected: the middle monotonic step shifts every
   threshold for m >= 3 alike, which cs(mc) spans), test-ordbeta.R,
   test-fit-restart.R. The flat test may or may not fire by platform on
   ordbeta, so the allowances allow and do not require.

Runs of the punch-list build: `dev/rel089-flatfix/driver5.sh`
(`driver5.log`; the 25 files, `dev/release/rel089-flatfix-focus5.log`;
accept.R on the six cases, `out/accept5/`). PENDING below.

### Backlog lines

- MEDIUM. **A short gp() fit reads, at its point, as a field at its
  basis's white limit.** d-gp-hbypois and d-gp-hsgp-sigz (40 silent
  draws, short of a maximum 1.6 and 35.5 higher elsewhere) give the
  gp_basis edge and the boundary (gpwhite) on exactly the sdgp and lscale
  that the flat test reads at 1.35e-8 and 1.08e-9; test-gp-white-limit.R
  pins the same reading as a correct edge. Nothing at the point separates
  them; a search from other starts would (R2).
- LOW. **The flat verdict falls back to its natural reading where the
  design reading is too asymmetric to trust**, and clears it on the SE
  check's word only where the SE check's own spectrum has no eigenvalue
  below 1e-6. test-se-reparam.R's nearly unidentified nonlinear body
  (natural 6.06e-14, design reading asymmetric by 6.6e-3) is then called
  undetermined though the objective curves along the direction (item 1).
- LOW. **A poisson fit whose coefficients run off together along a ray
  level to 1e-6 reads undetermined.** test-se-limit.R's `y ~ x`, two
  counts 1e-3 apart at x = 15: a finite maximum, 1.22e-8 in the design's
  coordinates, (Intercept) and x NaN; at 1e-4 and 1e-5 apart the SE check
  loses the same two as "flat" and the level is "SE". Defensible; the two
  verdicts should agree.
- LOW. **nl_limit carries no parameters, so the flat test names its
  direction again.** test-fit-restart.R's binomial Michaelis-Menten fit
  (Vm 3.1e7, K 1.1e8, code 1): one condition with nl_limit (pars empty)
  and the flat verdict on Vm and K (1.22e-9). nl_limit should name its
  parameters so the flat test holds them (review F8).
- LOW. **The verdict on an exact alias depends on the start.**
  d-alias-ri-reml from log sd_g2 starts of -4, -8, -12 reaches the same
  objective (281.72031059) and ends "certified" (sd_g2 0.018, ratio
  3.06e-4, theta_2 SE 5583), "edge" and "edge" (sd_g2 3e-4 and 6e-6)
  (review question 1, `review/out/probe1.log`). A limit of the 1e-6
  reading near a boundary (R2).
- LOW. **The flat text opens "At the optimum" on a stop the certificate
  calls short** (test-fit-restart.R's pole carried by one row). Say "At
  the reported point".
