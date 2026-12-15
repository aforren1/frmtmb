# Lane r2cases (round R2): the gp() and T3 controls, smooth_sd_refit's design case, the R2 DEFECT cases

Status: DONE, uncommitted. Part 1: sections 1 to 4. Part 2 (cases for
the pruning round, each path on and off): section 5.

Base: a7d3a6d2 (frmtmb 0.89.1). Library: rellib-r31 (RTMB 3.0, TMB 1.9.27),
brms 2.24.0 in the user library. Every log header prints the three
(`fc_setup()` now prints RTMB, TMB and brms).

No package code changed. Files: `dev/fitcorpus/` (cases, data, README,
`lib.R`'s `fc_setup()`), `dev/r2cases-*`.

## Tooling change in dev/fitcorpus

- `lib.R` `fc_setup()`: takes `"<lane lib>;<base lib>"` (split on `;`)
  and prints RTMB's version and path, TMB's and brms's beside frmtmb's.
  No scoring rule changed.

## 1. The gate's controls per T3 class (before)

`dev/r2cases-classes.R` (fits draw 0 of every CONTROL on rellib-r31, reads
`cert_tier()` and the clauses it is built from). Log
`dev/r2cases-classes-before.log`, table `dev/r2cases-classes-before.tsv`:

<!-- BEGIN classes-before -->
```
TIERS by kind
    kind
tier CONTROL
  T1      11
  T2      83
  T3      29
  U       28

T3 CLASSES by kind (a case counts under each rule that fires)
           class CONTROL
 T3 or T4 family       8
  nonlinear body       0
      gp() block       0
    random slope      21
       mo() term       0

CLASSES DONE 151 cases; 29 T3; 0 errors
```
<!-- END classes-before -->

## 2. New cases (29)

Ids: `dev/r2cases-ids.txt`. Draw-0 probes on rellib-r31
(`dev/r2cases-probe.R`, logs `dev/r2cases-probe1.log`, `dev/r2cases-probe2.log`):

```
PROBE c-gp-exact-gau seed 9001 t 0.92 conv 0 obj 29.54041674 level certified W[] M[]
PROBE c-gp-hsgp-gau seed 9002 t 0.14 conv 0 obj 93.17231360 level certified W[] M[]
PROBE c-gp-exact-pois seed 9003 t 0.58 conv 0 obj 187.14963751 level certified W[] M[]
PROBE c-gp-ri-gau seed 9004 t 1.65 conv 0 obj 86.09168818 level certified W[] M[]
PROBE c-gp-hsgp-pois seed 9005 t 0.13 conv 0 obj 385.66654944 level certified W[] M[]
PROBE c-gp-2d-gau seed 9006 t 0.58 conv 0 obj 38.44018182 level certified W[] M[]
PROBE c-nl-asym-gau seed 9101 t 0.06 conv 0 obj -20.55716829 level certified W[] M[]
PROBE c-nl-mm-gau seed 9103 t 0.07 conv 0 obj -74.70094714 level certified W[] M[]
PROBE c-nl-pois seed 9104 t 0.04 conv 0 obj 319.73912832 level certified W[] M[]
PROBE c-nl-satur-gam seed 9106 t 0.09 conv 0 obj 192.35740279 level certified W[] M[]
PROBE c-mo-gau seed 9201 t 0.01 conv 0 obj 183.38219895 level certified W[] M[]
PROBE c-mo-pois seed 9202 t 0.00 conv 0 obj 545.32339678 level certified W[] M[]
PROBE c-mo-bern seed 9203 t 0.03 conv 0 obj 370.42049269 level certified W[] M[]
PROBE c-mo-ri-gau seed 9204 t 0.05 conv 0 obj 212.58889232 level certified W[] M[]
PROBE c-mo-cum seed 9205 t 0.03 conv 0 obj 503.44130787 level certified W[] M[]
PROBE DONE
PROBE c-ssr-f11-s5 seed 5 t 0.90 conv 0 obj 615.78505612 level certified W[] M[]
PROBE c-ssr-f11-s8 seed 8 t 0.34 conv 0 obj 588.88188826 level certified W[] M[]
PROBE c-ssr-f11-s14 seed 14 t 0.33 conv 0 obj 607.83245743 level certified W[] M[]
PROBE c-ssr-f11-s46 seed 46 t 0.38 conv 0 obj 597.49220699 level certified W[] M[]
PROBE c-ssr-smre-s20 seed 20 t 0.11 conv 0 obj 190.40692174 level edge W[] M[frmtmb_cert_edge]
PROBE c-ext-spat-sar-complete seed 9301 t 0.04 conv 0 obj 37.13716628 level certified W[frmtmb_spatial_warning] M[]
PROBE d-nl-ridge-band seed 1 t 0.06 conv 0 obj -49.52785680 level undetermined W[frmtmb_cert_undetermined] M[]
PROBE d-nl-ridge-weakprior-s78 seed 78 t 0.11 conv 0 obj 48.18338683 level certified W[] M[]
PROBE d-nl-ridge-weakprior-s79 seed 79 t 0.09 conv 0 obj 41.89829266 level certified W[] M[]
PROBE d-nl-body-asym seed 2 t 0.42 conv 0 obj -6371.43464301 level undetermined W[frmtmb_cert_undetermined] M[]
PROBE d-sn-nest-limit seed 20261212 t 70.20 conv 0 obj 154.65192760 level certified W[] M[]
PROBE d-alias-ri-ml8 seed 1 t 0.09 conv 0 obj 255.22663210 level certified W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 2 t 0.11 conv 0 obj 258.26779683 level se W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 3 t 0.14 conv 0 obj 266.59641760 level se W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 4 t 0.09 conv 0 obj 262.27073696 level certified W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 5 t 0.13 conv 0 obj 266.32239127 level se W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 6 t 0.09 conv 0 obj 262.53537156 level certified W[frmtmb_cert_se] M[]
PROBE d-alias-ri-ml8 seed 7 t 0.14 conv 0 obj 242.75286877 level undetermined W[frmtmb_cert_undetermined] M[]
PROBE d-alias-ri-ml8 seed 8 t 0.09 conv 0 obj 268.65673354 level certified W[frmtmb_cert_se] M[]
PROBE DONE
```

The two logistic controls first stopped at the default start ("The
nonlinear fit failed from its default starting values", scal = 0); they
now take a user start c(8, 4, 2), as nls() and nlme() ask for this body
(probe after the change: certified, no warning, 0.59 s and 0.14 s).

The alias construction (probe14) is warned on 8 of 8 seeds (frmtmb_cert_se
on 7, frmtmb_cert_undetermined on seed 7) at the first
SE use, both log sds NaN: right to the user. It is a NOREPRO case
(`n-alias-ri-ml8`), not a DEFECT.

### References (part 1)

Driver `dev/r2cases-refs.sh` (log `dev/r2cases-refs-driver.log`), then
`dev/r2cases-refs2.sh` for the two cases changed after it.

- The first driver's last line: "existing ref files changed: 27". All 27
  are `data/refs/*.meta.tsv` of glmmTMB-route cases; only `se_ai` (25
  files) and `se_bi` (27) moved, at most 1.7e-8 relative
  (c-ber-glm-a se_ai 9.0788866e-08 to 9.0788865e-08); no decision column
  changed. Cause: settle.R rewrites every case's meta file, and the
  glmmTMB route's SE on this machine differs from the stored one in the
  8th digit. All 27, and the 200 old rows of `data/references.tsv`, are
  restored byte for byte from the backup; `dev/r2cases-refs2.sh` restores
  them after every settle.
- d-nl-ridge-band was unsettled ("best reached by one start"); its route
  B is now an exact profile over every gap between the poles, a global
  maximum by construction (`exhaustive = TRUE`). Settled.
- d-nl-ridge-weakprior-s78 was unsettled (route B all Inf: the default
  box put exp(a k) past overflow); the case now boxes a, k and theta_1.
  Value settled; SEs of a, k, theta_1 not.
- Settled 25 of 29 (all 23 controls, d-nl-ridge-band, d-sn-nest-limit by
  `no_max`). Value settled with some SEs unsettled: d-nl-body-asym (now
  n-nl-body-asym; b6,
  A/B 0.905), d-nl-ridge-weakprior-s78 and -s79 (a, k, theta_1),
  n-alias-ri-ml8 (sigma; route A's curvature negative). Each stays a
  case: its value is scored and its settled SEs are.


## 1b. After (part 1's 23 controls added)

Log `dev/r2cases-classes-after.log`, table `dev/r2cases-classes-after.tsv`.
That run read every CONTROL file present when it started, 198: the 151
old, part 1's 23, and part 2's 24 path controls (`c-po-*`, written
during the run). Part 1 alone is the table without `c-po-*`, split from
the tsv by `awk` (tier T3 only for the classes):

<!-- BEGIN classes-after -->
```
  tier T1 11
  tier T2 89
  tier T3 46
  tier U 28
T3 classes: T3 or T4 family 8 ; nonlinear body 6 ; gp() block 6 ; random slope 21 ; mo() term 5
controls without c-po-*: 174

TIERS by kind
    kind
tier CONTROL
  T1      16
  T2      95
  T3      59
  U       28

T3 CLASSES by kind (a case counts under each rule that fires)
           class CONTROL
 T3 or T4 family      15
  nonlinear body      11
      gp() block       6
    random slope      21
       mo() term       7

CLASSES DONE 198 cases; 59 T3; 0 errors
```
<!-- END classes-after -->

Every T3 class has at least 5 controls without the path cases. The T3
rules per CONTROL are the ones `cert_tier()` reads (R/cert.R): a T3/T4
family, a core nonlinear body, gp()/hsgp, a random slope, mo().

## 3. Outcomes of the new cases (20 ulp draws, rellib-r31)

Run `dev/r2cases-out/base` (`dev/r2cases-score.sh`, run-all.sh traced as
the baseline). Rows in `data/baseline-089-new.tsv`. Per case, from
`dev/r2cases-tables.R` (outcomes over every draw; the reference status
from `data/references.tsv`):

<!-- BEGIN outcomes-part1 -->
```
per case: outcomes; ref
c-gp-exact-gau               CORRECT-QUIET=20                         SETTLED
c-gp-hsgp-gau                CORRECT-QUIET=20                         SETTLED
c-gp-exact-pois              CORRECT-QUIET=20                         SETTLED
c-gp-ri-gau                  CORRECT-QUIET=20                         SETTLED
c-gp-hsgp-pois               CORRECT-QUIET=20                         SETTLED
c-gp-2d-gau                  CORRECT-QUIET=20                         SETTLED
c-nl-asym-gau                CORRECT-QUIET=20                         SETTLED
c-nl-logis-gau               CORRECT-QUIET=20                         SETTLED
c-nl-mm-gau                  CORRECT-QUIET=20                         SETTLED
c-nl-pois                    CORRECT-QUIET=20                         SETTLED
c-nl-logis-ri                CORRECT-QUIET=20                         SETTLED
c-nl-satur-gam               CORRECT-QUIET=20                         SETTLED
c-mo-gau                     CORRECT-QUIET=20                         SETTLED
c-mo-pois                    CORRECT-QUIET=20                         SETTLED
c-mo-bern                    CORRECT-QUIET=20                         SETTLED
c-mo-ri-gau                  CORRECT-QUIET=20                         SETTLED
c-mo-cum                     CORRECT-QUIET=20                         SETTLED
c-ssr-f11-s5                 CORRECT-QUIET=20                         SETTLED
c-ssr-f11-s8                 CORRECT-QUIET=20                         SETTLED
c-ssr-f11-s14                CORRECT-QUIET=20                         SETTLED
c-ssr-f11-s46                CORRECT-QUIET=20                         SETTLED
c-ssr-smre-s20               CORRECT-QUIET=20                         SETTLED
c-ext-spat-sar-complete      CORRECT-WARNED=20                        SETTLED
d-nl-ridge-band              SHORT-WARNED=20                          SETTLED
d-nl-ridge-weakprior-s78     SHORT-SILENT=20                          VALUE SETTLED (SEs: SE of beta:a_(Intercept), beta:k_(Intercept), theta:theta_1 not settled (A/B 3.05e-07, A/I NA, B/I NA))
d-nl-ridge-weakprior-s79     SHORT-SILENT=20                          VALUE SETTLED (SEs: SE of beta:a_(Intercept), beta:k_(Intercept), theta:theta_1 not settled (A/B 1.53e-06, A/I NA, B/I NA))
d-sn-nest-limit              SHORT-SILENT=20                          SETTLED (no_max)
n-alias-ri-ml8               CORRECT-WARNED=20                        VALUE SETTLED (SEs: SE of betad:sigma_(Intercept) not settled (A/B 1.58e-09, A/I 1.14e-05, B/I 1.14e-05; negative curvature in A))
n-nl-body-asym               CORRECT-WARNED=15 SE-WRONG-WARNED=5      VALUE SETTLED (SEs: SE of beta:b6_(Intercept) not settled (A/B 0.905, A/I NA, B/I NA))
TABLES DONE 29 cases
```
<!-- END outcomes-part1 -->

- Every new CONTROL is CORRECT on every draw. 22 are quiet. One warns:
  c-ext-spat-sar-complete, frmtmb_spatial_warning on all 20 draws, at a
  settled maximum. It is filed as a false alarm of 0.89.1 (Backlog lines).
- d-nl-ridge-band, d-nl-ridge-weakprior-s78 and -s79 and d-sn-nest-limit
  fail as filed.
- d-nl-body-asym, as the table shows, does not show its item, so after
  review it is n-nl-body-asym (NOREPRO, reason in the case's
  repro_note).
  - The item says the flat test sets SEs that exist to NaN. But the
    reference has b0 to b5 infinite, lost by the eigenvalue rule at unit
    diagonal (not by the raw-diagonal cut; `dev/r2cases-out/selost.tsv`),
    so the package's NaN SEs score as lost-right.
  - The 15 CORRECT-WARNED draws are frmtmb_cert_undetermined at the
    maximum, a false alarm that the DEFECT definition does not cover.
  - The 5 SE-WRONG-WARNED draws are the opposite of the item: the package
    gives finite SEs (b0 on all 5) where the reference has none.
  - Lane certlow's item 1 measures this body as identified: on the
    certified draws the polynomial's SEs are within 1% of lm()'s with A
    and k held. So the reference's infinite SEs point at the reference SE
    rule (the MEDIUM in Backlog lines), here its eigenvalue cut of 1e-9
    at unit diagonal on a degree-6 raw polynomial. The reference is not
    changed.
  - Its `data/quick.tsv` row is dropped, so the lane adds no quick row.
- d-sn-nest-limit costs the most: 1654 s over 20 draws, 83 s a fit (fit_sec).
  It is not in the quick subset.
- Tables: `data/controls-ext.tsv` (23 rows), `data/considered.tsv` (19 R2
  items, each with its case or why none), no `data/quick.tsv` row,
  README (the mechanism "shape at its limit", `baseline-089-new.tsv`).
  Every old line of the three tables is byte-identical (checked with cmp
  against copies).

## 4. smooth_sd_refit on and off (`dev/r2cases-smoothsd.R`)

Log `dev/r2cases-smoothsd.log`, table
`dev/r2cases-out/smoothsd/onoff.tsv`. Arm off replaces smooth_sd_refit()
with `function(...) NULL` in the namespace.

<!-- BEGIN smoothsd -->
```
c-ssr-f11-s14      on: CORRECT-QUIET=20             off: SHORT-SILENT=20
c-ssr-f11-s46      on: CORRECT-QUIET=20             off: SHORT-SILENT=20
c-ssr-f11-s5       on: CORRECT-QUIET=20             off: SHORT-SILENT=20
c-ssr-f11-s8       on: CORRECT-QUIET=20             off: SHORT-SILENT=20
c-ssr-smre-s20     on: CORRECT-QUIET=20             off: SHORT-SILENT=20
per case: outcomes on / off
SMOOTHSD DONE 5 cases, 100 draws per arm; path present: TRUE 

gap of the off arm per case (fn_fit - reference), from onoff.tsv:
c-ssr-f11-s14 gap_off min 0.5895 max 0.5895; gap_on max 2.87e-10
c-ssr-f11-s46 gap_off min 0.1096 max 0.1096; gap_on max 2e-11
c-ssr-f11-s5 gap_off min 0.5323 max 0.5323; gap_on max 1.02e-12
c-ssr-f11-s8 gap_off min 0.1418 max 0.1418; gap_on max 4.57e-09
c-ssr-smre-s20 gap_off min 0.09217 max 0.09217; gap_on max 3.58e-10
```
<!-- END smoothsd -->

With the path off, every draw of the five design cases stops short and
says nothing. On these cases the path is not a candidate for retirement.

## 5. Part 2: cases for the pruning round

`dev/r2cases-pathoff.R` holds the path table: each path's "off" body and
why it was chosen, its trigger rule, its act rule, and its cases. The
case ids are in `dev/r2cases-po-ids.txt`. The driver is
`dev/r2cases-po-drive.sh`.

### Trigger probe (draw 0, no references)

`dev/r2cases-po-probe.sh`, table `dev/r2cases-out/po-probe/table.log`:

<!-- BEGIN po-probe -->
```
| path | cases | draws | fired (draws/calls) | acted draws | max gain | off calls | outcomes on | outcomes off | changed | max gap off - on |
|---|---|---|---|---|---|---|---|---|---|---|
| frechet_ridge_gain | 1 | 1 | 1/1 | 1 | NA | 1 | UNSCORED=1 | UNSCORED=1 | 0 | NA |
| gev_xi_slope | 1 | 1 | 1/1 | 1 | NA | 1 | UNSCORED=1 | UNSCORED=1 | 0 | NA |
| quad_sd_up_escape | 1 | 1 | 1/1 | 1 | 0.0548 | 1 | UNSCORED=1 | UNSCORED=1 | 0 | NA |
| elf_quad_attempt | 2 | 2 | 2/2 | 1 | NA | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| escape_stationary | 2 | 2 | 2/2 | 2 | 16 | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| open_end_rescue | 2 | 2 | 0/0 | 0 | NA | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| mo_search | 2 | 2 | 2/2 | 2 | 1.5 | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| prior_conflict_escape | 2 | 2 | 2/2 | 2 | 3614 | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| mixture_starts | 2 | 2 | 2/2 | 2 | 0.835 | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| elf_sawtooth_mark | 2 | 2 | 2/2 | 2 | 0 | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| elf_scan_late | 1 | 1 | 1/1 | 0 | NA | 1 | UNSCORED=1 | UNSCORED=1 | 0 | NA |
| nonfinite_not_converged | 1 | 1 | 0/0 | 0 | NA | 1 | UNSCORED=1 | UNSCORED=1 | 0 | NA |
| nl_fit_off_saddle | 2 | 2 | 2/2 | 2 | NA | 2 | UNSCORED=2 | UNSCORED=2 | 0 | NA |
| sd_up_escape | 3 | 3 | 2/2 | 2 | 0.825 | 7 | SHORT-WARNED=1 UNSCORED=2 | CORRECT-QUIET=1 UNSCORED=2 | 1 | -2.27 |
| nl_basis_descent | 4 | 4 | 4/7 | 4 | 24.3 | 6 | SHORT-WARNED=2 UNSCORED=2 | CORRECT-QUIET=1 SHORT-WARNED=1 UNSCORED=2 | 1 | 0.00115 |
| natural_finish | 2 | 2 | 2/3 | 1 | 0 | 3 | SHORT-WARNED=1 UNSCORED=1 | SHORT-WARNED=1 UNSCORED=1 | 0 | 6.78e-09 |
| fit_recovery_starts | 2 | 2 | 0/0 | 0 | NA | 0 | SHORT-WARNED=1 UNSCORED=1 | SHORT-WARNED=1 UNSCORED=1 | 0 | 0 |
| optimizer_from_best | 2 | 2 | 0/0 | 0 | NA | 0 | SHORT-WARNED=1 UNSCORED=1 | SHORT-WARNED=1 UNSCORED=1 | 0 | 0 |
```
<!-- END po-probe -->

### Search where the probe saw no fire (`dev/r2cases-po-search.R`)

Log `dev/r2cases-po-search.log`. Counts are trace calls per candidate fit:
```
open gamma(0.5: 8 fits; rescue past early return 8; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
open beta: 8 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
open lognormal: 8 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
open gamma(2: 8 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
open pois: 12 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
nonfin user: 24 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
recov gamma profile: 8 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
recov gamma glm: 8 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 0
recov d-nl-pole-reslope: 20 fits; rescue past early return 0; nonfinite acted 0; fit_recovery_starts 0; optimizer_from_best 1
```

- open_end_rescue fires only when a prior's density is infinite at the
  end and the data push past it. That design is d-po-open-g05 (DEFECT,
  no_max; the right answer is the refusal). On 0.89.1 the open chart
  keeps every zero-density end out of reach, so the box run never stops
  on one. c-po-open-beta22 and c-po-open-gpois stay in the table as cases
  where the path does not fire.
- nonfinite_not_converged: no fit fired it, including a caller's own box
  nlminb. The trigger needs a stop reported converged at a non-finite
  objective on a bound. c-po-nonfin-userbox stays as the record (0
  fires). It is a candidate for retirement.
- fit_recovery_starts and optimizer_from_best: c-po-recov-gamma-prof
  (Gamma, profile = TRUE) did not fire on 8 variants, so it was removed.
  The 0.88.0 baseline's trace shows fit_recovery_starts on
  d-nb-cens-start40 (20 draws), d-wt-reml-scale1e-3 (20) and
  d-nl-pole-reslope (1). Those three are its cases now. Probe 3
  (`dev/r2cases-po-probe3.log`) shows both paths firing at draw 0 on the
  first two. optimizer_from_best ran on d-nl-pole-reslope draw 3 in the
  search.
- Side observation, filed MEDIUM in Backlog lines: the Gamma y ~ x + (1 | g) fit with
  profile = TRUE stopped at code 1 with frmtmb_cert_short on all 8
  variants. The same data as a GLM converged.
- mixture_starts: the frm() trace reads each arm's end on c-po-mix-ten.
  On draw 0 the path keeps -378.61 with no step function; off, the fit
  ends at -374.88 with component 2 a step function
  (`dev/r2cases-po-probe2.log`). That is the path doing what it is for.

### References (part 2)

Drivers: `dev/r2cases-po-drive.sh` (all 26), `dev/r2cases-po-drive2.sh`
(c-po-sdup-poly7 and c-po-natfin-poly8 with a global route B and
`exhaustive`) and `dev/r2cases-po-drive3.sh` (the four cases that are
scored on value only). Each driver backs up every refs file and
references.tsv row, and then puts back the ones it did not mean to
change. Old rows of references.tsv are unchanged (200 of 200 compared
with HEAD).

`settle-pass3.log`: "SETTLE: 254 references; settled 224; value settled
239; SE settled 240; no_max 7". Part 2's 26 cases:

- 25 settled. 3 of those are the no_max DEFECTs (d-po-frechet-edge,
  d-po-gev-edge, d-po-open-g05), settled by the sup in each case file.
  ref-all's "settled 20" in the first driver did not count them.
- 1 unsettled by design: c-po-mix-ten (`ref$unsettled`). The reference
  routes cannot keep to the non-degenerate region. The case stays, and
  its on/off result comes from the frm() exit trace.
- c-po-sdup-poly7 and c-po-natfin-poly8: drive2 settled their values
  (route B within 1.3e-8 and 1.9e-8, `exhaustive`), but not their SEs.
  On a raw polynomial on [1, 2], the smallest eigenvalue ratio is 3.3e-16
  and -8.9e-18. Routes A and B differ on x6, x7 and theta_1 (ratio 0.899)
  and on x^6 to x^8 (0.999), and on which keys are lost. Both now have
  `se_scored = FALSE` and are settled on value. They stay.
  - reference.R still prints "UNSETTLED: best reached by one start" for
    the two. reference.R does not read `exhaustive`; settle.R does. That
    is why drive2 and drive3 print "0 of 2" and "2 of 4 settled by
    reference.R".
- c-po-nlbasis-w1e6 and c-po-prior-icpt: CONTROLs again with
  `se_scored = FALSE`. Their reference SEs are lost by the flat test (see
  Backlog lines). Settled.

### Outcomes of the 26 cases (20 ulp draws, rellib-r31)

`dev/r2cases-out/po-final/results.tsv`, merged from po-base (19 cases),
po-base2 (d-po-elfquad-crossed, d-po-elfsaw-ri, d-po-quadsd-sn) and
po-base3 (the four value-only cases). The 520 rows are in
`data/baseline-089-new.tsv` (now 1100 rows). The 20 CONTROL rows are in
`data/controls-ext.tsv`. Old lines are byte-identical
(`dev/r2cases-tables-p2.log`, last line "TABLES DONE 26 cases").

- CORRECT-QUIET=20: 18 controls.
- c-po-elflate-nl: CORRECT-WARNED=20 (frmtmb_cert_short at a settled
  maximum, filed).
- c-po-mix-ten: UNSCORED=20 (by design).
- d-po-elfquad-crossed, d-po-elfsaw-ri, d-po-frechet-edge, d-po-gev-edge:
  SHORT-WARNED=20.
- d-po-open-g05: WRONG-REFUSED-RIGHTLY=20.
- d-po-quadsd-sn: SHORT-SILENT=20 (filed MEDIUM).

### Each path on and off

`dev/r2cases-pathoff.R` runs each path's cases twice: as is, and with the
path's binding replaced by its "off" body. `dev/r2cases-percase.sh`
builds the tables below from each path's `onoff.tsv` ("fired": the
trigger held in a draw; "acted": the path changed the fit), and derives
the reading from the counts. The path table is
`dev/r2cases-out/pathoff/pathoff-table.tsv` ("PATHOFF TABLE DONE 18 paths
of 18").

After review, two off bodies were corrected and their paths rerun
(`dev/r2cases-po-drive4.sh`):
- open_end_rescue now keeps open_end_probe(), as in its own branch where
  the refit is not kept.
- nl_fit_off_saddle now keeps nl_saddle_find(), nl_local_message() and,
  on a saddle, nl_saddle_warning(), and drops only the restart loop.

Reading, in `dev/r2cases-percase.sh`. "Worse" ranks outcomes: a correct
fit or a right refusal beats a warned shortfall, which beats a silent
one. REF-BEATEN and UNSCORED are not ranked.
- unreached: the trigger fired on no draw.
- needed: some draw is worse off, none is worse on.
- harmful: some draw is worse on, none is worse off.
- needed; harmful: both.
- not comparable: the only changes are unranked.
- not judged: no outcome changes, but the warning class does. The corpus
  counts any warning, so it cannot score which one.
- harmless-off: no outcome or warning class changes.

<!-- BEGIN percase -->
| path | cases | draws | fired | acted | changed | worse off | worse on | unranked | warning class changed | reading |
|---|---|---|---|---|---|---|---|---|---|---|
| elf_quad_attempt | 2 | 40 | 40 | 20 | 20 | 0 | 0 | 20 | 0 | not comparable |
| elf_sawtooth_mark | 2 | 40 | 40 | 40 | 40 | 40 | 0 | 0 | 0 | needed |
| elf_scan_late | 1 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| escape_stationary | 2 | 40 | 40 | 40 | 40 | 40 | 0 | 0 | 0 | needed |
| fit_recovery_starts | 3 | 60 | 40 | 0 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| frechet_ridge_gain | 1 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 20 | not judged |
| gev_xi_slope | 1 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| mixture_starts | 2 | 40 | 40 | 40 | 20 | 20 | 0 | 0 | 20 | needed |
| mo_search | 2 | 40 | 40 | 40 | 40 | 40 | 0 | 0 | 0 | needed |
| natural_finish | 2 | 40 | 30 | 12 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| nl_basis_descent | 4 | 80 | 80 | 80 | 43 | 20 | 18 | 0 | 10 | needed; harmful |
| nl_fit_off_saddle | 2 | 40 | 40 | 40 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| nonfinite_not_converged | 1 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | unreached |
| open_end_rescue | 3 | 60 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| optimizer_from_best | 3 | 60 | 41 | 1 | 0 | 0 | 0 | 0 | 0 | harmless-off |
| prior_conflict_escape | 2 | 40 | 40 | 40 | 40 | 40 | 0 | 0 | 0 | needed |
| quad_sd_up_escape | 1 | 20 | 20 | 20 | 20 | 0 | 0 | 20 | 0 | not comparable |
| sd_up_escape | 3 | 60 | 40 | 40 | 39 | 20 | 19 | 0 | 0 | needed; harmful |

| path | case | draws | fired | acted | outcomes on | outcomes off | changed | worse off | worse on | unranked | warning class changed |
|---|---|---|---|---|---|---|---|---|---|---|---|
| elf_quad_attempt | c-po-elfquad-ri | 20 | 20 | 20 | CORRECT-QUIET=20 | REF-BEATEN=20 | 20 | 0 | 0 | 20 | 0 |
| elf_quad_attempt | d-po-elfquad-crossed | 20 | 20 | 0 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| elf_sawtooth_mark | d-po-elfquad-crossed | 20 | 20 | 20 | SHORT-WARNED=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| elf_sawtooth_mark | d-po-elfsaw-ri | 20 | 20 | 20 | SHORT-WARNED=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| elf_scan_late | c-po-elflate-nl | 20 | 20 | 0 | CORRECT-WARNED=20 | CORRECT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| escape_stationary | c-po-escst-sn | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| escape_stationary | c-po-escst-sn-a0 | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-WARNED=20 | 20 | 20 | 0 | 0 | 0 |
| fit_recovery_starts | d-nb-cens-start40 | 20 | 20 | 0 | CORRECT-REFUSED=20 | CORRECT-REFUSED=20 | 0 | 0 | 0 | 0 | 0 |
| fit_recovery_starts | d-nl-pole-reslope | 20 | 0 | 0 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| fit_recovery_starts | d-wt-reml-scale1e-3 | 20 | 20 | 0 | WRONG-REFUSED-RIGHTLY=20 | WRONG-REFUSED-RIGHTLY=20 | 0 | 0 | 0 | 0 | 0 |
| frechet_ridge_gain | d-po-frechet-edge | 20 | 20 | 20 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 20 |
| gev_xi_slope | d-po-gev-edge | 20 | 20 | 20 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| mixture_starts | c-po-mix-swap | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| mixture_starts | c-po-mix-ten | 20 | 20 | 20 | UNSCORED=20 | UNSCORED=20 | 0 | 0 | 0 | 0 | 20 |
| mo_search | c-po-mo-s38 | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| mo_search | c-po-mo-s54 | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| natural_finish | c-po-natfin-poly8 | 20 | 11 | 11 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| natural_finish | d-slope-prior | 20 | 19 | 1 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| nl_basis_descent | c-po-nlbasis-gomp | 20 | 20 | 20 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| nl_basis_descent | c-po-nlbasis-w1e6 | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| nl_basis_descent | d-nl-pole-ownside | 20 | 20 | 20 | CORRECT-QUIET=2 SHORT-WARNED=18 | CORRECT-QUIET=20 | 18 | 0 | 18 | 0 | 2 |
| nl_basis_descent | d-nl-ridge-weakprior | 20 | 20 | 20 | SHORT-WARNED=15 SE-WRONG-WARNED=5 | SHORT-WARNED=20 | 5 | 0 | 0 | 0 | 8 |
| nl_fit_off_saddle | c-po-saddle-acat | 20 | 20 | 20 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| nl_fit_off_saddle | c-po-saddle-cum | 20 | 20 | 20 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| nonfinite_not_converged | c-po-nonfin-userbox | 20 | 0 | 0 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| open_end_rescue | c-po-open-beta22 | 20 | 0 | 0 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| open_end_rescue | c-po-open-gpois | 20 | 0 | 0 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| open_end_rescue | d-po-open-g05 | 20 | 20 | 0 | WRONG-REFUSED-RIGHTLY=20 | WRONG-REFUSED-RIGHTLY=20 | 0 | 0 | 0 | 0 | 0 |
| optimizer_from_best | d-nb-cens-start40 | 20 | 20 | 0 | CORRECT-REFUSED=20 | CORRECT-REFUSED=20 | 0 | 0 | 0 | 0 | 0 |
| optimizer_from_best | d-nl-pole-reslope | 20 | 1 | 1 | SHORT-WARNED=20 | SHORT-WARNED=20 | 0 | 0 | 0 | 0 | 0 |
| optimizer_from_best | d-wt-reml-scale1e-3 | 20 | 20 | 0 | WRONG-REFUSED-RIGHTLY=20 | WRONG-REFUSED-RIGHTLY=20 | 0 | 0 | 0 | 0 | 0 |
| prior_conflict_escape | c-po-prior-b | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| prior_conflict_escape | c-po-prior-icpt | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-SILENT=20 | 20 | 20 | 0 | 0 | 0 |
| quad_sd_up_escape | d-po-quadsd-sn | 20 | 20 | 20 | SHORT-SILENT=20 | REF-BEATEN=20 | 20 | 0 | 0 | 20 | 0 |
| sd_up_escape | c-po-sdup-poly7 | 20 | 0 | 0 | CORRECT-QUIET=20 | CORRECT-QUIET=20 | 0 | 0 | 0 | 0 | 0 |
| sd_up_escape | c-po-sdup-start20 | 20 | 20 | 20 | CORRECT-QUIET=20 | SHORT-WARNED=20 | 20 | 20 | 0 | 0 | 0 |
| sd_up_escape | d-slope-grbyz | 20 | 20 | 20 | SHORT-WARNED=19 CORRECT-WARNED=1 | CORRECT-QUIET=19 CORRECT-WARNED=1 | 19 | 0 | 19 | 0 | 0 |
<!-- END percase -->

Notes per path:

- elf_quad_attempt: not comparable in the table. Off, c-po-elfquad-ri is
  the Laplace fit, measured on the Laplace tape against the quadrature
  reference. The evidence that exists is d-po-elfsaw-ri: the same data
  and model under Laplace (quadrature = FALSE). Its own reference puts
  that fit 1.8825 short, warned. So with the path off this design would
  be 1.88 short: needed. On the crossed case the rule refuses (acted 0).
- elf_sawtooth_mark: needed. It supplies the only warning on both
  SHORT cases (off: SHORT-SILENT 40).
- elf_scan_late: harmless-off. It fired 20, acted 0.
- escape_stationary, mo_search, prior_conflict_escape: needed. Off, every
  control goes SHORT (gains up to 16, 1.5 and 3614).
- fit_recovery_starts: harmless-off. It fired 40 and acted 0: it offered
  no recovery start at all (the act rule is a non-empty return).
  Retirement candidate.
- optimizer_from_best: harmless-off. It fired 41, acted 1, no outcome
  change. Retirement candidate.
- frechet_ridge_gain: not judged. Off, d-po-frechet-edge is warned only
  frmtmb_cert_se (20 of 20), instead of frmtmb_frechet_nu_edge. That is
  the 0.82.0 defect the path fixed (the fit "gave only the SE warning").
  The corpus counts any warning, so it loses no draw. Not a retirement
  candidate.
- gev_xi_slope: harmless-off. Same warnings on and off.
- mixture_starts: needed. c-po-mix-swap goes SHORT-SILENT off. On
  c-po-mix-ten (unscored), from the table: "step-function draws on 0,
  off 20; logLik off - on from -0.8353 to 3.731". Off, the fit takes
  the degenerate step-function end. c-po-mix-ten stays a CONTROL with
  its value unscored (main's decision; the reason is in the case file).
- natural_finish: harmless-off by outcome. It acted 12; the largest
  value it gains is 1.23 on d-slope-prior, which stays SHORT-WARNED
  either way.
- nl_basis_descent: needed; harmful.
  - Needed on c-po-nlbasis-w1e6: off, SHORT-SILENT 20.
  - Harmful on d-nl-pole-ownside: on, SHORT-WARNED 18 at gap 284.454;
    off, CORRECT-QUIET 20. Filed under the existing item "A fit beyond a
    band is not restarted on its own side".
  - On d-nl-ridge-weakprior, 5 draws reach the value with it on
    (SE-WRONG-WARNED, the same rank as off's SHORT-WARNED).
- nl_fit_off_saddle: harmless-off with the corrected off body. It acted
  40, no outcome or warning class changes, gap change 4.8e-12.
- nonfinite_not_converged: unreached. 0 fires in 20 draws and in the
  search (24 fits with a caller's box optimizer). Retirement candidate.
- open_end_rescue: harmless-off with the corrected off body. It fired 20
  on d-po-open-g05 and acted 0, and the refusal stays: it comes from
  open_end_probe(), not from the rescue. It never fires on
  c-po-open-beta22 or c-po-open-gpois. Retirement candidate. After the
  rerun, the off body was changed to pass obj$fn to open_end_probe(), as
  the package does when the stop is away from the end. So the off arm's
  timing for this path predates that fix. Per the reviewer, outcomes are
  not affected.
- quad_sd_up_escape: not comparable in the table, weakly needed by
  value. On, d-po-quadsd-sn is 0.108 short, silent. Off, the fit reports
  244.1552 against the reference 243.9926: 0.163 short, code 0, silent,
  on 20 of 20. The corpus scores that arm REF-BEATEN only because it
  reads the reference on the off fit's rule, anchored at the stall. The
  path gains 0.055, and both arms are silent shortfalls.
- sd_up_escape: needed; harmful.
  - Needed on c-po-sdup-start20: off, SHORT-WARNED 20.
  - Harmful on d-slope-grbyz: on, SHORT-WARNED 19; off, CORRECT-QUIET 19.
    The cause is autoscale_starts()' warning count rule (the existing
    MEDIUM); sd_up_escape adds the warning that rule counts.
  - It fires 0 of 20 on c-po-sdup-poly7.

### Reference SEs lost by the flat test (`dev/r2cases-selost.R`)

Read-only. It covers every reference with an Inf se_ref or se_fn: 41
cases. For each, it rebuilds route A's Hessian at the stored point and
reads the lost set two ways: with the stored rule, and with the flat test
limited to a diagonal that is not positive (`dev/r2cases-out/selost.tsv`).
Last line: "SELOST DONE 41 cases; keys lost stored 98, recomputed 97, at
unit diagonal 79; by scale alone 18 in 10 cases; errors 0".

- Stored 98 against recomputed 97 is a net change of three cases:
  - c-ber-rs-a: +3 (intercept, x and theta_2 now Inf).
  - d-cs-slope-corlim: -3 (4 keys no longer Inf, theta_2 now Inf).
  - c-po-natfin-poly8: -1 (x^6, eigenvalue ratio near the cut on a
    matrix with ratio -8.9e-18).
  The first two have a correlation at its limit (theta_3, overridden to
  Inf by settle.R). Their references were taken on 0.88.0; the
  recomputation is on 0.89.1's tape. d-cs-slope-corlim's recomputed
  Hessian has a negative diagonal (theta_2, -14230). So both are noise at
  a limit, not a different rule.
- The 18 keys lost under the stored rule but not at unit diagonal (diag
  ratio: the largest diagonal over the key's). 16 of them are cut by the
  raw-diagonal test (`flat_raw` TRUE, ratio above 1e10). d-slope-prior's
  two keys are not (ratios 2.6e8 and 2.5e7): they are lost through an
  interaction the lane did not analyze, and are counted apart below.

| case | key | diag ratio | SE at unit diagonal | package SE (draw 0) | outcome (draw 0) |
|---|---|---|---|---|---|
| c-po-mix-ten | tau_raw1:tau_raw1_3 | 2.788e+14 | 2169690 | 5114 | UNSCORED |
| c-po-nlbasis-w1e6 | betad:sigma_(Intercept) | 1.536e+11 | 0.0527045 | 0.0527 | CORRECT-QUIET |
| c-po-nlbasis-w1e6 | theta:theta_1 | 2.697e+12 | 0.220846 | 0.2209 | CORRECT-QUIET |
| c-po-prior-icpt | beta:(Intercept) | 3.918e+10 | 10138.2 | 1.014e+04 | CORRECT-QUIET |
| c-po-prior-icpt | beta:x | 1.879e+12 | 68774.6 | 6.877e+04 | CORRECT-QUIET |
| c-ssr-f11-s46 | theta:theta_1 | 1.782e+14 | 671909 | NaN | CORRECT-QUIET |
| d-gau1e5-sdzero | theta:theta_5 | 3.99e+10 | 1604.8 | NaN | SE-WRONG-WARNED |
| d-nl-loose-pole | betad:sigma_(Intercept) | 1.028e+10 | 0.1 | 0.1 | SHORT-SILENT |
| d-ord-shift1e6-pow | beta:w1 | 1e+12 | 4.0652e-08 | NaN | UNSCORED |
| d-ord-shift1e6-pow | tau_raw:tau_raw_2 | 1.263e+24 | 0.134223 | NaN | UNSCORED |
| d-ord-shift1e6-pow | tau_raw:tau_raw_3 | 1.077e+24 | 0.115515 | NaN | UNSCORED |
| d-ord-shift1e6-prod | beta:w1 | 1e+12 | 3.17254e-08 | NaN | UNSCORED |
| d-ord-shift1e6-prod | beta:w2 | 1e+12 | 3.17254e-08 | NaN | UNSCORED |
| d-ord-shift1e6-prod | tau_raw:tau_raw_2 | 1.151e+24 | 0.133164 | NaN | UNSCORED |
| d-ord-shift1e6-prod | tau_raw:tau_raw_3 | 9.91e+23 | 0.113979 | NaN | UNSCORED |
| d-slope-prior | beta:(Intercept) | 255500000 | 0.0598097 | 200.1 | SHORT-WARNED |
| d-slope-prior | betad:sigma_(Intercept) | 24650000 | 0.0156834 | 0.04103 | SHORT-WARNED |
| n-ar-cov-yrslope | theta:theta_4 | 4.822e+172 | 3.60482e+85 | NaN | SE-WRONG-WARNED |

The package SE and outcome come from `data/baseline-089-new.tsv` for
the c-po and c-ssr cases (0.89.1) and from `data/baseline-088.tsv` for
the others (0.88.0).

- Outcomes that flip from SE-WRONG because of these keys:
  - c-po-prior-icpt (SE-WRONG-SILENT=20). Its package SEs match the SEs
    at unit diagonal within 1e-4. The fix would flip it.
  - c-po-nlbasis-w1e6 (SE-WRONG-SILENT=20) only in part. At unit diagonal,
    sigma and theta_1 match the package within 1e-4. But b0 stays lost by
    the eigenvalue rule (w = x + 1e6 makes b0 and b1 nearly collinear),
    and b1 then reads 6.7e-8 where the package reads 0.0771.
  - Both are `se_scored = FALSE` now.
- d-ord-shift1e6-pow and -prod: UNSCORED on value. Their draws list
  these tau_raw keys as "finite where the reference has none". If their
  values settled, those entries would go away, but the package's NaN on
  draw 0 would then count as lost-wrong.
- d-nl-loose-pole (package 0.1, unit 0.1) and d-slope-prior: no flip.
  Their outcomes are value outcomes (SHORT). d-slope-prior's two keys
  have diagonal ratios (2.6e8 and 2.5e7) below the flat cut. They are
  lost in the stored rule only together with another key that the cut
  flattens. I did not analyze that interaction further.
- Four keys are truly near flat: c-po-mix-ten tau_raw1_3 (unit SE
  2.2e6), c-ssr-f11-s46 theta_1 (6.7e5), d-gau1e5-sdzero theta_5 (1605,
  a log sd) and n-ar-cov-yrslope theta_4 (3.6e85). The package reads
  NaN on three of them. A fix that only drops the raw-diagonal cut would
  score these keys, and could flip c-ssr-f11-s46 from CORRECT-QUIET to
  SE-WRONG. No diagonal-ratio cut separates the two groups: the 12 false
  losses among the 16 cut keys range from 1.0e10 to 1.3e24, the near-flat
  keys from 4e10 to
  4.8e172. So the fix also needs a rule on the SE itself, for example
  an upper bound on the SE of a log-scale parameter.

## Backlog lines

- LOW (dev/fitcorpus): settle.R moves the stored se_ai/se_bi of the
  glmmTMB-route metas by up to 1.7e-8 relative on each run (27 files on
  rellib-r31; no decision column). Fix: regenerate those metas once, so
  that settle.R is idempotent on them.
- LOW (frmtmb.spatial; already filed as "sar_warn_repeated() warns on a
  sar() fit that has a maximum"): now a corpus CONTROL,
  c-ext-spat-sar-complete. It warns frmtmb_spatial_warning on 20 of 20
  draws at a settled maximum. Add to the existing item: "measured by
  c-ext-spat-sar-complete (CORRECT-WARNED=20 on 0.89.1)".
- MEDIUM (fit; near-deterministic Gamma with a group term): the fit
  reports logLik 12320288.67 for Gamma(log) y ~ x + (1 | g) with
  profile = TRUE at shape 1e16 (data seed 9304). This is a wrong value
  shown to the user, not only a stop. Each of the 8 variants also stops
  at code 1 with frmtmb_cert_short, with profile = TRUE and with
  profile = FALSE.
  - Construction (`dev/r2cases-gamma-prof.R`): n 200, 20 groups,
    mu = exp(0.5 + 0.3 x + u_g), u_g ~ N(0, 0.4),
    y ~ Gamma(shape, rate = shape / mu). Shape 1e12, 1e14, 1e15 and
    1e16; data seeds 9303 (seed 1 below) and 9304 (seed 2).
  - Why 1.23e7 cannot be right: the marginal likelihood is at most the
    supremum of the conditional one. For each observation the Gamma
    log density at shape k is at most 0.5 log(k / (2 pi)) - log y + O(1/k).
    At k = 1e16 and n 200 that bound is 3500.2 - sum(log y). The other
    seed at shape 1e16 reports 3297.6.
  - Where it first turns implausible: shape 1e16, seed 2 only. Every
    other variant reports 2000 to 3300. I did not compute sum(log y), so
    I did not check those values against the bound.
  - logLik with profile = FALSE minus logLik with profile = TRUE
    (`dev/r2cases-gamma-prof.log`):
    - shape 1e+12, seed 1: -115
    - shape 1e+12, seed 2: -218.4
    - shape 1e+14, seed 1: -320.6
    - shape 1e+14, seed 2: -1111
    - shape 1e+15, seed 1: -1154
    - shape 1e+15, seed 2: -715.2
    - shape 1e+16, seed 1: -839
    - shape 1e+16, seed 2: -1.232e+07
  - profile = FALSE does not reach the maximum either: it stops at code 1
    on 8 of 8. No route found a maximum, so the gap to it is unknown.
  - The GLM y ~ x converges on the same data, but it drops the group
    term, so it is not the same model.
- MEDIUM (fit): **A one-block quadrature skew_normal fit from a stalled
  alpha start stops 0.11 short with no warning.** d-po-quadsd-sn is
  SHORT-SILENT on 20 of 20 draws on 0.89.1. The gap is 0.1073 to 0.1101
  log-likelihood units, and the parameters end up to 6.57 reference SEs
  from the reference (par_gap). 16 draws return code 0 and 4 return
  code 1 ("false convergence (8)"), all with no warning.
  - Construction: skew_normal y ~ xs + (1 | g), sigma ~ 1, alpha ~ 1,
    quadrature = TRUE, n 200, 20 groups, seed 6. The fit starts from the
    path's design start, betad = (log sd(y), 2 sign(m3) + 0.5 m3). Source:
    item 4861 (dev/quadseam2-snref.R at commit 739c0166).
  - The reference is settled: 8 starts reach it, and a second multi-start
    agrees within 6.5e-9.
  - Fit time: 127.8 s of fit_sec over 20 draws (164.7 s with summary()).
  - quad_sd_up_escape gains 0.055 here. With the path off, the fit reports
    244.1552 against the reference 243.9926: 0.163 short, code 0, no
    warning, on 20 of 20 draws. The corpus scores that arm REF-BEATEN only
    because it reads the reference point on the off fit's rule, which is
    anchored at the stall.
- LOW (fit; path elf_sawtooth_mark): d-po-elfsaw-ri is SHORT-WARNED on
  20 of 20 draws on 0.89.1, gap 1.8825, with frmtmb_cert_short. The
  parameters end up to 6.03 reference SEs from the reference (par_gap).
  - Construction: quantile_elf(smoothing = 0.25), y ~ x + (1 | g),
    quantile 0.9, quadrature = FALSE, n 80, 20 groups, seed 20261123. This
    is the path's design case in test-families-quantile.R ("a stop on a
    tooth of the Laplace sawtooth is warned").
  - The reference is settled: 18 starts reach it, and a second
    multi-start agrees within 1.4e-11.
  - With the path off, the outcome is SHORT-SILENT, so the path supplies
    the warning.
- LOW (fit; paths elf_quad_attempt and elf_sawtooth_mark):
  d-po-elfquad-crossed is SHORT-WARNED on 20 of 20 draws on 0.89.1, gap
  0.9535, with frmtmb_cert_short. The parameters end up to 2.49 reference
  SEs from the reference (par_gap).
  - Construction: the d-po-elfsaw-ri data with a crossed factor h of 4
    levels (sd 0.5), y ~ x + (1 | g) + (1 | h), quantile 0.9,
    smoothing 0.25, with the default quadrature. The rule refuses crossed
    blocks, so the fit is Laplace.
  - The reference is settled: 24 starts reach it, and a second
    multi-start agrees within 2.8e-14.
- MEDIUM (dev/fitcorpus; reference SE rule): d-po-nlbasis-w1e6 and
  d-po-prior-icpt score SE-WRONG-SILENT on 20 of 20 draws. The reference
  is what is wrong, not frmtmb.
  - Now c-po-nlbasis-w1e6 and c-po-prior-icpt (see Fix).
  - Cause: the flat test in `fc_pinv()` (lib.R), not the eigenvalue rule.
    The eigenvalue rule already works at unit diagonal. Before it runs,
    `fc_pinv()` marks a parameter flat (SE Inf) when its raw Hessian
    diagonal is at most 1e-10 of the largest diagonal. That compares
    parameters in their own units. So the test fires whenever two
    parameter scales differ by more than about 1e5 (diagonals by 1e10),
    whatever the curvature.
    - prior-icpt: the beta diagonals are about n / sigma^2 = 2.1e-10,
      plus 1e-8 from the prior on the centered intercept. The diagonal of
      log sigma is about 2n = 400, so the cut is 4e-8.
    - nlbasis: the diagonal of b1 is about n 1e12 = 2e14, so the cut is
      2e4. That cut is above the diagonals of b0, log sigma and theta_1.
    - Measured (`dev/r2cases-out/selost.tsv`): prior-icpt intercept
      1.021e-8, x 2.128e-10, log sigma 400. nlbasis b1 5.578e13, b0
      55.78, log sigma 363.2, theta_1 20.68.
    - With the flat test limited to a diagonal that is not positive,
      prior-icpt's SEs match the package within 1e-4. nlbasis recovers
      sigma and theta_1, but b0 stays lost by the eigenvalue rule (b0
      and b1 nearly collinear at unit diagonal), and b1 reads 6.7e-8.
      The pair needs the linear model's parameters for a reference SE.
  - d-po-nlbasis-w1e6: gaussian b0 + b1 w with w = x + 1e6, b0 ~ 1 + (1 | g),
    n 200, 20 groups, seed 9302.
    - Reference SEs: b1 1.339e-7, and b0, sigma and theta_1 Inf.
    - frmtmb SEs: b1 0.07711, b0 77113.6 (b0 / b1 = 1.0000e6, as w's offset
      requires), sigma 0.0527, theta_1 0.221.
    - The SE of a least-squares slope with sigma 1.004, n 200 and
      sd(x) near 1 is about 0.07, so frmtmb is right. The worst SE ratio,
      frmtmb / reference, is 5.76e5 on b1. The other three keys score
      as "finite where the reference has none".
    - The logLik gap is at most 6.9e-9. par_gap reaches 35.5 only because
      it divides by the reference SE of 1.3e-7.
  - d-po-prior-icpt: gaussian yl ~ x with yl near 1e6 and
    normal(0, 1e4) on the centered intercept, n 200, seed 6201.
    - The MAP has sigma = exp(13.795) = 9.8e5. The reference marks the
      intercept and x lost (Inf).
    - frmtmb SEs: intercept 10138, x 68774, log sigma 0.0511.
    - sigma / sqrt(n) = 6.9e4 is about the SE of x (sd(x) near 1).
      1 / sqrt(n / sigma^2 + 1e-8) = 9.9e3 is the SE of the centered
      intercept; the reported intercept is uncentered, so its SE is
      slightly larger. frmtmb is right.
    - The worst ratio on the one finite key is sigma, 1.021 (within the
      0.05 tolerance). The two Inf keys score as "finite where the
      reference has none".
  - Fix: apply the flat test only to a diagonal that is not positive or
    not finite, and let the eigenvalue rule at unit diagonal decide the
    rest. Then the rule reads every parameter at unit diagonal. Route B
    (se_fn) uses the same `fc_pinv()`, so the fix covers both routes.
  - Applied in this lane, as main decided: both cases are CONTROLs again
    with `se_scored = FALSE`, and each case file states the reason.
    reference.R, lib.R and the existing references are unchanged.
  - Extent in the corpus (`dev/r2cases-selost.R`, read-only; section 5
    has the table). Over the 41 references with an Inf SE, 98 keys are
    lost as stored and 79 at unit diagonal. 18 keys in 10 cases are lost
    under the stored rule and not at unit diagonal. 16 of those 18 are
    cut by the raw-diagonal test:
    - 12 are false losses: the package or the unit-diagonal SE is
      ordinary. They are in c-po-nlbasis-w1e6, c-po-prior-icpt,
      d-nl-loose-pole, d-ord-shift1e6-pow and d-ord-shift1e6-prod.
    - 4 are near flat: unit-diagonal SEs from 1605 to 3.6e85, in
      c-po-mix-ten, c-ssr-f11-s46, d-gau1e5-sdzero and n-ar-cov-yrslope.
    - Only the two c-po cases flipped to SE-WRONG.
    - No diagonal-ratio cut separates the 12 false losses (1.0e10 to
      1.3e24) from the near-flat keys (4e10 to 4.8e172). So the fix also
      needs a rule on the SE itself, for example a bound on the SE of a
      log-scale parameter. Without one, c-ssr-f11-s46 could flip from
      CORRECT-QUIET to SE-WRONG, because the package reports NaN there.
    - d-slope-prior's 2 other keys (intercept and log sigma) are not cut
      by the raw-diagonal test. They are lost through an interaction not
      analyzed here.
  - The eigenvalue cut also loses identified SEs. n-nl-body-asym's
    reference has b0 to b5 infinite at unit diagonal (degree-6 raw
    polynomial), while lane certlow measures that body as identified:
    the polynomial's SEs are within 1% of lm()'s with A and k held. So
    the rule's 1e-9 eigenvalue cut at unit diagonal needs the same
    review as the raw-diagonal cut. That case is NOREPRO for this reason.
- Line under the existing LOW "A fit beyond a band is not restarted on
  its own side" (lane nlpole2), raised to MEDIUM: on 0.89.1,
  d-nl-pole-ownside (that item's construction, seed 5) is SHORT-WARNED
  on 18 of 20 draws, gap 284.454 on every one of them. With
  nl_basis_descent switched off, it is CORRECT-QUIET on 20 of 20 (gap
  -1.4e-11) (`dev/r2cases-out/pathoff/nl_basis_descent/onoff.tsv`).
  - So on 0.89.1 the default fit reaches the maximum, and it is
    nl_basis_descent's second descent that sends it to the ridge past the
    band. The path fires and acts on all 20 draws.
  - The warning on the 18 draws is frmtmb_cert_se, which does not say the
    value is short.
  - MEDIUM: a path turns a correct fit into one 284.5 short, under a
    warning that names another problem.
- Line under the existing MEDIUM "autoscale_starts() keeps a default fit
  2.27 below another start because the default warned once" (lane
  dstarts): the switch-off run measures it on all 20 draws of
  d-slope-grbyz on 0.89.1.
  - With sd_up_escape on: SHORT-WARNED on 19 of 20, gap up to 2.27
    (frmtmb_cert_se), and CORRECT-WARNED on 1.
  - With sd_up_escape off: CORRECT-QUIET on 19, and the same
    CORRECT-WARNED draw (`dev/r2cases-out/pathoff/sd_up_escape/onoff.tsv`).
  - The cause is the one that item names: autoscale_starts()' warning
    count rule (R/autoscale.R:1454-1460). sd_up_escape only adds the one
    warning that makes the rule reject the better start.
  - The table's "harmful" for sd_up_escape rests on this interaction.
- MEDIUM (raises an existing item): "The natural reading misses the same
  nonlinear ridge on other data" (LOW, R2). Its corpus cases
  d-nl-ridge-weakprior-s78 and -s79 are SHORT-SILENT on 20 of 20 draws
  each on 0.89.1, gap 3.16e-3 on every draw (`data/baseline-089-new.tsv`).
  A silent wrong value is at least MEDIUM.
- LOW (fit; false alarm on a control): c-po-elflate-nl is CORRECT-WARNED
  on 20 of 20 draws with frmtmb_cert_short. The reference is settled, and
  the gap is at most 2.8e-14.
  - Construction: quantile_elf(smoothing = 0.25), y ~ a + exp(lb) x with
    a ~ 1 + (1 | g), quantile 0.9, quadrature = FALSE, n 80, seed
    20261123 (the tooth data; elf_scan_late's design case).
  - elf_scan_late fires on all 20 draws, acts on none, and the warning
    stays with it off. So the warning comes from the certificate, not
    from the path.

## Commit message

```
fitcorpus: R2 controls and DEFECT cases; a case per fit path

Part 1 adds 23 CONTROLs for the gp(), nonlinear, mo() and smooth-sd
classes the gate counts as T3, 4 DEFECTs and 2 NOREPRO cases for the R2
items, with references and 20 ulp draws on 0.89.1. All 23 controls are
correct on all draws. c-ext-spat-sar-complete is warned on every draw at
a settled maximum, which measures the existing sar() false alarm.
smooth_sd_refit is needed: with it off, its 5 design cases go from
CORRECT-QUIET to SHORT-SILENT on all 100 draws. n-nl-body-asym is
NOREPRO: the reference loses the same SEs the item says the package
loses, so the corpus cannot show the item.

Part 2 adds 26 cases (20 CONTROLs, 6 DEFECTs) on which the triggers of
18 fit paths fire. It runs each path on and off by replacing its binding
with the path's own no-op branch, and derives a reading per path from
the outcome counts. nonfinite_not_converged never fires; open_end_rescue,
fit_recovery_starts and optimizer_from_best fire but change no outcome.
nl_basis_descent and sd_up_escape are needed on one case and make an
existing case worse; both are filed under the items that already name
those cases. Three planned controls fail on 0.89.1 and are DEFECTs:
d-po-quadsd-sn is short with no warning, and the two quantile cases are
short and warned. The Frechet and GEV edge cases are DEFECTs with no
maximum, also short and warned.

Four controls are scored on value only (se_scored = FALSE).
c-po-nlbasis-w1e6 and c-po-prior-icpt lose their reference SEs to
fc_pinv()'s flat test, which compares raw Hessian diagonals: parameter
scales 1e5 apart make a parameter flat whatever its curvature. Over the
corpus that test loses 16 keys in 9 cases that the eigenvalue rule at
unit diagonal keeps, 4 of them truly near flat. The two polynomial
controls are near singular, so no two Hessian routes agree on their SEs.
c-po-mix-ten keeps an unsettled value: no reference route can keep to
the non-degenerate region.

fc_setup() takes "<lane lib>;<base lib>" and prints the RTMB, TMB and
brms versions. data/baseline-089-new.tsv holds the 1100 rows of the 55
new cases. Existing references, cases and scoring rules are unchanged.
```

Files to commit (main's decision): `dev/fitcorpus/lib.R`,
`dev/fitcorpus/README.md`, the 55 new files in `dev/fitcorpus/cases/`,
`dev/fitcorpus/data/` (`references.tsv`, `controls-ext.tsv`,
`considered.tsv`, `baseline-089-new.tsv` and the new `refs/` files;
`quick.tsv` is unchanged after review), the lane's scripts
(`dev/r2cases-*.R`, `dev/r2cases-*.sh`, but not the reviewer's
`dev/r2cases-rev-*` files), the id lists
(`dev/r2cases-ids.txt`, `dev/r2cases-po-ids.txt`) and this file. Not
committed: the run logs (`dev/r2cases-*.log`, `*-driver.log`, `*.txt`
run outputs, `dev/r2cases-po-refs-log/`, `dev/r2cases-refs-log/`) and
`dev/r2cases-out/`. These findings are the record.
