# Lane slopecenter: center random-slope columns, covariance mapped exactly

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0), branch
`wt-r85-slopecenter`, library `C:/Users/adf44/source/r/wt-slopecenter-lib`,
"before" arm `C:/Users/adf44/source/r/rellib-r23`. Items 5025 (HIGH),
5045 and 5074 (MEDIUM), and the LOW items the change reaches (5097; 5088
and 5419 are not reached). Logs are local and gitignored, under
`dev/slopecenter-log/`; every number below is pasted from the log named
beside it.

Status: done; R CMD check recorded at the end.

## What changed

1. Centering in the pre-fit (`R/autoscale.R`, owned).
   - `autoscale_block_cols()` computes each qualifying slope's ratio as
     its root mean square over the sd of what the component's columns
     that do not qualify (its intercept, factor dummies, 0/1 columns)
     leave of it, over the rows the block covers
     (`autoscale_center_on()`, least squares). With an intercept alone
     this is the 0.84.0 ratio (rms over sd), up to rounding. It also
     carries the coefficients on those columns (`center`).
   - `autoscale_center_block()`: a block whose structure holds every
     positive definite covariance (`us`, `us_t`, `gr_cov`, `gr_prec`,
     and `cs` at dimension 2, whose one correlation is free; listed in
     `autoscale_center_cs`), all of whose `theta` are free, that is not
     a non-centered (sampler) block, gets a map `T`: each qualifying
     column `k` with such columns becomes `(x_k - sum c_j z_j) / s_k`,
     every other qualifying column `x_k / rms_k`. Then `Z' = Z T` per
     level, `b = T b'`, `Sigma = T Sigma' T'`, exact for those
     structures. `autoscale_frame()` centers the Z columns;
     `autoscale_map()` maps such a block as a whole
     (`autoscale_map_block()`), through a square root of Sigma and the
     QR factor of `M'` (`autoscale_theta_root()`,
     `autoscale_root_theta()`), so that `1 - rho^2` near 0 keeps its
     digits. Every other structure (`||`, `cs()` of 3 or more,
     `homdiag()`, an extension's) keeps the 0.84.0 rescaling.
   - `autoscale_plan_base()`: a fixed-effect column the plan centers is
     centered on every non-qualifying column of its predictor (the
     intercept, dummies), by least squares, and scaled by the sd left;
     `autoscale_map()` moves those columns' coefficients
     (`p_b' = p_b + C p_j`). A predictor whose only such column is the
     intercept keeps the 0.84.0 plan exactly (mean and sd). Without it,
     `trt * year` (x = trt (2000 + 3 z)) left the pre-fit's
     coefficient block ill-conditioned: all 20 `fac_year` and
     `fac_dose` pre-fits were called unconverged and the default kept
     the plain fit up to 10.2 units short (`oos-after1.tsv`).
2. The outer Hessian in the centered coordinates (items 5045, 5074).
   - `autoscale_re_basis()` (`R/autoscale.R`): for each centered block
     with a column whose ratio is above `autoscale_slope_ratio`, the
     block's `theta` positions, maps `to_raw()`/`to_c()` and their
     Jacobian. `outer_re_basis()` assembles them per fit (cached on the
     fit); `outer_re_coords()` gives the outer point and gradient as
     functions of coordinates `q` that follow each block's exact map
     (a straight line along the Jacobian is not enough: a nested
     year's correlation parameter at -6.4e5 moved by most of itself
     over one step of 1e-3). It applies whatever `autoscale` is: the
     coordinates change only what rounding costs.
   - `fit_outer_hessian()` (`R/se-check.R`): where `outer_re_basis()` is
     not NULL, the central differences run in those coordinates, `H` is
     mapped back by the Jacobian's inverse, and `Hq`, `J`, `Eq` are kept;
     every other fit takes the old branches unchanged.
     `fit_outer_hessian_at()` keys on the same basis.
     `autoscale_sdreport()` gives `cov.fixed = J Hq^-1 J'`.
   - `se_reparam_cov()` (`R/se-reparam.R`) tries its route from
     `se_ridge_screen` (where tier 3 would read the direction) when such
     a block exists, and both it and `headroom_reparam_hessian()`
     (`R/fit.R`) take `outer_re_hessian()` (the Hessian above) in place
     of `reparam_hessian_refined()` there. `reparam_basis()` carries the
     block as kind `"recov"` when given the estimates.
   - `se_edge_cor()`: a correlation of such a block that is inside the
     clamp in the centered coordinates is not an edge
     (`se_cor_inner_centered()`).
3. Docs: `frmtmb_control(autoscale =)` (`R/fit.R` roxygen, man page),
   NEWS, the roxygen of the functions above.

## Step 1: item 5025 reproduced on rellib-r23

`dev/slopecenter-oos.R before`, log `dev/slopecenter-log/oos-before.tsv`,
summary `dev/slopecenter-oos-sum.R` (log `oos-sum-before.log`). The
designs are the review's (`dev/reviews/slopetrig-review-designs.R`,
seeds 1 to 10) plus five in `dev/slopecenter-designs.R`: `grby3` (the
release review's three-level `gr(by =)` design of
`dev/reviews/rel084-review-slopetrig.R`, seed 8440 + k; k = 1 is the
review's fit), `diag_year` (`(1 + x || g)`), `cs3_year`
(`cs(1 + x1 + x2 | g)` with x1 a year), `ust_year`
(`gr(g, dist = "student")`) and `year_x` (item 5033's design). Arms
per case in one process: ref (the affine twin, where one exists), F
(`autoscale = FALSE`), T (`autoscale = TRUE`), D (the default). Short is
more than 1e-3 below the best arm of every library summarized; "false"
is a fit within 1e-3 of that best which warns.

```
       design  n eng shF shD silD     maxD shT silT     maxT falseD falseT shRef
   two_slopes 10  10  10  10    2 4.37e+01  10    2 4.37e+01      0      0     0
  nested_year 10  10  10  10    1 6.46e+01  10    1 6.46e+01      0      0     0
     fac_year 10   0   8   8    0 1.02e+01   7    0 1.02e+01      1      3     0
     fac_dose 10   0   6   6    0 8.30e+00   5    0 8.33e+00      0      5     1
    grby_year 10  10  10   7    2 1.56e+01   7    2 1.56e+01      2      2     0
      cs_year 10  10  10  10    0 4.11e+01  10    0 4.11e+01      0      0     0
        grby3 10  10  10  10    0 1.81e+01  10    0 1.81e+01      0      0     0
TOTAL before n 220 ; D short 64 (silent 7, max 64.6) ; T short 59 (silent 5, max 64.6) ; F short 152 ; D false warn 33 ; T false warn 38
```

The item's counts hold on 0.84.0: two slopes, nested and `cs()` 30 of
30 short, 3 silent; `gr(by =)` 7 of 10, 2 silent; `trt * year` 8 of 10
under the default (not engaged), 7 of 10 under `autoscale = TRUE`. The
release review's `gr(by =)` fit is `grby3` seed 1, 18.1 short.

## Step 2: after (out of sample)

`dev/slopecenter-oos.R after`, log `oos-after3.tsv` (and `oos-final.tsv`
on the final build: the same counts, `oos-sum-final.log`), summary against the
before arm `oos-sum-after3.log` (the best arm is over both libraries):

```
       design  n eng shF shD silD     maxD shT silT     maxT falseD falseT shRef naD tD_tF tD_tF90
   binom_year 10  10  10   0    0 4.25e-09   0    0 4.25e-09      0      0     0   0 1.440   2.010
   binom_dose 10  10   7   0    0 1.11e-08   0    0 1.11e-08      0      0     0   0 0.709   1.240
      nb_year 10  10  10   0    0 9.18e-09   0    0 9.18e-09      0      0     0   0 1.510   1.880
      nb_dose 10  10   0   0    0 1.04e-08   0    0 1.04e-08      0      0     0   0 0.936   1.040
   two_slopes 10  10  10   0    0 0.00e+00   0    0 0.00e+00      0      0     0   0 1.380   1.600
 two_slopes_b 10  10   0   0    0 1.50e-09   0    0 1.50e-09      0      0     0   0 0.799   1.090
   sigma_year 10  10   5   0    0 6.42e-09   0    0 6.42e-09      0      0     0   0 0.605   0.878
  nested_year 10  10  10   0    0 0.00e+00   0    0 0.00e+00      2      2     1   0 1.000   1.650
      mm_year 10  10   9   0    0 3.52e-09   0    0 3.52e-09      0      0     0   0 1.500   1.680
 outlier_dose 10   0   2   2    2 5.46e-02   1    1 3.09e-02      1      0     1   0 1.000   1.340
  year_zero30 10   0   1   1    0 3.74e-01   0    0 4.73e-06      1      0     0   0 1.170   1.790
     fac_year 10  10   8   0    0 5.72e-04   0    0 5.72e-04      5      5     0   0 0.814   1.330
     fac_dose 10  10   6   1    0 1.37e-03   1    0 1.37e-03      1      1     1   0 1.070   1.590
    grby_year 10  10  10   0    0 8.74e-10   0    0 8.74e-10      3      3     0   0 1.390   2.520
      ar_year 10  10   8   0    0 1.06e-09   0    0 1.06e-09      1      1     0   0 0.873   2.020
      cs_year 10  10  10   0    0 0.00e+00   0    0 0.00e+00      0      0     0   0 1.450   2.080
  subset_year 10  10   8   0    0 1.01e-08   0    0 1.01e-08      1      1     0   0 1.260   1.790
        grby3 10  10  10   0    0 1.63e-09   0    0 1.63e-09      4      4     1   0 4.040   7.520
    diag_year 10  10   7   0    0 5.12e-08   0    0 5.12e-08      0      0     0   0 2.120   3.370
     cs3_year 10  10   6   0    0 8.16e-04   0    0 8.16e-04      0      0     0   0 1.780   2.000
     ust_year 10  10   5   0    0 2.53e-09   0    0 2.53e-09      0      0     0   0 0.782   1.580
       year_x 10  10  10   0    0 1.59e-09   0    0 1.59e-09      0      0     0   0 1.220   1.510
TOTAL after n 220 ; D short 4 (silent 2, max 0.374) ; T short 2 (silent 1, max 0.0309) ; F short 152 ; D false warn 19 ; T false warn 17
```

Acceptance table, the default (D), before and after:

```
                         short (silent, max)            warned at the maximum
design set               before          after          before   after
5025 designs (70 fits)*  61 (5, 64.6)    1 (0, 1.37e-3)  1        13
all 220 fits             64 (7, 64.6)    4 (2, 0.374)   33       19
calibration grids 1920    1 (1, 1.83e-3) 0 (0, 5.88e-5) 59       13
  of them ratio-engaged   -               -             36/1199  12/1200
```

\* two_slopes, nested_year, cs_year, grby_year, grby3, fac_year,
fac_dose. Counted from `oos-sum-before.log` and `oos-sum-after3.log`
(per design rows above) and `grid-sum.log`. The one 5025 fit left is
`fac_dose` seed 10, 1.37e-3 short and warned, which `autoscale = TRUE`
also stops at. The 3 other short fits of the 220 are on designs the
default does not engage (ratio 1.57 and 1.82), unchanged from before:
filed LOW. `autoscale = TRUE`: 59 short of 220 before, 2 after
(`outlier_dose` seed 3, 0.031, not engaged by the default either; and
`fac_dose` seed 10).

Per structure: `us()` two slopes, nested, `gr(by =)` (two designs),
`mm()`, `ar()`, `subset()` and `cs()` at dimension 2 are centered with
the exact map, 0 short. `trt * year` engages through the new ratio and
the base centering, 0 short of 10 (`fac_year`), 1 of 10 at 1.37e-3
(`fac_dose`). `||` (`diag_year`) and `cs()` of three columns
(`cs3_year`) are not centered (the centered model would be another
model): they were not short before (max 5.12e-8 and 8.16e-4) and are
not after. `gr(dist = "student")` (`us_t`) is centered: 0 short before
and after.

## Step 3: the calibration grids (no regression, item 5097, cost)

`dev/slopecenter-calib.R`, `-calib2.R` (copies of lane slopetrig's grid
scripts with this round's libraries and the default's warning texts),
run by `dev/slopecenter-grids.sh`, summarized by
`dev/slopecenter-grid-sum.R before after2`, log `grid-sum.log`:

```
before: cases 1920 ; short F 389 ; short T 1 (max 0.00183) ; short D 1 (silent 1, max 0.00183) ; ref short 0
  D warns at the maximum: 59 of 1919 (engaged 58) ; of the ratio rule's engaged fits (spread >= 0.05): 36 of 1199
  time D / F where engaged: median 1.38, 90th 2.25 (n 1520) ; where engaged and F not short: median 1.33, 90th 2 (n 1131)
       grid design c0  r fam form seed    ratio  shortD wD
 calib2-gau binlev  3 NA gau    x    8 7.056892 0.00183  0
after: cases 1920 ; short F 389 ; short T 0 (max 5.88e-05) ; short D 0 (silent 0, max 5.88e-05) ; ref short 0
  D warns at the maximum: 13 of 1920 (engaged 12) ; of the ratio rule's engaged fits (spread >= 0.05): 12 of 1200
  time D / F where engaged: median 1.14, 90th 1.83 (n 1520) ; where engaged and F not short: median 1.17, 90th 1.83 (n 1131)
```

- Nothing short on 1920 fits (before: 1). Item 5097's fit (the 0/1
  column on level 3, seed 8, 1.83e-3 short and silent) reaches the
  maximum.
- Item 5045's count, the ratio rule's engaged fits that warn at the
  maximum: 36 of 1199 before, 12 of 1200 after. The warnings left:
  "Standard errors are not available" 10, "false convergence (8)" 3,
  "Large maximum absolute gradient" 1 (counts of texts, `grid-sum.log`).
- Cost of the default where it engages, against `autoscale = FALSE`:
  median 1.38 and 90th percentile 2.25 times before, 1.14 and 1.83
  after (1520 fits); where it was not needed (F not short), 1.33 and 2.0
  before, 1.17 and 1.83 after (1131 fits). Out of sample, the per-design
  medians are in the `tD_tF` columns above; the largest is `grby3`
  (4.04, 90th 7.52; before 20.7 and 44.8). Single elapsed times per fit
  (`proc.time()`), so a ratio of one fit is noisy; the counts are over
  1520 and 1131 fits.

## Step 4: item 5074, standard errors (and 5045's warnings on the same fits)

`dev/slopecenter-se.R <before|after>`, logs `se-before.log`,
`se-after1.log` (centering only), `se-after4.log` (final code but the
straight-line Hessian), `se-final.log` (final build). Reference: the
same model on the centered, standardized column (Z); its sd and
correlation SEs in x's units by the delta method through
A = [[1, -m/s], [0, 1/s]]. Relative differences D/Z - 1:

```
case (seed, sd of x)           fixef SE   fitted SE (max)  sd SEs        cor SE      warnings
year s3 seed2 int (5074)
  before                       -0.00632   0.0287           -0.191        NaN         1 (theta_3 flat)
  centering only               -0.00554   0.0283           -0.191        NaN         2
  after                        1.46e-05   4.32e-06         6.4e-06       -7.31e-05   0
year s1 seed3 int
  before                       -0.0101    0.0996           -0.281        NaN         2
  after                        -1.42e-05  0.000149         5.4e-05       -0.000112   0
pois year seed2 int
  before                       -0.00572   0.00825          -0.121        NaN         1
  after                        7.44e-05   3.22e-06         -5.5e-06      0.000138    0
year s3 seed2 fix   before     -2.05e-05  0.000242         0.00176       0.00235     0
                    after      -1.44e-05  6.89e-05         1.3e-05       3.72e-06    0
year s3 seed1 int   before     0.00119    0.00343          -0.0075       -0.000573   0
                    after      -7.86e-06  8e-06            -4.5e-07      -2.13e-06   0
```

(`hypothesis("Intercept > 0")` Est.Error on the 5074 case: 0.175983
before, 0.177105 after, twin 0.177102.) Centering alone (the reported
fit is still in the user's parameterization) does not change the
standard errors: the Hessian is the issue, not the optimum. With the
Hessian in the centered coordinates every case agrees with the twin
within 1.5e-4, with no warning; the two non-year controls (5 + 0.1 z,
age 40 + 10 z) agree within 3.2e-6 before and after.

`dev/slopecenter-dbg2.R` shows the mechanism on the 5074 fit: in
natural units the cross terms of `theta_3` were 15 percent off, the
fixed intercept's SE from `solve()` was 0.1766 against the twin's
0.17710, and tier 3 dropped `theta_3` as flat; along the centered
coordinates tier 1 kept every SE (0.177097).

## Step 5: the guard's condition absent

- A slope proportional to its intercept in the centered coordinates
  (true correlation at its limit there, `dev/slopecenter-bnd.R`, seeds 1
  to 5, logs `bnd-before.log`, `bnd-after.log`): the centered
  correlation is past the clamp, so `se_cor_inner_centered()` names
  nothing and `se_edge_cor()` judges as before. The default warned
  ("false convergence (8)", "Large maximum absolute gradient") on 4 of
  5 before and after, where the twin gives the boundary message; after,
  its log-likelihood is above the twin's on all four (before, below it
  on 4 of 4, by 2.0e-4 to 2.6e-3). Pre-existing, filed LOW.
- A column near its spread's scale (ratio about 1): no centered block,
  `outer_re_basis()` NULL, every Hessian branch the old one
  (test "a correlation far out in a year's units is not an edge").
  `test-autoscale.R`'s "a slope column near its spread's scale leaves
  the fit alone" (Days 0 to 9, the dose on half the rows) still holds
  bit for bit with `autoscale = FALSE`.
- Item 5419's design (`dev/slopecenter-5419.R`, the review's
  `squant-short-compat2.R`): output identical before and after
  (`5419-before.log`, `5419-after.log`), so not reached. Item 5088's
  design (x = s z, ratio about 1) has no centered block: not reached by
  construction.

## Tests

New file `tests/testthat/test-slope-center.R` (4 tests); in
`tests/testthat/test-autoscale.R` the test "a slope column far from 0
against its spread engages the default" no longer leaves the year with
no fixed x out of its SE checks and no longer allows the three
warnings of item 5045 (only the code-8 message at the maximum,
`allow_at_max()`).

Seen failing on rellib-r23 (`dev/slopecenter-testfile.R before`, log
`t-center-before.log`, the file with the `fac` seed 9 case still in):

```
RESULT test-slope-center.R pass=15 fail=27 err=2 skip=0 warn=4
```

Behavioral failures: the six fits 43.66, 9.37, 41.09, 15.63, 5.55
and 3.84 units short, with warnings on some; the year SE checks (fixef
SE 0.0063, 0.0101, 0.0057 off; fitted SE 0.067, 0.152, 0.083 off;
VarCorr SEs NaN; "Standard errors are not available" warnings). The two
errors are the weak form (functions this lane adds).

After, reference BLAS (`t-center-after1.log`, then the final file):
`pass=58 fail=0 err=0 skip=0 warn=0`; with `fac` seed 9 removed (below)
`pass=55`, OpenBLAS 0.3.26 and 0.3.32 (`t-center-ob0326.log`,
`t-center-ob0332.log`): `pass=55 fail=0 err=0 skip=0 warn=0`.
`test-autoscale.R`: reference `pass=266` before the edit
(`t-autoscale-after1.log`); after the edit, OpenBLAS 0.3.26 and 0.3.32
`pass=268 fail=0 err=0 skip=0 warn=0` (`t-autoscale-ob0326.log`,
`t-autoscale-ob0332.log`).

Over roundings (`dev/slopecenter-ulp.R`, y * (1 + 2e-15 k), k = 0..20,
x for the poisson counts; logs `ulp-ref.log`, `ulp-ob0326.log`,
`ulp-ob0332.log`): every case of the test file at the maximum on 21 of
21 and with no warning on 21 of 21, the year SE checks 21 of 21, on all
three BLAS. The `trt * year` seed 9 case reaches the maximum on 21 of 21
but warns on 6 (reference), 2 (0.3.26) and 2 (0.3.32) of 21 ("false
convergence (8)" with "Standard errors are not available for 2 of 10");
it was taken out of the test and is part of the filed MEDIUM item.

## Not done, and why

- The remaining warnings at the maximum (19 of 220 out of sample, 12 of
  1200 on the grids): the user-parameterization density loses digits
  near a singular Sigma (`dev/slopecenter-dbg6.R`: noise 0.24 and 0.99
  of the centered Hessian's entries on two rows of `grby3` seed 1; the
  inner solver's tolerance does not change it). A density through the
  triangular factor (`dev/slopecenter-dbg7.R`, logs `dbg7-plain.log`,
  `dbg7-tri.log`) cut 24 warnings on 12 such fits to 13, but left 5 fits
  9.7e-5 to 1.3e-3 lower and one with "NaNs produced", and it would
  change every `us()` fit's rounding; not adopted. Filed MEDIUM.
- The start alternative of review finding 7 (log sd - log rms): not
  built; centering fixes the designs it did not.
- Item 5825 (autoscale's `optimHess()`): context only, unchanged.
- Item 5913: not settled (no run was made; it is a 1000-group fit).
- The equivalence survey is not remeasured: its slope columns are
  `round(rnorm(n), 3)` (ratio near 1), so no centered block forms; the
  base centering of X needs a planned column, which its fits do not
  engage on.
- The brms-suite ledger is not regenerated (consolidation does it).

## Files touched

- `R/autoscale.R` (owned): `autoscale_plan()`, new
  `autoscale_plan_base()`, `autoscale_block_cols()`, new
  `autoscale_center_on()`, `autoscale_plan_z()`, new
  `autoscale_center_cs`, `autoscale_center_block()`,
  `autoscale_theta_root()`, `autoscale_root_theta()`,
  `autoscale_frame()`, `autoscale_map()`, new `autoscale_map_block()`,
  `autoscale_re_basis()`, `autoscale_block_maps()`, `outer_re_basis()`,
  `outer_re_coords()`, `outer_re_hessian()`, `autoscale_sdreport()`,
  roxygen of `autoscale_slope_ratio`.
- `R/se-check.R`: `fit_outer_hessian()` (one new branch, the key),
  `fit_outer_hessian_at()` (the key), `se_edge_cor()` (one condition),
  new `se_cor_inner_centered()` after it.
- `R/se-reparam.R` (cumse's area): `reparam_basis()` (a block of kind
  `"recov"` before its return), `se_reparam_cov()` (the threshold of
  `weak` and the Hessian it takes). Two small hunks.
- `R/fit.R`: `headroom_reparam_hessian()` (its gate and the Hessian it
  takes) and the roxygen of `frmtmb_control(autoscale =)`.
- `man/frmtmb_control.Rd` (roxygenised).
- `tests/testthat/test-slope-center.R` (new), `tests/testthat/test-autoscale.R`
  (one test).
- `NEWS.md`: a new `# frmtmb (development version)` section.
- `dev/test-backlog.md`: CLOSED lines under 5025, 5045, 5074, 5097; new
  section "Filed in the round of 2026-11-22", lane slopecenter, three
  items.
- New dev scripts `dev/slopecenter-*.R`, `dev/slopecenter-*.sh`, this
  file.

## Last edits, and the final build

After the grids and the OpenBLAS runs above, three edits, none of which
changes a count above:

- `autoscale_decide()` plans the fixed columns' base centering
  (`autoscale_plan_base()`) only for a fit that engages, and reads its
  decision off the 0.84.0 sd; `autoscale_re_basis()` never asks for it.
  Before, every fit with a qualifying column paid a dense least-squares
  fit on its non-qualifying columns at decision time and again at the
  Hessian.
- `autoscale_plan_base()` thins rows evenly above
  `frmtmb.unit_ls_cells` entries, as `predictor_ls()` does (any
  coefficients keep the map exact).
- `opt_basis()` asks `reparam_basis(recov = FALSE)`: the optimizer keeps
  its natural coordinates for a covariance block; only the standard
  errors and the headroom take the centered ones.

On the final build: `test-slope-center.R` `pass=55 fail=0 err=0 skip=0
warn=0` (`t-center-final.log`); `dev/slopecenter-se.R`
(`se-final.log`, the table above); `dev/slopecenter-oos.R`
(`oos-final.tsv`, `oos-sum-final.log`): `D short 4 (silent 2, max
0.374) ; T short 2 ; D false warn 19`, every per-design count as in
`oos-after3`; `dev/slopecenter-ulp.R` (`ulp-final.log`): as
`ulp-ref.log` (every test case 21 of 21; `fac` seed 9 warns on 6).

## Every suite, one file per process (final build)

`dev/release/run-par.sh slopecenter-suite dev/slopecenter-log/jobs-all.txt 2`
with `NOT_CRAN=true`, `FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` =
the lane library; log `dev/release/slopecenter-suite.log`,
`SLOPECENTER-SUITE ran 554 of 554`. The `lib:` line of all 554 files
names the lane library for frmtmb (the extensions are rellib-r23's;
none changed).

```
frmtmb           354 files pass=29900 fail=0 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

Skips: core's are the drmTMB tier (13), the scale tier and
`test-fuzz.R`'s gate; every extension skip is the scale tier.
`test-drmtmb-agreement.R` with `FRMTMB_DRMTMB_FIT_TESTS=true`
(`t-drmtmb.log`): `pass=131 fail=0 err=0 skip=0 warn=0`.

## Every suite, one session each (forward, reverse, preload)

`dev/release/run-sessions.sh slopecenter-sessions 2`, same environment,
log `dev/release/slopecenter-sessions.log`: `ran 26 of 27`. 24 sessions
`fail=0 err=0 warn=0`, each extension's counts equal to its one-file run
(`frmtmb reverse files=354/354 pass=30068 fail=0 err=0 skip=15 warn=0`).
The disk of the machine filled during the run (the C: drive is shared
by every lane; 77 GB free when I looked, after it cleared):
`frmtmb forward` ended `err=15 warn=11`, every one of them "No space
left on device" or a Stan link or DLL load that failed for it
(`test-brms-methods.R`, `test-brms-priors.R`), and `frmtmb preload`
could not open its output file. Those two sessions were run again
(`dev/slopecenter-sessions2.sh`, below). 179 LEAK lines, every one
tagged `[with load of ...]` or `[extension session state]`; no untagged
line. I deleted `dev/ciharden-out/` (925 MB) when I saw the disk full.

Rerun of the two (`dev/slopecenter-sessions2.sh`, outputs under
`dev/release/slopecenter-sessions2-sessions/`):

```
SESSION frmtmb forward files=354/354 pass=29900 fail=0 err=0 skip=15 warn=0
SESSION frmtmb preload files=354/354 pass=30174 fail=0 err=0 skip=17 warn=0
```

No untagged LEAK line in either. So 27 of 27 sessions are `fail=0 err=0
warn=0` on the final build.

## Release

Bump: minor (three BREAKING changes of autoscale's behavior). Floors:
none. No extension calls a function this lane changed (grep of
`extensions/*/R` for `autoscale_`, `fit_outer_hessian`, `reparam_basis`,
`se_reparam_cov`, `se_edge_cor`, `headroom_reparam_hessian`), and their
suites pass against this core from rellib-r23's builds.

## Merge notes

- `R/se-reparam.R` is cumse's file: two small hunks in
  `reparam_basis()` (a `recov` argument and a block before the return)
  and two in `se_reparam_cov()` (the `weak` threshold, the Hessian it
  takes). `R/fit.R`: the call in `opt_basis()` (`recov = FALSE`) and
  `headroom_reparam_hessian()`; the roxygen of `frmtmb_control()`.
- `R/se-check.R`: `fit_outer_hessian()`, `fit_outer_hessian_at()`,
  `se_edge_cor()` and the new `se_cor_inner_centered()`; no other lane
  names these.

## R CMD check --as-cran

`dev/slopecenter-check.sh` on the final tree (core only; no extension
changed), `_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`, pandoc and TinyTeX on
PATH, `R_LIBS` = lane library, rellib-r23, user library; log copied to
`dev/slopecenter-log/check.log`: examples OK, tests OK (29 min),
vignettes OK, `Status: 1 NOTE`, the expected one ("Skipping checking
math rendering: package 'V8' unavailable"). The check tree is deleted.

## Fix round 1 (review `dev/reviews/2026-11-24-slopecenter.md`: FIX)

All numbers below are from the fix-round build (logs tagged `fix3`
unless said otherwise); "before" is rellib-r23.

### F1 (HIGH): the design's coordinates beside the covariance block's

`outer_re_hessian(fit, p, free, M)` now differences along the whole
basis `M` of `reparam_basis()`: each covariance block through its exact
map, every other column (a fixed design's block among them) as a
straight line, central differences with one Richardson step, as
`reparam_hessian()` takes them. `se_reparam_cov()` and
`headroom_reparam_hessian()` pass their `M`. It returns NULL where the
diagonal is not positive (a first fix-round build let `se_reparam_cov()`
stop on `eigen()` of NaN on the two-slope year, seed 6, under
`autoscale = FALSE`).

`y ~ x + I(x^2) + (1 + x | g)`, x = 2000 + 3 z (the review's
`slopecenter-review-quad2.R`, rerun; log `quad2-fix1b.log`), mode A
(the lane as built):

```
seed 7 default/FALSE  SE 21880 21.88 0.005469, 0 warnings  (first build: 60190 60.19 0.01505)
seed 8 default/FALSE  SE 22160 22.16 0.005542, 0 warnings  (first build: NaN, gradient warning)
seed 9 default        at the maximum (+1.1e-9), SE 21250 21.25 0.005313, 0 warnings  (first build: 14.3 short)
```

These are the review's mode B and C values, which match its Richardson
reference. New test "a raw quadratic in a year beside a year slope
keeps its SEs" (seeds 7 to 9: at the twin's maximum, no warning, fixef
SEs mapped from the twin within 1e-3, fitted SEs within 1e-3). Seen
failing with the first build's `outer_re_hessian()` put back in the
session (`dev/slopecenter-oldhess.R`, log `t-center-oldhess.log`):
`pass=61 fail=7`: fixef SE 1.751 off (seed 7), NaN with the gradient
warning (seed 8), 1.347 (seed 9); fitted SE 0.574, 0.299, 0.449. It
passes on rellib-r23 (0.84.0 was right there).

### F2 (HIGH): autoscale_choose()

The plain fit's warnings of class `frmtmb_conv_code`,
`frmtmb_conv_gradient` and `frmtmb_conv_gradient_nonfinite` are no
longer counted for it. Re-measured on the cases the rule was built for
(`dev/slopecenter-choose.R`, logs `choose-before.log`,
`choose-fix3.log`), identical before and after:

```
sep: fits=30 fewer=0 same_par=30 err=0
skew: fits 108 ; default below FALSE by > 1e-6: 0 ; default above FALSE by > 1e-6: 11 ; default warns less: 3 ; more: 0 ; default warnings total 0
quad seed 9: default - twin 1.1e-09 (0 warnings) ; FALSE - twin -14.3 (1 warnings)
```

(the separated bernoulli fits, seeds 501 to 530: the default keeps the
plain fit and its warnings on 30 of 30; the skew-normal grid of
`dev/predfix-p2-skewwarn.R`: the default is never below
`autoscale = FALSE` and warns less only where FALSE stalls with a
warning.) On the final build F1's fix alone already brings seed 9 to
the maximum, because the plain fit's gradient warning was an artifact of
the first build's Hessian; so a session with the old rule put back
(`dev/slopecenter-oldchoose.R`, `t-center-oldchoose.log`) passes the
test file too. The rule change stands on the review's argument and the
re-measure above, not on a failing test.

### F4 (LOW): the nested seed 506 under autoscale = FALSE

`dev/slopecenter-f4.R`, `-f4b.R`, `-f4c.R`. Cause: the first build's
Hessian no longer called `theta_3` (the first level's correlation, -1065
in x's units) flat, which was the only warning; the 0.389 is in the
second level, whose slope sd stopped at exp(-28.5) with its correlation
parameter at -1.95 and was called a boundary. With the rest held in x's
units every move of that sd up loses. Fix: `se_sd_move()` (in
`se_sd_gain_up()`) also moves an sd of a centered block with the rest of
the block held in the centered coordinates, once with the correlations
of its row held and once with them at 0. The best gain over the moves
decides "short"; whether the likelihood reads the sd (`moved`) and the
escape (`sd_up_escape()`, new attribute `plain`) read the plain move
alone. Two earlier fix-round builds used the centered moves for those
too, and lost the warnings of 6 short F fits (two-slope year seed 6,
29.5 short, became a boundary message; `fsil-fix2.log`); the final one
loses none. After (`f4-fix3.log`): the fit warns "Standard errors are
not available for 1 of 8 parameters. theta_5: the fit stopped short of
the maximum". Over the grids and out of sample (`dev/slopecenter-fsil.R`,
log `fsil-fix3.log`):

```
calib-gau      n  480 | F short before 206 (silent 147) after 206 (silent  95) | lost warning 0, gained 52 | F at max warned before 6 after 1
calib-pois     n  480 | F short before 160 (silent 110) after 160 (silent  70) | lost warning 0, gained 40 | F at max warned before 4 after 0
calib2-gau     n  480 | F short before  23 (silent  20) after  23 (silent  15) | lost warning 0, gained 5 | F at max warned before 3 after 1
calib2-pois    n  480 | F short before   0 (silent   0) after   0 (silent   0) | lost warning 0, gained 0 | F at max warned before 0 after 0
oos            n  220 | F short before 152 (silent 100) after 152 (silent  38) | lost warning 0, gained 62 | F at max warned before 7 after 3
```

### F5 (LOW): tests

- Test 4 asserts `se_edge_cor()` and `length(sdr_of(f)$se_lost) == 0`
  before the call to the lane's new function, so it fails on base for a
  behavioral reason; `f2` is fitted under `allow_warnings()` with its
  two texts named.
- On rellib-r23 (`t-center-fix1-before.log`): `pass=28 fail=25 err=2
  skip=0 warn=4`; test 4 fails on `se_lost` (length 1) and its escaped
  "Standard errors are not available ... theta_3" warning before the
  weak-form error. The new F1 test passes there (above).
- Reference BLAS, fix-round build: `test-slope-center.R pass=68 fail=0
  err=0 skip=0 warn=0`, `test-autoscale.R pass=268`, `test-predfix.R
  pass=92` (logs `t-*-fix3.log`).

### F3 (MEDIUM) and F6 (LOW): records

The backlog item now carries the per-design rates (`trt * year` 5 of 10
here, 4 of 8 in the review's seeds), the review's noise measurement
(5e-5 to 1.1e-4 on the user's tape against 3e-10 centered), and both
routes, as a user decision; neither is built. NEWS says only what was
measured on this build: the 5074 fit within 7.4e-5 (`se-fix3.log`:
fixef 4.07e-5, fitted 8.79e-6, sds 1.13e-5, correlation -7.36e-5), six
other fits within 1.6e-4, the quadratic's three fits, and 15 of 1200
grid fits still warning at the maximum.

### Re-measured acceptance (fix-round build)

```
out of sample (oos-sum-fix3.log): D short 4 (silent 2, max 0.374) ; T short 2 ; D false warn 19 ; T false warn 17
  5025 designs (70 fits): short 1 (0 silent, 1.37e-3), as before the fix round
grids (grid-sum-fix3.log): short D 0 (max 5.88e-05) ; D warns at the maximum 16 of 1920, ratio-engaged 15 of 1200 (36 of 1199 on 0.84.0)
  time D / F where engaged: median 1.14, 90th 1.8 (n 1520)
```

The grids' count of warnings at the maximum is 15; the first build
gave 12. Which change moved those 3 was not measured.

Over roundings (`ulp-fix3.log`, 21 draws): every case of the test file,
the three quadratic seeds included, at the maximum, no warning and SE
checks on 21 of 21; `fac` seed 9 (not in the test) warns on 6.

### OpenBLAS (fix-round build)

`dev/slopecenter-obrun.sh fix3` (log `obrun-fix3.log`; builds "Rlapack:
616 to OpenBLAS" for 0.3.26 and "617 to OpenBLAS" for 0.3.32):

```
0.3.26 RESULT test-slope-center.R pass=68 fail=0 err=0 skip=0 warn=0
0.3.26 RESULT test-autoscale.R pass=268 fail=0 err=0 skip=0 warn=0
0.3.26 RESULT test-predfix.R pass=92 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-slope-center.R pass=68 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-autoscale.R pass=268 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-predfix.R pass=92 fail=0 err=0 skip=0 warn=0
```

The ulp draws under both: every test case 21 of 21 on all three checks,
the quadratic seeds included; `fac` seed 9 warns on 2 of 21 under each.
`dev/ciharden-out/` is deleted.

### Every suite, one file per process (fix-round build)

`dev/release/run-par.sh slopecenter-suite`, 2 jobs, same environment as
before; `SLOPECENTER-SUITE ran 554 of 554`, the lane library on all 554
`lib:` lines:

```
frmtmb           354 files pass=29913 fail=0 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

`test-drmtmb-agreement.R` with its gate (`t-drmtmb-fix.log`):
`pass=131 fail=0 err=0 skip=0 warn=0`.

## Fix round 1, route (b) (the user's decision of 2026-11-24 on F3)

### What it does

`autoscale_route_b()` (`R/autoscale.R`), called from `fit_assembled()`
after the fit on the user's objective from the pre-fit's template:

- Only where the pre-fit was kept as the start (verdict TRUE), its
  optimum is an interior maximum (`autoscale_fit_sound()` on the
  pre-fit: code 0 and a positive definite curvature), the plan has a
  centered block with a ratio above 2 (`autoscale_re_basis()`), and the
  two objectives are the same model up to a constant: no prior entry,
  no finite bound, ML without `profile`, no quadrature, importance
  sampling or whitened design, nlminb. Elsewhere the present route
  stands. A prior or a bound acts on the pre-fit's own coordinates (the
  pre-fit is handed the user's prior unchanged), so there the mapped
  optimum is not the user's MAP in general; I did not try to prove it
  for any prior and fall back for all.
- The mapped optimum `p*` is the template; `f(p*)` is the user's
  objective there. The noise of the user's objective at `p*` is the
  largest residual of a quadratic fitted at 13 points 1e-5 apart along
  each centered theta coordinate (`autoscale_tape_noise()`, the review's
  measure). The polish (the fit from `p*`) is kept only if it gains
  more than `se_noise_mult` (10) times that noise; otherwise `p*` is
  reported with the pre-fit's convergence code and message, and the
  pre-fit's tape and estimates are kept on `opt$prefit_point`.
- Consistency with the reported point: `fit_outer_hessian()` returns,
  for such a fit, the pre-fit's Hessian at its optimum (`Hq`, central
  differences of its gradient), the user's `H = J^-T Hq J^-1` with `J`
  the Jacobian of the exact map (`prefit_jacobian()`; at a stationary
  point the map's second derivatives drop out), and `J`; so
  `autoscale_sdreport()` gives `cov.fixed = J Hq^-1 J'`, and
  `cov_from_hessian()` takes that covariance as a factor first
  (`prefit_cov()`, tier 4) where `Hq` is positive definite above its
  noise. `outer_re_hessian()` (the SE route in a basis and the headroom)
  returns `Hq` and `J`. The gradient the convergence checks, the
  headroom, `diagnose()` and `se_reparam_cov()` read at the reported
  point is the pre-fit's gradient taken through the map, `J^-T g`
  (`fit_outer_gr()`), not the user's tape's, which is the noise the
  route avoids. The reported log-likelihood is the user's objective at
  `p*`.

### Measurements (route-(b) build, logs tagged `rb1`)

`dev/slopecenter-rbcmp.R rb1` (log `rbcmp-rb1.log`; "present" is the
fix-round build without route (b), tag `fix3`; short = more than 1e-3
below the best arm of all three libraries):

```
oos          n  220 | before short=64 silent=7 warn_at_max=33 | present short=4 silent=2 warn_at_max=19 | route b short=4 silent=2 warn_at_max=13
             route b - present log-likelihood: min -5.37e-08, below by > 1e-6: 0, > 1e-4: 0, > 1e-3: 0 ; above by > 1e-6: 0
calib-gau    n  480 | before ... warn_at_max=30 | present ... warn_at_max=4 | route b ... warn_at_max=3
calib-pois   n  480 | before ... warn_at_max=28 | present ... warn_at_max=3 | route b ... warn_at_max=0
calib2-gau   n  480 | before short=1 ... warn_at_max=1 | present ... warn_at_max=9 | route b ... warn_at_max=9
calib2-pois  n  480 | every count 0
             (on each grid: route b - present below by > 1e-6: 0)
```

Out of sample, per design, the default warned at the maximum (present
/ route b): `fac_year` (`trt * year`) 5 / 2 of 10, `grby3` 4 / 2,
`grby_year` 3 / 2, nested 2 / 2, `fac_dose`, `ar_year`, `subset_year`
1 / 1 each, and the two designs the default does not engage 1 / 1
each. The ratio-engaged grid fits that warn at the maximum
(`grid-sum-rb1.log`): 36 of 1199 on 0.84.0, 12 of 1200 on the first
lane build, 15 of 1200 on the fix-round build without route (b), 11 of
1200 with it. No fit moved below the present route's log-likelihood by
more than 5.37e-8, out of sample or on the grids.

The 11 engaged fits left out of sample all have a pre-fit that
`autoscale_fit_sound()` refuses (`rb-left2.log` and the traces of
`dev/slopecenter-rbdbg.R`): code 7 or 1 on 9, code 0 with a curvature it
does not call sound on 2. Route (b) for them would need the pre-fit's
curvature with a variance held, as tier 3 holds one; not built.

Standard errors (`se-rb1.log`): on the 5074 fit, fixef SE 2.7e-11,
fitted SEs 1.3e-6, sd SEs 8.8e-10, correlation SE -6.8e-5 against the
twin (the last is the delta reference's own differencing); on the six
other cases within 2.1e-4 (the correlation SE of the year with sd 1).
`dev/slopecenter-choose.R` (`choose-rb1.log`): unchanged (separated
fits 30 of 30 the plain fit, skew-normal as before, the quadratic's
default at the maximum on all three).

Cost, the default's time over `autoscale = FALSE` where it engaged
(medians, 90th percentiles; single elapsed times per fit): out of
sample 1.14 / 2.12 present, 0.97 / 2.09 route (b); grids 1.14 / 1.80
present (`grid-sum-fix3.log`), 1.33 / 2.17 route (b)
(`grid-sum-rb1.log`). The extra cost on the grids is the noise
measurement (13 objective evaluations per centered theta coordinate)
and the pre-fit's Hessian; out of sample it is offset by fits that no
longer run the user's polish to "false convergence".

### Tests

New test "a fit far out is reported at the pre-fit's mapped optimum"
(`trt * year`, seed 9: `opt$prefit_point` set, no warning, at the
twin's maximum, fitted SEs within 1e-3 of the twin's, the gradient
verdict silent; the absent cases: with a prior on class `b`, and under
`autoscale = FALSE`, `prefit_point` is NULL). Seen failing with
`autoscale_route_b()` switched off in the session
(`dev/slopecenter-norb.R`, `t-center-norb.log`: `pass=74 fail=1`, the
`prefit_point` assertion; on that seed the present route warns on 6 of
21 roundings only, so the warning assertion does not fail on the
unrounded data). After: `pass=75 fail=0 err=0 skip=0 warn=0`
(`t-test-slope-center.R-rb1.log`); `test-autoscale.R pass=268`,
`test-predfix.R pass=92`.

Over roundings (`ulp-rb1.log`): every case at the maximum, without a
warning and with its SE checks on 21 of 21, `trt * year` seed 9
included (15 of 21 without a warning on the present route).

OpenBLAS (`dev/slopecenter-obrun.sh rb1`, `obrun-rb1.log`): 0.3.26 and
0.3.32, `test-slope-center.R pass=75`, `test-autoscale.R pass=268`,
`test-predfix.R pass=92`, every one `fail=0 err=0 skip=0 warn=0`; the
ulp draws 21 of 21 on every case and check under both, `trt * year`
seed 9 included.

### Every suite, one file per process (route-(b) build, final code)

`dev/release/run-par.sh slopecenter-suite`, 2 jobs, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane library;
`SLOPECENTER-SUITE ran 554 of 554`, the lane library on all 554 `lib:`
lines:

```
frmtmb           354 files pass=29920 fail=0 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

`test-drmtmb-agreement.R` with its gate (`t-drmtmb-rb1.log`):
`pass=131 fail=0 err=0 skip=0 warn=0`.

### Every suite, one session each (route-(b) build)

`dev/release/run-sessions.sh slopecenter-sessions 2`, log
`dev/release/slopecenter-sessions.log`: `SLOPECENTER-SESSIONS ran 27 of
27`, every session `fail=0 err=0 warn=0` (`frmtmb forward pass=29920`,
`reverse 30088`, `preload 30194`; each extension's counts equal its
one-file run). 218 LEAK lines, every one tagged `[with load of ...]` or
`[extension session state]`; no untagged line.

### R CMD check --as-cran (route-(b) build, final tree)

`dev/slopecenter-check.sh` (core only), same environment as before; log
copied to `dev/slopecenter-log/check-rb1.log`: tests OK (35 min),
`Status: 1 NOTE`, the expected V8 math-rendering note. The check tree
is deleted.

### Release, after the fix round

Bump: minor (four BREAKING items in NEWS). Floors: none (no extension
calls a function this lane changed; their suites pass against this core
from rellib-r23's builds).

Files touched in the fix round, beyond those listed above:
`R/confint.R` (`diagnose_flat()` and `diagnose()` read the gradient
through `fit_outer_gr()`, two lines), and new dev scripts
`dev/slopecenter-{oldhess,oldchoose,norb,choose,f4,f4b,f4c,fsil,rbdbg,
rbcmp,obrun}.R/.sh`.

## Fix round 2 (re-review `dev/reviews/2026-11-24-slopecenter-rereview.md`: FIX)

### R1 (HIGH): the joint covariance in the centered coordinates

What was wrong: TMB builds the joint precision from the inner Hessian
of the user's tape. Near a singular Sigma that Hessian loses digits, as
the gradient does. In-sample `fitted()` SEs with the group effects and
`ranef(condVar = TRUE)` read it, and came out up to 116 percent off at
a year's sd of 0.1 and 1280 times at 0.03, with no warning (the
re-review's `-rr-lin.log`).

What it does now (`R/autoscale.R`):

- `centered_tape()` rebuilds the centered tape of a fit with a block of
  `outer_re_basis()` (the frame and plan the default would pre-fit
  with; the pre-fit's own optimum on route (b), the fit's estimates
  mapped elsewhere), with the Jacobian `J` of the exact outer map and
  its inverse. It is cached in `fit$cache` and dropped at the end of
  the fit (R5). NULL under a prior, a finite bound, REML, `profile`,
  quadrature, importance sampling or a whitened design.
- `centered_joint()` runs `RTMB::sdreport(getJointPrecision = TRUE)`
  on the centered tape at the centered point, handed `J' H J`, and maps
  the joint precision exactly: `Q = K^-T Q_c K^-1`, with `K` block
  diagonal (`J` on the outer parameters, each level's `T` on a centered
  block's effects, `1/scale` on a rescaled block's).
  `sdr_centered_joint()` stores that `jointPrecision`, and up to
  `joint_root_limit()` joint parameters the dense factor
  `joint_root = K R_c^-1` (`V = root root'`, the factor
  `joint_cov_whole()` already reads) and `diag.cov.random` from it.
  Above the limit, `diag.cov.random` comes from sparse solves in the
  centered coordinates.
- `prefit_cov()` (route (b)) now returns tier 1, and
  `autoscale_sdreport()` keeps its factor as `cov_fixed_root`. At tier
  4 the rescue kept a propagated copy, and a reader then went through
  `joint_cov_repair()`'s inverse of `Q_rr` in the user's coordinates.
- Never silent (`joint_lossy_warn()`, class `frmtmb_joint_lossy`, once
  per fit, said by `joint_precision()` and `ranef(condVar = TRUE)` and
  not by sdreport, so `summary()` and `vcov()` stay quiet;
  `fitted_point_se()` lets the class through its muffling handler).
  It is said where there is no centered tape (`sdr$joint_lossy`), and
  where a reader still inverts the mapped precision in the user's
  coordinates: `joint_cov_whole()` without `joint_root` (above the
  dense limit, or where the centered precision does not factor), and
  `joint_cov_repair()`'s inner block where the rescue repaired the
  covariance (`cov_fixed_prop`). For those, `autoscale_sdreport()`
  keeps `sdr$joint_center` (`K`, `K^-1`, sparse `Q_c`, the positions),
  and `joint_reader_check()`, at the first `joint_precision()` read,
  forms the reader's own inverse as the reader forms it and
  `joint_probe()` compares `a' W a` with the exact centered form over
  in-sample-like loads `a = K^-T u` (the fixed effects and one level,
  first and last level of each block, two sign patterns). A relative
  loss above `joint_probe_tol` (1e-5 of a variance), or none
  measured, is said. The cost is the reader's inverse once more, paid
  only by fits that read the joint covariance this way.
- Files: `R/autoscale.R`, `R/predict.R` (`joint_precision()` warns;
  `fitted_point_se()`'s handlers pass the class), `R/methods-fit.R`
  (`ranef(condVar = TRUE)` warns), `R/fit.R` (route (b) gate, cache
  drop, roxygen), tests, NEWS, backlog.

Measured (`dev/slopecenter-r1meas.R`, `y ~ x + (1 + x | g)`,
`x = 2000 + s z`, seeds 11 and 12, largest |ratio - 1| against the
twin on the standardized column; logs `r1meas-*.log`):

```
                  fitted() SE             ranef condSD            warnings
s 3     built     1.8e-10, 5.1e-10        3.9e-12, 4.5e-12        0
        nojoint   2.4e-6,  1.0e-6         2.5e-6,  1.0e-6         reader
s 0.3   built     1.8e-9,  7.5e-9         4.7e-11, 1.8e-9         0
        nojoint   1.1e-2,  2.1e-3         1.2e-2,  2.3e-3         reader
s 0.1   built     9.8e-9,  2.5e-8         3.3e-9,  1.2e-8         0
        nojoint   0.16,    0.61           0.17,    0.65           reader
s 0.03  built     2.3e-8,  2.4e-8         5.8e-8,  1.7e-7         0
        nojoint   3.4,     1.5            3.5,     1.0            reader
s 0.01  built     2.7e-7,  3.9e-7         2.6e-7,  1.3e-6         0
        nojoint   248,     131            257,     1.0            reader
```

"nojoint" is the build with `centered_joint()` returning NULL in the
session (the user's tape's joint precision; "reader" is the
`frmtmb_joint_lossy` warning, which the build before this round did
not give). Route (b) engaged on every fit; log-likelihood against the
twin within 6.3e-13 (R3). The re-review's own `-rr-lin2.R` on this
build (`rr-lin2-fix2.log`): fitted SEs within 2.5e-8 at s >= 0.1 and
2.4e-8 at 0.03, population SEs within 4.9e-7, no warning, no predict()
message. Above the dense limit (`joint_root_max = 10`,
`r1meas-built-root10.log`, before the probe): fitted SEs 2.0e-9 at
s = 3, 3.4e-6 at 0.3, 4.4e-5 at 0.1, 2.4e-3 at 0.03 and 5.8e-2 at
0.01, silent; conditional SDs within 2.1e-5 (sparse centered solves).
That case is now measured at its first read
(`r1meas-built-root10-probe5.log`, the probe's loss of a variance
beside the fitted SE's error): s = 3 5.8e-10 and 3.6e-10 (2.0e-9),
s = 1 6.6e-9 and 1.4e-8 (6.0e-8), s = 0.3 8.2e-7 and 1.6e-6 (3.4e-6),
all quiet; s = 0.1 2.5e-5 and 2.0e-5 (4.4e-5), s = 0.03 9.5e-4 and
7.5e-4 (2.4e-3), s = 0.01 0.023 and 0.027 (5.8e-2), all warn. Two
earlier probes, of the solve alone (each row's error over its
Cauchy-Schwarz bound, then `a' Q^-1 a` by solves), read 1e-6 to 2e-5
at s = 0.03 and 0.01 and missed it: the solve along a load is
accurate (7.8e-7), the reader's dense inverse loses 1.7e-5 on the
diagonal, and an in-sample load near the year multiplies that by its
cancellation (7e-4 on one row; `dev/slopecenter-r1probe2.R`,
`-r1probe3.R`). Only the reader's own inverse carries the reader's
loss, so `joint_reader_check()` forms it. The quadratic in a year
(`r1quad.log`, seeds 7 to 9, repaired covariance): probe 6.4e-11 to
9.7e-11, quiet, fitted SEs 2.0e-5 to 3.8e-5 from the twin; a first
build that called an unfactored centered precision lossy warned on
seed 8 there.

Under `autoscale = FALSE` (`r1meas-*-F.log`), the fits at s <= 1 seed
12 and s <= 0.3 seed 11 stop 9.7 to 20 log-likelihood units short with
a warning (as on 0.84.0), so their SEs are those of another point. At
s = 3 and at s = 1 seed 11, built and nojoint give the same errors
(1.7e-6, 3.6e-5, 1.6e-2 fitted): there the loss is in the point and
the outer Hessian at the user's optimum, not in the joint precision.
The 1.6e-2 at s = 1 seed 11 is silent; it belongs with the
`autoscale = FALSE` LOW item (not built).

Under a prior on class `b` (`dev/slopecenter-r1prior.R`,
`r1prior.log`): no centered tape; `vcov()` quiet, `fitted()` warns
`frmtmb_joint_lossy` once per fit on all 8 fits (s 3 to 0.1).

Tests (new test "a year over a few months keeps its group effects'
SEs"): s = 0.1 and 0.03 (seed 12), in-sample fitted() SEs and ranef()
condSD against the twin as a ratio (< 1e-3), no warning; the
`autoscale = FALSE` case at s = 3; a prior fit warns at fitted() and
not at vcov(); with `joint_root_max = 10`, s = 0.03 warns and s = 3
does not. Seen failing (`dev/slopecenter-failfirst.R`): with
`centered_joint()` off, `fail=4` (fitted 0.607 and condSD 0.650 at
0.1; 1.497 and 1.000 at 0.03) plus the lossy warning
(`failfirst-nojoint2.log`); with the warning off too, the same 4
failures and silent (`failfirst-silent.log`). Before the last two
groups of assertions were added: `test-slope-center.R pass=83 fail=0
err=0 skip=0 warn=0` (`t-center-fix2.log`), `test-autoscale.R
pass=268`, `test-predfix.R pass=92`.

Readers for consolidation (not edited, per the brief):

- parity3's `re_cov_ctx()` reads `sdr$diag.cov.random` and the sparse
  `jointPrecision`. Where a centered tape exists both are now exact
  maps of the centered ones. If it inverts the precision or a block of
  it, it loses digits as `joint_cov_whole()` does above the limit; it
  should read `sdr$joint_root` when present and call
  `joint_lossy_warn(fit)` when `sdr$joint_lossy` is TRUE.
- cumse's `joint_cov_whole()`: above `joint_root_limit()` it inverts
  the mapped `Q` in the user's coordinates. Exact alternative:
  `V = K Qc^-1 K'` from `centered_joint(fit, H)$K` and `$Qc` (sparse
  solves in the centered coordinates, as `sdr_centered_joint()` does
  for `diag.cov.random`).
- `joint_cov_repair()` (where `cov_fixed_prop` is set) takes
  `Wrr = solve(Q_rr)` and `J = -Wrr Q_rf` in the user's coordinates.
  Exact: `Wrr = K_r Qc_rr^-1 K_r'`, `J = K_r Jc K_f^-1`. Until then
  the probe of that block flags it.

### R2 (MEDIUM): records

NEWS (route (b) bullet) and the backlog's MEDIUM item now say that
route (b) does not engage on the noisy fits: in the re-review's
sample the fits at the maximum that warn went from 6 to 4 of 56, none
of the 4 on route (b). Route (b) not extended.

Re-measured on the final build (tag `fix2f`; `rbcmp-fix2f.log`,
`grid-sum-fix2f.log`), unchanged from `rb1`: out of sample 13 of 220
warn at the maximum (19 on the route before route (b), 33 on 0.84.0),
4 short (2 silent, the designs the default does not engage); on the
grids 11 of 1200 ratio-engaged fits (36 on 0.84.0), none short. Route
(b) against the route before it: at least -3.97e-8 out of sample,
-2.99e-8 on the grids. Cost, default over `autoscale = FALSE` where it
engaged (medians, 90th percentiles): out of sample 1.00 / 1.80, grids
1.24 to 1.80 / 1.86 to 3.0 per grid (1.5 / 2.4 over all), measured
beside the OpenBLAS build on the same machine; `rb1` had 1.33 / 2.17.
The ulp draws (`ulp-fix2f.log`): every case at the maximum without a
warning and with its SE checks on 21 of 21, as `rb1`.

### R3 (LOW): logLik

`autoscale_route_b()` reports the pre-fit's objective at its optimum
as `opt$objective` (so `logLik()`); the user's objective there is kept
as `opt$prefit_point$user_objective`.

### R4 (LOW): optimizer

Route (b) runs only under `optimizer = "nlminb"` (`R/fit.R`). NEWS and
`?frmtmb_control` say so.

### R5 (LOW): memory

`opt$prefit_point` keeps `pc`, the estimates, the user's objective,
the noise and the gain (616 bytes in RDS); the centered tape is
rebuilt on demand (`centered_tape()`), and the copy the fit-time
checks cached is dropped at the end of the fit. `dev/slopecenter-r5size.R`
(`r5size.log`, before that drop): object.size 1.3 MB against 1.3 MB
under `autoscale = FALSE` (the re-review measured 2.3 MB); RDS 489 KB
against 363 KB fresh, of which the cached tape was 346 KB, and 525 KB
against 502 KB after fitted() and ranef(). The readers agree to 0
between the fit process and a readRDS() process
(`rrdown/compare.log`). After the drop (`r5size-fix2j.log`): RDS 365 KB
against 363 KB fresh; 525 KB against 507 KB after fitted() and
ranef(), which rebuild the tape (346 KB) and keep it in the cache
beside the other cached results.

### R6 (LOW): refit()

Intended: `refit()` and `frm_bootstrap()` start from the fit's
estimates and run no pre-fit, so they take the present route
(`rrdown/fit.log`: refit 1.2e-9 in log-likelihood from the fit, fixed
SEs 4.1e-5 apart, no warning). Documented in NEWS and
`?frmtmb_control`.

### R7 (LOW): the route-(b) test

`dev/slopecenter-r7k.R` (`r7k.log`): on `trt * year` seed 9 the
present route warns on roundings k = 2, 3, 5, 10, 16 and 19 of 0 to
20, route (b) on none. The test now uses k = 2; with route (b) off it
fails on the warning, the `prefit_point` assertion and the fitted SEs
(0.054) (`failfirst-norb.log`).

### The `?frmtmb_control` text

Added to `autoscale`: the joint covariance in the centered coordinates
and its warning, route (b) in one sentence (nlminb; no prior, bound,
REML, `profile` or quadrature; the pre-fit's log-likelihood, curvature
and gradient; the 10-times-noise rule), and refit()/frm_bootstrap().
`man/frmtmb_control.Rd` re-roxygenised (only that file written).

### R8: merge note

`se_sd_move()` stays where it is (after `se_sd_scale()`); smoothsd's
`se_sd_on_y_scale()` lands at the same point: keep both. smoothsd's
`smooth_sd_refit()` can replace a route-(b) `opt` and drop
`prefit_point`; `centered_tape()` then maps the fit's own estimates.

### The library restore of 2026-11-29

After the machine restart the user library had 219 of 411 package
folders empty. The reinstall of the lane's code then failed on the
missing dependencies, and R CMD INSTALL removed the lane's previous
frmtmb (`install-fix2e.log`). With the user library restored (218
CRAN binaries, the coordinator's message), the lane library was
reinstalled with `R_LIBS` set to the lane library, rellib-r23 and the
user library (`install-fix2f.log` to `-fix2j.log`; the last is the
final build).

### Tests, final build

`test-slope-center.R pass=88 fail=0 err=0 skip=0 warn=0`,
`test-autoscale.R pass=268`, `test-predfix.R pass=92`, each
`fail=0 err=0 skip=0 warn=0` (`t-*-fix2j.log`). The run before the
probe moved to the reader (`t-center-fix2f.log`) passed 89 with one
warning: the quadratic in a year, seed 8, where the centered
precision does not factor (the outer Hessian carries the repaired
direction) and a first build called that lossy, although its reader
is `joint_cov_repair()`'s inner block (probe 9.7e-11).

### OpenBLAS (final build)

`dev/slopecenter-obrun.sh fix2f` (`obrun-fix2f.log`): 0.3.26 and 0.3.32
with LAPACK routed, `test-slope-center.R pass=88`,
`test-autoscale.R pass=268`, `test-predfix.R pass=92`, every one
`fail=0 err=0 skip=0 warn=0`; the ulp draws 21 of 21 at the maximum
without a warning on every case, with the SE checks on 21 of 21 where
they apply. `dev/ciharden-out` deleted.

### Every suite, one file per process (final build)

`dev/release/run-par.sh slopecenter-suite`, 2 jobs, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane library;
`SLOPECENTER-SUITE ran 554 of 554`, the lane library on all 554
`lib:` lines:

```
frmtmb           354 files pass=29932 fail=1 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

No file warns: no `frmtmb_joint_lossy` reaches a test, prior fits
included. The one failure is `test-curve-gratia.R` ("the max-deviation
simulation is gratia's, on gratia's own inputs": 0.23 against a bound
of 0.01), and it fails the same way on rellib-r23 alone
(`t-gratia-before.log`): the user library's gratia is now 0.12.1
(packaged 2026-11-23, reinstalled in the restore), not the lane.

`test-drmtmb-agreement.R` with `FRMTMB_DRMTMB_FIT_TESTS=true`
(`t-drmtmb-fix2f.log`): `pass=131 fail=0 err=0 skip=0 warn=0`.

### Every suite, one session each (final build)

`dev/release/run-sessions.sh slopecenter-sessions 2`, same
environment, log `dev/release/slopecenter-sessions.log`:
`SLOPECENTER-SESSIONS ran 27 of 27`. Core: forward `pass=29932`,
reverse `30100`, preload `30206`, each `fail=1 err=0 warn=0`, the one
failure in each being `test-curve-gratia.R` as above. Every extension
session `fail=0 err=0 warn=0`, its counts equal to its one-file run.
218 LEAK lines, every one tagged `[with load of ...]` or
`[extension session state]`, as before.

### R CMD check --as-cran (final build)

`dev/slopecenter-check.sh` (core only), same environment as before;
log copied to `dev/slopecenter-log/check-fix2f.log`: tests OK (24 min;
`test-curve-gratia.R` does not fail there), `Status: 1
NOTE`, the expected V8 math-rendering note. The check tree is
deleted.

## Fix round 3 (second re-review `dev/reviews/2026-11-30-slopecenter-rereview2.md`: FIX)

Builds `install-fix3a.log` to `-fix3d.log`; `fix3d` is the final one.
Logs tagged `fix3a` to `fix3d` (the reviewer's scripts) and `r3` (the
grids and the out-of-sample run).

### F1 (HIGH): marginaleffects predictions() on a centered fit

`cov_held_as_factor()` (`R/interop.R`) refused any factor. The factors
this lane keeps (the dense joint root, `sdr_centered_joint()`; the outer
root, `prefit_cov()`) now carry attribute `centered` and a measured
`lossy` (`centered_root_lossy()`: `a' V a` from the whole matrix against
the factor on the fit's own in-sample rows, above `joint_probe_tol`).
A centered factor is refused only where it is lossy, or where
marginaleffects' numerical Jacobian cannot carry the product to four
digits (`centered_mfx_refused()`, below). A factor of
`se_reparam_cov()` is refused as before. The warning no longer blames
the fixed design alone. `prefit_cov()`'s `lossy` was the condition of
the natural Hessian; it is the measured one now, which `insight`
(`cov_products_lossy()`) reads too.

`dev/reviews/slopecenter-rr2-mfx3.R` (`rr2-mfx3-fix3d.log`):
predictions() SE against the twin, no NaN, no warning:

```
x = 40 + 10 z    ratio 4    4.4e-7, 4.6e-6     (0.84.0 7.1e-7, 5.0e-6)
x = 2000 + 300 z ratio 7    8.3e-7, 4.4e-6
x = 2000 + 30 z  ratio 70   5.1e-7, 4.6e-6
x = 2000 + 3 z   ratio 697  6.0e-6, 6.0e-6     (0.84.0 9.6e-5, 7.9e-5)
```

emmeans (`dev/slopecenter-r3mfx.R`, `r3mfx-fix3c.log`; the marginal
mean at x's mean, SE against the twin's): within 1.2e-6 at every
design, s from 300 to 0.01; it reads the factor
(`coef_vcov_root()`).

### F2 (HIGH): the cluster vcov's joint block

`interop_joint_from_outer()` now calls `interop_joint_centered()` where
the fit has a centered map (`sdr$joint_center`): `Vf` carried into the
centered coordinates, the joint covariance formed there from the
centered precision and mapped back with the sparse `K`. The reviewer's
`interop` column (`a' V a` on in-sample loads, Vf = cov.fixed;
`rr2-readers-fix3d.out`): 2.1e-5 and 2.5e-5 at s = 0.01, 2.7e-6 and
3.1e-6 at 0.03 (was 1.3 and 1.5, 5.9e-3 and 8.6e-3).

The public path `predictions(vcov = ~ g)` stayed wrong at small spreads
with V exact: marginaleffects multiplies V by a Jacobian it takes by
finite differences, and on these rows the cancellation
`kappa = max |a| |V| |a|' / a' V a` multiplies that Jacobian's error.
Measured (`r3mfx-fix3b.log`, V exact), the SE error was about
3e-9 sqrt(kappa):

```
s      kappa      vcov = TRUE    vcov = ~ g
3      4.2e6-5e6  6.0e-6         5.8e-6
1      3.8e7-4.5e7 1.3e-5, 2.0e-5 the same
0.3    4.2e8-5e8  4.8e-5, 6.6e-5 4.9e-5, 6.6e-5
0.1    3.8e9-4.5e9 1.8e-4        3.5e-4, 7.5e-4
0.03   4.2e10-5e10 8.0e-4, 7.1e-4 7.2e-3, 5.1e-3
0.01   3.8e11-4.5e11 lossy       2.1, 1.4
```

`centered_mfx_refused()` (kappa above `centered_cancellation_max`, 1e9,
or not measured) now makes `get_vcov()` return NaN with the
`frmtmb_cov_products` warning, for `vcov = TRUE` (through
`cov_held_as_factor()`) and for a user's vcov such as `~ g`
(`interop_user_vcov()`'s branch). After (`r3mfx-fix3c.log`): s >= 0.3
within 6.6e-5 with no warning; s <= 0.1 NaN with the warning, both
vcovs.

### F3 (MEDIUM): the outer Hessian off route (b)

`fit_outer_hessian()` takes the centered tape's Hessian
(`prefit_outer_hessian()`) wherever a block of `outer_re_basis()` and a
centered tape exist, not only on route (b): at the fit's estimates
mapped. Off route (b) it is used only where it is positive definite and
its normalized smallest eigenvalue is above `se_reparam_floor` of the
largest. On the quadratic in a year the centered tape does not center
the fixed design (normalized condition 7e-7 and 1e-6 at seeds 7 and 8,
indefinite at 9) and a fit short of the maximum is indefinite
(`autoscale = FALSE` at s <= 1 seed 12); those keep the user tape's
route along U (`dev/slopecenter-r3quad.R`). `prefit_cov()` (tier 1,
factor) and `outer_re_hessian()` read the centered Hessian (flag
`centered`) on any such fit.

`dev/reviews/slopecenter-rr2-more.R` part (c), route (b) off in the
session (`rr2-more-fix3c.log`): cov.fixed SEs against the twin's
Richardson Hessian at s = 1 within 3.3e-7 (were 6.9e-3 and 2.1e-2),
fitted SEs 3.2e-7 and 7.3e-8 (were 4.9e-3, 4.6e-3). At s = 0.3 the
fits are 1.6e-7 and 2.6e-7 above the twin in log-likelihood, at other
points (route (b)'s gate found the polish worth more than 10 times the
noise), and the theta SEs differ by 1.2e-5 and 4e-6, fitted SEs by
2.2e-5 and 7.7e-6. Every one of those fits takes the centered Hessian
(`dev/slopecenter-r3norb.R`, `r3norb.log`), which is the twin's model
at the fit's point; the difference is the point, not the curvature.
The test now fits `autoscale = FALSE` at s = 1 (fitted SE within 1e-3;
1.6e-2 with the user tape's Hessian, `failfirst-usertape.log`).

### F4 (MEDIUM): the probe

`joint_probe()` now reads the fit's own in-sample rows
(`joint_probe_rows()`: each linear predictor's design row as
`lp_delta_A()` builds it for fitted(), at most 1000 rows per
predictor), with the synthetic loads only where a predictor is
nonlinear. `rr2-readers-fix3d.out`, `root10` rows (above the dense
limit), probe (relative error of a variance) beside the fitted() SE
error and their ratio in variance terms (probe / (2 x SE error)):

```
s      probe              fitted SE error    ratio      warns
1      7.8e-8, 1.5e-7     3.9e-8, 7.4e-8     1.0, 1.0   no
0.3    2.4e-6, 3.4e-6     1.2e-6, 1.7e-6     1.0, 1.0   no
0.1    6.9e-5, 1.1e-4     3.4e-5, 5.4e-5     1.0, 1.0   yes
0.03   4.5e-3, 2.8e-3     2.3e-3, 1.4e-3     1.0, 1.0   yes
0.01   7.8e-2, 7.6e-2     4.0e-2, 3.9e-2     1.0, 1.0   yes
```

The probe reads what fitted() loses; `joint_probe_tol` (1e-5 of a
variance) holds the 5e-6 SE of its roxygen.

### F5 (MEDIUM): priors

`centered_tape0()` no longer refuses a prior on the outer parameters.
The tape carries no prior; its Hessian gets the prior's in the centered
coordinates (`centered_prior_hessian()`, central differences of
`neg_log_prior_fn()` through the map, step 1e-4), so `J Hq^-1 J'` is
the covariance under the prior, and the joint precision's inner block,
which a prior on outer parameters does not reach, is the tape's. A
prior on an integrated component still has no tape. `rr2-more-fix3c.log`
part (b) (`normal(0, 100)`, ratios 7, 70, 697): fitted SEs within
4.4e-6 of the twin under the same prior, no warning (warned on all six
before). In the test, `normal(0, 1000)` at s = 1: within 1e-3 and quiet
(5.2e-3 and the warning without the prior's Hessian,
`failfirst-noprior.log`). The lossy warning stays for REML, a bound,
`profile` and quadrature (the test now uses REML).

### F6 (LOW): the repaired covariance

The Jacobian of the exact map (`centered_tape0()`) was central
differences at 1e-6: rounding 1e-10 of each raw coefficient, carried
into the joint precision's coupling block through `K` and `K^-1`. It is
now extrapolated from steps 1e-3 and 5e-4. `rr2-more-fix3c.log` part
(d), the quadratic in a year: fitted SEs 2.9e-6, 6.1e-6 and 3.6e-6 off
the twin (were 2.0e-5, 3.3e-5, 3.8e-5; round 1 2.9e-6, 5.1e-6, 3.5e-6),
condSD within 3.6e-6, no warning.

### F7: readers, and the consolidation note

In this worktree every reader of the centered joint reads through
`sdr_joint_of()`: `joint_precision()` (and so `get_joint_cov()`,
`joint_cov_whole()`, `joint_cov_repair()`, predict()'s drawer),
`ranef(condVar = TRUE)`, `smooth_edf()`, `jcs_joint_cov()`,
`cov_held_as_factor()`, `interop_joint_centered()`.
`interop_joint_from_outer()` is fixed (F2), `cov_held_as_factor()`
(F1). `jcs_joint_cov()` now reads the expanded sdreport, so it returns
NULL where a factor exists (with F3 every centered fit with a sound
Hessian has `cov_fixed_root`).

For parity3, at consolidation:

- `re_cov_ctx()` must read the sdreport through `sdr_joint_of(fit)`,
  not `sdr_of(fit)`: `jointPrecision`, `joint_root`, `diag.cov.random`
  and `joint_center` are filled at the first such call
  (`joint_pending`), and before it they are the user tape's.
- Its "sparse" route above `joint_root_limit()` (a Cholesky of `Q` in
  the user's coordinates for coef()'s mode covariances) is not probed.
  It should either take `sdr$joint_center` and form each mode block as
  `K_l Qc^-1 K_l'` by sparse solves of `Qc` (as `sdr_centered_joint()`
  forms `diag.cov.random` above the limit), or measure itself as
  `joint_reader_check()` does: the reader's own block from its own
  factor of `Q`, against the same block through `Qc` and `K`, on that
  block's loads, and call `joint_lossy_warn()` above
  `joint_probe_tol`.

### F8 (LOW): cost

`dev/slopecenter-prof.R` (Rprof over 30 engaged fits, frm() only, as
the grids time it): on the fix-round-2 build `centered_tape0()` took
0.24 s of 3.1 s (8 percent), all of it a second taping of the model the
pre-fit had already taped (`prof-fix2j.log`). The centered joint
precision did not run inside frm() (no sdreport there); it ran inside
every sdreport, `summary()` included. Now:

- During the fit the pre-fit's own tape serves as the centered tape
  (`fit$cache$prefit_obj`, where the plans agree and the fit has no
  prior); it and the centered tape are dropped at the fit's end.
- The centered joint precision is taken at its first reader
  (`sdr_joint_of()`); `summary()` and `vcov()` do not pay for it.

`prof-fix3d.log`: `centered_tape0()` 0.08 s of 2.8 s.

The grids, re-run with no other R process of mine (tag `r3`,
`dev/slopecenter-cost3.R`): the default's time over `autoscale = FALSE`
where it engaged, 1520 fits, median 1.20 and 90th percentile 2.00
(fix2f 1.50 / 2.40, rb1 1.33 / 2.17; fix3, round 1 before route (b),
1.18 / 1.83 on the three grids whose file survives, see below). The
median default fit takes 0.10 s and the median `autoscale = FALSE` fit
0.08 s (fix2f 0.11 and 0.07): `autoscale = FALSE` fits on a centered
block now tape the centered model for their outer Hessian (F3). The
grids' timer is 0.01 s.

`calib-gau-fix3.tsv`, the round-1 "present route" file of that grid,
was overwritten by a run started under the tag `fix3` by mistake and
then deleted; `dev/slopecenter-rbcmp.R` takes fix2f for it where the
file is missing (second argument).

### Out of sample and the grids

`dev/slopecenter-rbcmp.R r3 fix3` (`rbcmp-r3.log`; "present" is round
1's file, fix2f's for calib-gau): the same counts as fix2f. Out of
sample 13 of 220 warn at the maximum (19 in round 1, 33 on 0.84.0),
4 short (2 silent, the designs the default does not engage). On the
grids 3, 0, 9 and 0 of 480 warn at the maximum, none short. Against
round 1 the log-likelihood is at least -3.97e-8 out of sample and
-1.46e-8 on the grids, and on calib-gau equal to fix2f's. Time, the
default over `autoscale = FALSE` where it engaged (median / 90th):
out of sample 0.84 / 2.01 (fix2f 1.00 / 1.80); per grid 1.00 / 1.83,
1.10 / 2.00, 1.30 / 2.00, 1.38 / 2.25.

### The ulp draws and OpenBLAS

`ulp-r3.log`: every one of the 13 cases at the maximum without a
warning on 21 of 21, with the SE checks on 21 of 21 where they apply,
as fix2f. `dev/slopecenter-obrun.sh r3` (`obrun-r3.log`): 0.3.26 and
0.3.32 with LAPACK routed, `test-slope-center.R pass=104`,
`test-autoscale.R pass=268`, `test-predfix.R pass=92`, every one
`fail=0 err=0 skip=0 warn=0`; the ulp draws 21 of 21 on every case.
`dev/ciharden-out` does not exist.

### The three test files

`test-slope-center.R pass=104`, `test-autoscale.R pass=268`,
`test-predfix.R pass=92`, each `fail=0 err=0 skip=0 warn=0`. The
fail-first arms (`dev/slopecenter-failfirst.R`, each one change undone
in a copy of the build): `anyfactor` (refuse every factor, as the
fix-round-2 build does) 6 failures, marginaleffects NaN with the
warning; `usercoord` (the joint block in user coordinates) 2, the NaN
expectation at s = 0.03; `usertape` (the user tape's outer Hessian) 2,
the `autoscale = FALSE` fitted SE 0.016 off and the prior's 0.0052;
`noprior` (no prior Hessian) 2, the lossy warning and 0.0052.

### Every suite, one file per process

`dev/release/run-par.sh slopecenter-suite`, 2 jobs, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane library
(`dev/slopecenter-run3b.sh`); `SLOPECENTER-SUITE ran 554 of 554`, the
lane library on all 554 `lib:` lines:

```
frmtmb           354 files pass=29948 fail=1 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

Core is fix2f's 29932 and the 16 new expectations of
`test-slope-center.R`; every extension's counts equal fix2f's. No file
warns: no `frmtmb_joint_lossy` and no `frmtmb_cov_products` reaches a
test (`test-interop.R`, `test-marginaleffects-args.R` and
`test-marginaleffects-re.R` clean). The one failure is
`test-curve-gratia.R` (0.23 against 0.01), gratia 0.12.1 from the
library restore, as in fix round 2.

`test-drmtmb-agreement.R` with `FRMTMB_DRMTMB_FIT_TESTS=true`
(`t-drmtmb-r3.log`): `pass=131 fail=0 err=0 skip=0 warn=0`.

### Every suite, one session each

`dev/release/run-sessions.sh slopecenter-sessions 2`, same
environment, log `dev/release/slopecenter-sessions.log`:
`SLOPECENTER-SESSIONS ran 27 of 27`. Core: forward `pass=29948`,
reverse `30116`, preload `30222`, each `fail=1 err=0 warn=0`, each
16 above fix2f's, the one failure in each being `test-curve-gratia.R`
as above. Every extension session `fail=0 err=0 warn=0`, its counts
equal to its one-file run. 218 LEAK lines, every one tagged
`[with load of ...]` or `[extension session state]`, as before.

`dev/slopecenter-grid-sum.R before r3` (`grid-sum-r3.log`): of the
ratio rule's engaged fits 11 of 1200 warn at the maximum (fix2f 11, 36
on 0.84.0), none of the 1920 short (largest shortfall 5.9e-5), time
median 1.20, 90th percentile 2.00 over 1520 engaged fits.

### R CMD check --as-cran

`dev/slopecenter-check.sh` (core only), log copied to
`dev/slopecenter-log/check-r3.log`: tests OK (29 min), `Status: 1
NOTE`, the expected V8 math-rendering note. The check tree is deleted.
A first run, started from `dev/slopecenter-run3b.sh`, took that
script's `NOT_CRAN` and `FRMTMB_BRMS_FIT_TESTS` and compiled every
brms model with no Stan cache; it was stopped after 2.4 hours in the
tests and its temporary directory deleted. `dev/slopecenter-check.sh`
now unsets the test switches, so the check runs in the environment of
the earlier rounds.

### New and changed dev files

`dev/slopecenter-{prof,r3quad,r3mfx,r3norb,cost3}.R`,
`dev/slopecenter-{rr2run,ff3,run3a,run3b}.sh`; `dev/slopecenter-r1meas.R`
(root-limit argument, probe column), `dev/slopecenter-failfirst.R`
(arms `anyfactor`, `usercoord`, `usertape`, `noprior`),
`dev/slopecenter-rbcmp.R` (fix2f fallback), `dev/slopecenter-check.sh`
(unsets the test switches).

## Fix round 4 (third re-review `dev/reviews/2026-11-30-slopecenter-rereview3.md`: FIX, narrow)

Builds `install-fix4a.log` to `-fix4d.log` and `install-r4.log`, the
final one (`fix4d` plus a line wrap and the help page). Logs tagged
`fix4a` to `fix4d` and `r4`.

### G1 (MEDIUM): marginaleffects in coordinates without the cancellation

The reviewer's preferred fix, the centered coefficients with the
centered covariance, does not hold alone. marginaleffects steps each
coefficient by `sqrt(eps)` of its value, and the prediction it
differences is formed in the user's coordinates, where it carries the
year's rounding (`eps c |beta_1|`). So in the centered coordinates the
step's effect, `(x - c) h`, is the same small share of that rounding as
before. The prototype (`dev/slopecenter-g1proto.R`, `g1proto-a.log`,
the methods replaced in the session) measured three arms against the
twin, in-sample `predictions()`:

```
arm                        s = 0.3            0.1               0.03              0.01
user's coordinates         4.8e-5, 6.6e-5     1.8e-4, 1.7e-4    8.0e-4, 7.1e-4    NaN (refused)
centered, u = K^-1 v       1.0e-4, 1.2e-3     2.5e-4, 4.4e-3    1.0e-3, 8.4e-3    4.0e-3, 4.3e-2
centered and scaled        1.2e-7, 5.3e-7     1.5e-7, 4.0e-7    3.9e-7, 7.1e-7    2.0e-6, 1.8e-6
```

The third arm is what the build does (`interop_centered()`,
`R/interop.R`): `u = a0 + D^-1 M^-1 (v - v_hat)`, with `M` the rows of
the exact map `K` for the vector `get_coef()` gives (coefficients and
the group effects it carries), `D` the standard errors of the centered
coordinates, and `a0 = 2048`. At the estimates every `u` is 2048, so
marginaleffects' step is 3e-5 of each standard error. `get_vcov()`
returns the correlation matrix of the centered coordinates, solved
from the centered precision `Qc` itself (`(Qc^-1)[pos, pos]`, sparse
solves), and `set_coef()` maps back. The coordinates are named
`centered.<name>`, so that a matrix the user hands as `vcov =` is told
apart: one over `get_vcov(fit)`'s rows is read as given; one over the
model's coordinates is carried in (`M^-1 V M^-T / D D'`, which keeps a
variance to 1e-16 (c / s)^2). `hypotheses()` on the fit's own
coefficients keeps the model's coordinates.

The coordinates are kept only where the map does not mix a row of the
vector with one outside it, where `M M^-1 = I` to 1e-8, where no
`mo()` term changes the vector's rows, where the coefficients'
variances from `Qc` agree with `vcov()` within 1e-6, and where the
in-sample loads cancel in them by at most `interop_center_kappa_max`
(1e3; measured 2.6 to 4 on every fit below). Elsewhere the model's
coordinates and the cancellation gate stand, and `get_vcov()` now
warns at every call that returns `NaN` (`interop_nan_warning()`, every
call for the marginaleffects keys; once per fit was the reviewer's
silent second call).

Two more defects showed in the measurement:

- `vcov = ~ g` was off in every arm alike (6.6e-3 at s = 0.03, 1.1 at
  0.01): the cluster scores came from the user's tape, whose gradient
  carries the lost digits. `cluster_scores_at()` (`R/sandwich.R`) now
  takes them on the centered tape and maps them, `S = S_c J^-1`. This
  reaches `vcov_cluster()` too.
- On one fit (s = 0.01, seed 12) `Qc`'s outer block disagreed with
  `vcov()` by 2.5e-6: the centered tape was handed `J' H J`, which
  takes back the map's cancellation (`dev/slopecenter-g1dbg.R`).
  `autoscale_sdreport()` now hands the centered Hessian `Hq` itself
  (`joint_pending$Hq`) where `H` was mapped from it.

A test of the coefficients themselves was also refused by the gate
(NaN at s <= 0.1 for `hypotheses(fit, "b2 = 0")`). A centered factor's
whole matrix carries each entry to its digits, and such a test reads
the entries its combination names, so `cov_held_as_factor(cancel =
FALSE)` no longer refuses a centered factor there.

`dev/slopecenter-g1meas.R` (`g1meas-fix4d.log`): six designs (the
reviewer's base, response times 1000 plus 5000, 100 groups, a poisson,
REML, an age at 40), s from 3 to 0.01 (an age's 30 to 0.1), seeds 11
and 12, 60 fits; the SE against the twin's, largest over the 58 fits
in the centered coordinates:

```
kind                                   largest error   NaN   warnings
in-sample predictions()                8.3e-6          0     0
datagrid predictions() (3 rows)        5.3e-6          0     0
avg_predictions(), twice               2.8e-6          0     0
avg_comparisons(x = "sd")              1.4e-6          0     0
datagrid predictions(vcov = ~ g)       1.4e-5          0     0
hypotheses(fit, "b2 = 0")              1.2e-6          0     0
```

The two fits in the model's coordinates are the age at 40 +- 30 (ratio
1.3, not engaged): within 5.4e-6, quiet. The reviewer's
`slopecenter-rr3-mfx.R` (`rr3-mfx-fix4d.log`): all 54 rows finite and
quiet; in-sample within 8.1e-6, datagrid 3.0e-7, averages 2.8e-6
(their gate-off column: 4.8e-4, 1.7e-4 and 4.1e-6, and NaN on 100
groups at s = 0.03).

### G2 (MEDIUM): REML, `profile`, bounds

`centered_tape0()` no longer refuses REML, `profile` or a box: the
centered tape integrates or profiles the centered beta, the same model
(the REML criterion up to the constant `log |det A|` of beta's linear
map), and a box bounds the optimizer, not the objective. Under REML the
tape returns `A` (beta's map), and `centered_joint()` maps the inner
beta's rows by it. `sdr_centered_joint()` drops the user tape's
whitened precision and factor (`joint_precision_white`, sdr_unwhiten()'s
`joint_root`), which hold the slope's units. The pre-fit's tape is not
reused where the pre-fit whitened beta (`R/fit.R`).

That alone left a silent loss: `rr3-acc-C-fix4b.log`, at a ratio of
7e4 (s = 0.03) the fitted() SEs were 3.4e-4 and 2.3e-4 off with no
warning, at a point where the centered gradient was 1e-2
(`dev/slopecenter-g2dbg.R`): the user tape's REML fit stops in its
noise. Route (b) now runs under REML and `profile` too (`R/fit.R`); under
REML it reports the user's objective at the point
(`autoscale_route_b()`), since the pre-fit's criterion differs by the
constant.

The readers that read the joint precision directly now read it through
`joint_precision()` (and so `sdr_joint_of()`, the lossy warning and the
reader check): `vcov()` under REML (`R/methods-fit.R`),
`hypothesis()` (`R/confint.R`), the draw space (`R/brms-shapes.R`),
`joint_cov_whole()` (`R/se-reparam.R`), and `coef_vcov_root()`
(`R/interop.R`, under REML through `sdr_joint_of()`, warning where the
joint is lossy).

The reviewer's part C (`rr3-acc-C-fix4d.log`), REML at ratios 7 to 7e4:

```
ratio     vcov(x) SE          hypothesis SE       fitted() SE          warnings
7         6.5e-15, 4.9e-16    1.4e-12, 1.1e-12    4.0e-13, 5.4e-14     none
70        4.3e-15, 1.6e-16    1.3e-12, 1.1e-12    5.7e-13, 3.8e-14     none
700       8.6e-16, 1.8e-15    1.1e-12, 1.2e-12    2.9e-13, 8.5e-14     none
6900      3.9e-15, 1.6e-16    8.0e-13, 8.2e-13    1.7e-12, 7.4e-13     none
69000     1.5e-15, 2.8e-15    9.5e-13, 7.0e-13    8.7e-12, 8.4e-12     none
```

(fix round 3: fitted() 1.8e-10 to 3.0, every fit warned; at 69000 the
fit warned twice.) The warning stays, unmeasured, where no centered
tape exists: importance sampling and a prior on an integrated
coefficient (the test now uses REML with a `b` prior). Quadrature takes
one coefficient per level, so its fits have no centered block. The
reviewer's parts A and B (`rr3-acc-A-fix4d.log`, `-B-fix4d.log`)
read as theirs.

### G3 (MEDIUM): cost

`dev/slopecenter-prof4.R` (Rprof of the first fitted() at 6000 rows,
400 groups; `prof4-fix4c.log`): 3.7 of 6.8 s in `lb_rowvar()`'s dense
products, `A V_root` and, on a fit with a factor, `A V_rest` with
`V_rest` a matrix of zeros, so the cost doubled where a factor exists.
Every row loads its own group's effects alone. `lb_rowvar()`
(`R/predict.R`) now takes the products sparse and skips a zero
`V_rest`. The probes: the root's loss (`root_lossy()`) is measured at
the first reader that is handed the whole matrix, not when the root
is made; the probe rows are built once per fit (`joint_probe_rows_of()`);
the cancellation runs only where get_vcov() keeps the model's
coordinates; the reader check is once per fit as before.

The reviewer's `slopecenter-rr3-cost.R`, run alone, before (rellib-r23)
and after (`rr3-cost-{before,after}-fix4d.log`), median of 3:

```
design          autoscale   0.84.0 frm / summary / fitted / total   lane
age n = 300     default     0.08 / 0.01 / 0.00 / 0.09               0.11 / 0.00 / 0.03 / 0.14
                FALSE       0.07 / 0.00 / 0.02 / 0.09               0.07 / 0.01 / 0.02 / 0.10
age n = 6000    default     0.65 / 0.06 / 3.42 / 4.13               0.76 / 0.06 / 0.64 / 1.46
                FALSE       0.44 / 0.08 / 3.30 / 3.82               0.59 / 0.07 / 0.58 / 1.24
year n = 300    default     0.17 / 0.02 / 0.01 / 0.20               0.13 / 0.01 / 0.03 / 0.17
                FALSE       0.12 / 0.02 / 0.02 / 0.16               0.34 / 0.05 / 0.01 / 0.40
year n = 6000   default     1.25 / 0.08 / 3.07 / 4.40               0.86 / 0.08 / 0.58 / 1.52
                FALSE       0.77 / 0.08 / 2.89 / 3.74               0.84 / 0.08 / 0.57 / 1.49
```

`autoscale = FALSE` on a centered block keeps its centered tape (its
SEs, F3: the `usertape` arm fails without it); its cost is 0.22 s of
taping at 300 rows (0.12 to 0.34 s) and 0.07 s at 6000. NEWS states it.

### G4 (LOW)

The backlog's MEDIUM item now records that priors keep the present
route's stops (tight sd priors at s <= 3, `b` priors at s <= 0.3,
"false convergence (8)", every one warned), because route (b) cannot
run under a prior.

### G5

No action.

### Tests and fail-first arms

`test-slope-center.R pass=132` (the REML part now asserts the SEs
against the REML twin at s = 1 and 0.03, quiet, and the warning under a
`b` prior on REML; the marginaleffects test runs an age at 40 + 10 z
and a year at s = 3, 0.3, 0.03 and 0.01 with `TRUE`, `~ g`, an average
and a test of the slope, all
within 1e-4 and quiet), `test-autoscale.R pass=268`,
`test-predfix.R pass=92`, `test-se-reparam.R pass=81` (a second NaN
call now warns), each `fail=0 err=0 skip=0 warn=0`. Under OpenBLAS
0.3.26 and 0.3.32 with LAPACK routed (`obrun-r4.log`): the three files
the same, the ulp draws 21 of 21 on every case. `ulp-r4.log`: the 13
cases at the maximum with no warning on 21 of 21, the SE checks 21 of
21 where they apply. `dev/ciharden-out` deleted.

`dev/slopecenter-failfirst.R`, the last tests with one change undone:
`built` 0 failures; `nocenter` (the model's coordinates and the gate)
12, NaN with the warning at s = 0.03 and 0.01; `userscores` (the user
tape's cluster scores) 2, `~ g` 6.9e-3 and 2.14 off; `hypgate` (the
gate on a test of the coefficients) 2, NaN; `noreml` (no centered tape
and no route (b) under REML) 5: the lossy warning on `vcov()`, the fit
warning "false convergence (8)", and at s = 0.03 relative errors of 67
in the fitted() SEs and 5.7 in the slope's SE.

### Every suite, one file per process

`dev/release/run-par.sh slopecenter-suite`, 2 jobs, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane library
(`dev/slopecenter-run4b.sh`); `SLOPECENTER-SUITE ran 554 of 554`, the
lane library on all 554 `lib:` lines:

```
frmtmb           354 files pass=29978 fail=1 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        33 files pass=1861 fail=0 err=0 skip=3 warn=0
frmtmb.latent     13 files pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     92 files pass=4651 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=575 fail=0 err=0 skip=0 warn=0
```

Core is fix round 3's 29948 and the 30 new expectations; every
extension's counts equal fix round 3's. No file warns
(`test-interop.R`, `test-marginaleffects-args.R`,
`test-marginaleffects-re.R`, `test-sandwich.R` clean). The one failure
is `test-curve-gratia.R` (gratia 0.12.1 from the library restore), as
before. `test-drmtmb-agreement.R` with `FRMTMB_DRMTMB_FIT_TESTS=true`
(`t-drmtmb-r4.log`): `pass=131 fail=0`. The sessions were not rerun
(not asked this round).

### R CMD check --as-cran

`dev/slopecenter-check.sh` (core only), log copied to
`dev/slopecenter-log/check-r4.log`: tests OK (26 min), `Status: 1
NOTE`, the expected V8 math-rendering note. The check tree is deleted.

### Files

`R/interop.R` (interop_centered(), get_coef(), set_coef(), get_vcov(),
cov_held_as_factor(), interop_nan_warning(), coef_vcov_root(), the
help page), `R/sandwich.R` (cluster_scores_at(), cluster_scores_on()),
`R/autoscale.R` (centered_tape0(), centered_joint(), sdr_joint_of(),
sdr_centered_joint(), autoscale_route_b(), autoscale_sdreport(),
prefit_cov(), root_lossy(), joint_probe_rows_of(), joint_lossy_warn()),
`R/predict.R` (lb_rowvar()), `R/fit.R` (route (b) under REML and
`profile`; the pre-fit tape), `R/se-reparam.R`, `R/methods-fit.R`,
`R/confint.R`, `R/brms-shapes.R`, `man/frmtmb-marginaleffects.Rd`,
`tests/testthat/test-slope-center.R`, `tests/testthat/test-se-reparam.R`,
`NEWS.md`, `dev/test-backlog.md`. New dev scripts:
`dev/slopecenter-{g1proto,g1meas,g1dbg,g2scope,g2reml,g2dbg,prof4,roxy}.R`,
`dev/slopecenter-{install,run4a,run4b}.sh`; `dev/slopecenter-failfirst.R`
gained four arms, `dev/slopecenter-check.sh` unsets the test switches.
