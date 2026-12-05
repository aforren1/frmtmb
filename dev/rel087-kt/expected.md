# Key-table reruns for frmtmb 0.87.0: what each item should show

This page is a reference for the person who reads the queue logs. It gives,
per item of `dev/rel087-kt/run-queue.sh`, the copy and how it runs, the lines
to read, the numbers that the lane's last record states with the record line
that holds them, the approximate runtime, and the build the number came from.

Sources: the eight digests `dev/rel087-log/digest-<lane>.md` (section 6), checked
against the lane records in the release tree: `dev/<lane>-findings.md` and
`dev/reviews/2026-12-03-<lane>*.md` (each equal to the lane tree's file). A
citation `X:57` is a line of the record named at the top of the lane's section;
a log citation is a line of the lane's own log in
`C:/Users/adf44/source/r/frmtmb-wt-<lane>/dev/...` (gitignored; read only).

## Builds

- Every "after", "lane", "new" and "current" arm reads
  `.libPaths(c(rellib-r26, uplib-r87, user library))`: frmtmb 0.87.0, the merge
  of the eight lanes.
- Every "base", "before" and "old" arm reads
  `.libPaths(c(rellib-r25, uplib-r87, user library))`: frmtmb 0.86.0.
- brms is 2.24.0 from `uplib-r87` in both. The user library (brms 2.23.0) is
  last, so it supplies only the packages the other two do not hold.
- **[lane build]** marks a number measured on the lane's own library
  (`wt-<lane>-lib`, frmtmb 0.86.0 plus one lane). On rellib-r26 the other seven
  lanes are present too, so such a number can move by the merge. A "before"
  or "base" number is from rellib-r25, the same build as here, and should
  reproduce exactly (timings excepted).

Every script that loads frmtmb prints a header with frmtmb's version and path
and brms's version and path: the added line `KT header frmtmb <version>
<path> brms <version> <path>`, or the script's own line where it already
printed all four (cox `probe-basis`, `probe-loglik`, `rv-basis`; ordinal
`probe`, `softmax`; ppout `parity`, `epred-trunc`; every trunc script, through
`trunc-trunc-common.R`'s `ARM ...` line). Check: frmtmb 0.87.0 at
`.../rellib-r26/frmtmb` (0.86.0 at `.../rellib-r25/frmtmb` on base arms) and
brms 2.24.0 at `.../uplib-r87/brms`. Items that load no package and print no
header: `trunc-compare`, `gpby-mgsum`, `gpby-cost3sum`.

## Run it

```sh
bash dev/rel087-kt/run-queue.sh > dev/rel087-kt/out/driver.txt 2>&1
```

One R process at a time; each item's stdout and stderr go to
`dev/rel087-kt/out/<item>.txt`, and `dev/rel087-kt/out/queue.txt` gets one
line `ITEM <item> exit <code> <end time> <seconds>s` per item and the last
line `KT END <date>`. Files the scripts write: `out/trunc/sweep-*.rds|.txt`,
`out/ordinal/probe-after.tsv`, `out/misc/<item>.txt` (misc's results; misc
sinks them there). To run a subset, give item names or quoted patterns, for
example `bash dev/rel087-kt/run-queue.sh 'trunc-*' 'gpby-sanity-*'`;
`KT_OPT=0` skips the optional items. A summary item needs the items it reads
(named per item).

## Order and time

Runtimes are for one process, from the lane logs where they hold times; most
cheap items have no recorded time and are estimated from log mtimes.

| part | items | about |
|---|---|---|
| required, cheap: merge-step probes (compois-truncrule-d, compois-rvd-after) | 2 | 2 min |
| required, cheap: ppout parity; ordinal cauchit value and cost | 10 | 9 min |
| required, cheap: misc weight SEs and refcat = NA | 6 | 9 min |
| required, cheap: compois probe C and cost rows | 3 | 4 min |
| required, cheap: trunc tail tables and #1956 rows | 8 | 10 min |
| required, cheap: ordbeta censored mixture and exact-proof cases | 3 | 10 min |
| required, cheap: cox knot and refit cases | 12 | 16 min |
| required, cheap: gpby H1 and M1 rows | 2 | 2 min |
| optional (all lanes) | 27 | 41 min |
| required, long: gpby 660-row grid (4 parts) and summary | 5 | 87 min |

Total: 78 items, about 3 h 10 min, plus about 5 min of process start-up.
The grid is last because it is the longest; the optional items run before it
so that every cheap result is in before the 87 minutes start. If time is
short, run with `KT_OPT=0` (about 2 h 30 min).

## Not ported

- The brms 2.23.0 arms of every lane (`brms223`, `b223`, ppout's `223`): they
  need brms 2.23.0 ahead of uplib-r87, which the required library order
  forbids.
- misc's mice 3.19.0 arm (`grid2 319`): mice 3.19.0 is only in the user
  library, behind uplib-r87's 3.20.0.
- The suites, sessions, OpenBLAS runs and R CMD checks of every lane (not key
  tables), and the drivers that ran items two at a time: the queue calls
  their Rscript lines one at a time.
- Per lane, the rest are named at the end of the lane's section.

## compois

Record citations are lines of the release tree's copies (each equal to
the lane tree's file). A log citation such as `fix1/trunc-d.txt:17` is a
line of the lane's log in
`C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-out/fix1/`
(read only; gitignored, not in the release tree).

Builds. "after" numbers are from `wt-compois-lib` [lane build]: that
build had the base window rule (large tail at the lower edge). The
merged build has lane trunc's rule (small tail), so every after arm here
runs under trunc's rule. `compois-truncrule-d` is the lane's measurement
of that combination, so its numbers are the closest reference for both
probe D items. "before" numbers are from rellib-r25 (0.86.0), the same
build as here: they should reproduce.

Every item prints `KT header frmtmb <version> <path> brms <version>
<path>`: frmtmb must be 0.87.0 at `rellib-r26` (after) or 0.86.0 at
`rellib-r25` (before), brms 2.24.0 at `uplib-r87`. The scripts' own
header lines (`arm ...`) print too.

### compois-truncrule-d (about 1 min) [REQUIRED]

`env COMPOIS_ARM=after RV_ARM=after Rscript
dev/rel087-kt/compois-compois-fix1-truncrule.R script
dev/rel087-kt/compois-compois-rv-d.R`. A native run: the copy does not
inject trunc's `log_window_two()` (those six lines are commented out);
it prints the body of the INSTALLED `frmtmb:::log_window_two` after the
line `log_window_two: the installed code (no injection):`, then runs
probe D.

Read:

- The printed body must equal trunc's function as the lane injected it,
  `fix1/trunc-d.txt:4-13`; in particular the line
  `w <- 0.5 * (1 + sign_pos(log(0.5) - lSl))` (the small-tail rule).
  The release tree's `R/objective.R:121` holds that function (checked
  equal to `frmtmb-wt-trunc/R/objective.R`).
- The 40 rows `cp(...)` and `cmp(...)`, column `diff`: all within
  -9.34e-12 to 9.95e-14. Record: "the reviewer's 40 rows are within
  -9.34e-12 to 9.95e-14 (`trunc-d.txt`)"
  (`dev/reviews/2026-12-03-compois-fix.md:57-59`;
  `dev/compois-findings.md:607-608`). Extremes in the log:
  `cp(5,50) interval (0,1] ... diff -9.34e-12` (`fix1/trunc-d.txt:17`),
  `cmp(20,3) trunc lb=1 ub=2, y=1 ... diff 9.95e-14`
  (`fix1/trunc-d.txt:34`).
- Then `fit compois: ll -286.0898  estimates 1.689173` and `DONE`
  (`fix1/trunc-d.txt:67`, `:70`).

[lane build, with trunc's function injected; the merged build should
give the same numbers to the last printed digit.]

### compois-rvd-after (about 1 min) [REQUIRED]

`env RV_ARM=after Rscript dev/rel087-kt/compois-compois-rv-d.R`. Probe D
on its own (the reviewer's script).

Read the same 40 rows:

- Record (lane build, base rule): `compois (5, 50), left y = 1, trunc(1,
  16) | -100.765881 | -690.775528 | -100.765881 (-9.3e-12)`, `compois (5,
  50), interval (0, 1] | ... (-9.3e-12)`, `com_poisson (5, 50) ... |
  -83.206205 (0)` and `(-1.4e-14)` (`dev/reviews/2026-12-03-compois-fix.md:30-33`);
  "All 40 rows of the probe ... are within 9.3e-12 (compois) and 1e-13
  (com_poisson)" (`dev/reviews/2026-12-03-compois-fix.md:35-36`).
- On the merged build this script runs under trunc's rule, so expect
  the numbers of `compois-truncrule-d` exactly (the two lane logs differ
  in four rows only, by at most 2e-16: `fix1/rv-d-after.txt:34, 37,
  39-40` against `fix1/trunc-d.txt`).
- `fit compois: ll -286.0898  estimates 1.689173` (`fix1/rv-d-after.txt:54`).

[lane build]

### compois-rvc-after (about 2 min) [REQUIRED]

`env RV_ARM=after Rscript dev/rel087-kt/compois-compois-rv-c.R`
(reviewer probe C; `RV_ARM=before` runs only the last section, so it is
not queued).

Read, against `dev/compois-findings.md:657-670` (also
`dev/reviews/2026-12-03-compois-fix.md:181-194`) and the lane log
`fix1/rv-c-after.txt`:

- "full-support scan": the largest `max|lS err|/max(1,|lS|)` is 1.08e-12
  (`mu 2000 s 0.1`, log :8; record :659) and `mu 700 s 0.3` 1.89e-14
  (log :7); every `max|F+S-1|` at most 2.22e-16; every `violations` 0.
  (Log :9 has `mu 120 s 50 ... 1.76e-12 at q=120`; the record does not
  name it.)
- "worst log S error ... (broad, Laplace region)": first row
  `19 3000 2.0  38.7 3116 1.36e-03   3.64e-12` (log :14; record :662).
- "broad case ... v/w blend": `max |err| 1.26e-13 at mu 616` (log :28;
  record :666).
- "tape gradient": `mu 700 s 0.3 q 845: ... rel 5.0e-11 7.8e-11` (log
  :32; record :667-668).
- "compois() (mean form) survivor": `mean 100 nu 3` lS err up to
  `6.60e-07` (log :39; record :669-670).

[lane build; the merge changed `log_window_two()`, which this probe
does not call (it reads `com_poisson_cdf_log()` and
`compois_cdf_log()`), so the numbers should hold.]

### compois-cost-before, compois-cost-after (about 1 min each) [REQUIRED]

`env COMPOIS_ARM=before|after Rscript
dev/rel087-kt/compois-compois-fix1-cost.R`.

Read the two `mean ...` lines. Record
(`dev/reviews/2026-12-03-compois-fix.md:95-96`, 0.86.0 / now):

    | 20 (max q 38) | 100 / 247 | 0.14 s / 0.23 s | 0.02 s / 0.02 s | 0.28 s / 0.34 s |
    | 3000 (max q 3921) | 100 / 2505 | 2.23 s / 3.48 s | 0.05 s / 0.16 s | 2.50 s / 4.47 s |

Lane logs `fix1/cost-before.txt:2-3` and `fix1/cost-after.txt:2-3`:
`mean 3000: 200 censored rows, max q 3921: tape 3.48 s, 20 fn 0.16 s,
20 gr 4.47 s, fn 6314.535801` (after) and `... tape 2.23 s, 20 fn 0.05
s, 20 gr 2.50 s, fn 6314.535759` (before). The `fn` values must
reproduce to the printed digits (986.641586 both arms at mean 20); the
times are machine-dependent (the lane ran them with another R process
beside them; this queue runs one).

[before: rellib-r25, same build as the record. after: lane build.]

### compois-rve-after (about 1 min) [optional]

`env RV_ARM=after Rscript dev/rel087-kt/compois-compois-rv-e.R`.
Record (`dev/reviews/2026-12-03-compois-fix.md:40-44`, `:77-83`): the
Laplace rows lo 120/115/110 compois -2.85e-7/-3.35e-7/-3.84e-7,
com_poisson -1.0e-12/-1.0e-12/9.9e-14; broad survivor com_poisson
3000/0.05 6.0e-14, 1000/0.15 5.3e-14, 100/0.02 1.1e-10, 20/0.01 3.3e-9;
compois 3000/0.05 1.1e-9; `mixture(compois(), compois())` gives `nu1`
and `nu2` `gamma(0.01, 0.01)` (`:111-114`). [lane build; the Laplace rows
are lower-tail windows, so trunc's rule could move them: the lane's
`trunc-e.txt` says "the same as above" (`:59`).]

### compois-surv-before, compois-surv-after (about 1 min each) [optional]

`env COMPOIS_ARM=before|after Rscript
dev/rel087-kt/compois-compois-fix1-surv.R`. Record
(`dev/reviews/2026-12-03-compois-fix.md:85-88`, `:137`): compois mean
3000, nu 0.05, q 4225 `log S err 4.964e-03` before, `1.143e-09` after;
`compois draws, 2000 distinct pairs at mean 1000: 25.30 s` before,
`0.56 s` after (logs `fix1/surv-before.txt:3,7`,
`fix1/surv-after.txt:3,7`). The before arm then stops with
`Error: object 'com_poisson_probs' not found` (exit 1): the base has no
such function; that is expected.

### compois: copied and edited

- `compois-compois-libs.R` (from `dev/compois-libs.R`): `compois_lib` is
  rellib-r26; after = `c(rellib-r26, uplib-r87, user)`, before =
  `c(rellib-r25, uplib-r87, user)`; `FRMTMB_STAN_CACHE` is the release
  tree's `dev/stan-cache`. brms223 arm left as it was (not queued).
- `compois-compois-fix1-truncrule.R`: sources the copy above; the six
  injection lines are commented out (`# KT native run, no injection:`)
  and the `cat()` that named trunc's lines now says
  `log_window_two: the installed code (no injection):`; KT header added.
- `compois-compois-fix1-cost.R`, `-fix1-surv.R`: source the libs copy;
  KT header added.
- `compois-compois-rv-c.R`, `-rv-d.R`, `-rv-e.R`: `.libPaths()` is
  rellib-r26 (after) or rellib-r25 (before), then uplib-r87, then the
  user library; KT header added.
- Not ported: probes A, B, F, G, H, `compois-fit.R` (673 s brms rstan
  fit), `compois-probe4/6/11.R`, the round-4 suite driver; the brms223
  arm. None is in the brief's list.

## ppout

Copied and edited (each from the release tree's `dev/`; `diff` shows only
these lines changed; line endings LF, as the originals):

- `ppout-ppout-parity.R`, `ppout-ppout-r2.R`, `ppout-ppout-epred-trunc.R`:
  `.libPaths()` is `c(rellib-r26, uplib-r87, user library)` on the after
  arm (`after`, `224`) and `c(rellib-r25, uplib-r87, user library)` on the
  base arm (`before`, `base224`). The lane library `wt-ppout-lib` became
  rellib-r26, and rellib-r25 moved from third place to the base arm's
  first place.
- `ppout-ppout-r2.R`: one header line added (`KT header frmtmb ...`),
  since its own line has no frmtmb path and no brms path.
  `ppout-ppout-parity.R` and `-epred-trunc.R` already print
  `lib: frmtmb <version> <library> ... | brms <version> <library>`.
- No script writes a file. None reads a lane-tree file.
- Not ported: the `223` arm of `ppout-epred-trunc.R` (brms 2.23.0, a
  brms223 arm). `dev/reviews/ppout-rv-parity-merged.R` is not ported: it
  is `dev/ppout-parity.R` with a "merged" arm whose library was a
  scratch build of ppout plus trunc's five core files; on rellib-r26,
  `ppout-parity-after` is that run. Its numbers are the expected values
  below where they differ from the lane's.

Every item must print `rellib-r26` for frmtmb and frmtmb.sample and
`uplib-r87` for brms 2.24.0.

### ppout-parity-after (about 3 min) [REQUIRED]

`Rscript dev/rel087-kt/ppout-ppout-parity.R after` (all 40 cases). Output:
one `PARITY <case> <variant> rel=... abs=... nonfinite_same=... nfin=...`
line per comparison, `TIME <case> <s>` per case, last line `PARITY DONE`.

Read (the per-variant maxima over the 33 untruncated core families, and the
counts):

```sh
f=dev/rel087-kt/out/ppout-parity-after.txt
awk '/^PARITY/ && /rel=/ {n++; split($4,a,"="); if (a[2]+0 <= 1e-12) k++}
     /^PARITY/ && /ERROR/ {e++}
     END {print "rel lines", n, "within 1e-12", k, "error lines", e}' $f
awk '/^PARITY/ && /rel=/ && $2 !~ /_t$/ && $2 != "com_poisson" {
       split($4,a,"="); v=a[2]+0
       if (!($3 in m) || v > m[$3]) {m[$3]=v; w[$3]=$2}}
     END {for (x in m) printf "%-14s %.3e %s\n", x, m[x], w[x]}' $f | sort
grep -E '(von_mises|inverse.gaussian|exgaussian) +quant_(03|up|logp) ' $f
grep -E 'gaussian_t +(prob_up_log|pit) |(exponential|weibull) +quant_tiny ' $f
```

These two awk commands, run on the lane's log, give the record's numbers
exactly (checked: 624 / 563 / 16 on `parity-after3.txt`; 624 / 564 / 16 on
the reviewer's `parity-merged.txt`).

Expected, the 1e-12 claim (`dev/ppout-findings.md:106-118`, log
`frmtmb-wt-ppout/dev/ppout-out/parity-after3.txt`) [lane build, before fix
rounds 1 and 2]:

    624 comparisons, 16 errors (all com_poisson on brms's side, see below),
    563 within 1e-12 relative.
    prob_y       families=33 max_rel=1.871e-12 (skew_normal)
    prob_q       families=33 max_rel=1.123e-12 (skew_normal)
    prob_up_log  families=33 max_rel=1.964e-12 (skew_normal)
    dens_y       families=33 max_rel=3.170e-14 (negbinomial)
    dens_log     families=33 max_rel=7.240e-14 (zero_inflated_beta)
    pit          families=33 max_rel=1.871e-12 (skew_normal)

Note: the main variants' maximum is 1.964e-12 (skew_normal), not below
1e-12; "1e-12" in the record and in NEWS is that order. The 16 error lines
are `com_poisson` (brms's prep errors, `dev/ppout-findings.md:150-156`).

Expected, the 5.2e-7 uniroot exception. Lane log lines 442, 444, 446
(`parity-after3.txt`), the same in the reviewer's merged log, lines 228-230:

    PARITY von_mises                    quant_03     rel=4.474e-08 abs=2.458e-09 nonfinite_same=TRUE nfin=240/240
    PARITY von_mises                    quant_up     rel=5.221e-07 abs=2.479e-09 nonfinite_same=TRUE nfin=240/240
    PARITY von_mises                    quant_logp   rel=2.289e-07 abs=2.443e-09 nonfinite_same=TRUE nfin=240/240

Record: `dev/ppout-findings.md:114-116` ("quant_up families=33
max_rel=5.221e-07 (von_mises)") and :123-125 ("`qvon_mises()` is
`uniroot(tol = 1e-8)`, and `qinv_gaussian()` and `qexgaussian()` likewise
(5e-9, 2e-9)"); the review, `dev/reviews/2026-12-03-ppout.md:497-500`
("differ by up to 5.2e-7 (the lane's `parity-after3.txt`, `quant_up`),
because brms inverts these numerically with `uniroot()`"); NEWS
`extensions/frmtmb.sample/NEWS.md:17-19`. The inverse.gaussian lines
(lane log 343, 345, 347) are `rel=5.070e-09`, `1.695e-09`, `2.131e-09`;
exgaussian (376, 378, 380) `1.623e-09`, `9.801e-13`, `2.426e-13`. The abs
column stays near 2.5e-9 (uniroot's tol 1e-8 at brms's side).

Expected, the trunc-merge changes. The newest record is the reviewer's run
on ppout plus trunc's core files, `dev/reviews/2026-12-03-ppout.md:123-128`
and :196-206 (log `frmtmb-wt-ppout/dev/reviews/ppout-rv-out/parity-merged.txt`
lines 101, 135, 650, 656) [scratch merge build, before fix rounds 1 and 2]:

    PARITY exponential                  quant_tiny   rel=2.069e-15 ...
    PARITY weibull                      quant_tiny   rel=2.661e-15 ...
    PARITY gaussian_t                   prob_up_log  rel=2.370e-11 ...
    PARITY gaussian_t                   pit          rel=1.986e-11 ...

(on the lane alone these were 3.339e-05, 1.981e-05, 5.663e-11 and
9.043e-12); "The parity run changes 64 of 640 comparisons, all at rounding
level except the two improvements of finding 7" (review :201-202). Truncated
main variants: 54 comparisons, lane max 5.663e-11 (`dev/ppout-findings.md:119`),
merged 2.370e-11. Closed-form quantiles: 90 comparisons, max 3.992e-12
(`dev/ppout-findings.md:120`).

Build caution: the parity run was NOT rerun after fix rounds 1 and 2, which
moved 13 families (gaussian, student, lognormal, Gamma, exponential,
weibull, beta, poisson, negbinomial, negbinomial2, geometric, binomial,
bernoulli) to R's own `p`/`q` functions and added closed forms for
zero_one_inflated_beta and xbeta (`dev/reviews/2026-12-03-ppout-fix.md:54-59`,
`dev/ppout-findings.md:378-380`). So rellib-r26 rows of those families may
move at rounding level (rel near 1e-16 is expected; skew_normal, von_mises,
inverse.gaussian and exgaussian are not among them, so the 1.9e-12 and
5.2e-7 maxima should stand). A main-variant row above 1e-10 on a closed-form
family, or a `SETUP-ERROR`, is a defect.

Runtime: TIME lines sum to 130 s on the lane (parity-after3), 92.1 s on the
reviewer's merged run; plus about 30 s of start-up and brms loading.

### ppout-epred-trunc-224 (about 1 min) [optional]

`Rscript dev/rel087-kt/ppout-ppout-epred-trunc.R 224`. Read the five `EPRED`
lines, column `brms-vs-frmtmb maxrel=`. Expected
(`dev/ppout-findings.md:201-206`; lane log `epred-trunc-224.txt`) [lane
build; arm base224 gave the same]:

    EPRED poisson       brms-vs-frmtmb maxrel=3.706e-16
    EPRED negbinomial   brms-vs-frmtmb maxrel=2.876e-15
    EPRED negbinomial2  brms-vs-frmtmb maxrel=2.493e-15
    EPRED geometric     brms-vs-frmtmb maxrel=5.595e-02
    EPRED binomial      brms-vs-frmtmb maxrel=1.490e-15

The geometric gap is brms's cap of a finite `ub` (`dev/ppout-findings.md:210-212`,
brms-65). Trunc's merge touched the windows these means read, so this is a
cheap check that the inclusive lower bound held.

### ppout-r2-after (about 2 min) [optional]

`Rscript dev/rel087-kt/ppout-ppout-r2.R after`. Read the `R2` lines,
column `frmtmb-vs-brms maxrel=`. Expected (`dev/ppout-findings.md:249-251`;
lane log `r2-after.txt`) [lane build]:

    R2 gaussian, sigma ~ x          frmtmb-vs-brms maxrel=3.999e-16  frmtmb mean 0.636421  brms mean 0.636421
    R2 bernoulli                    frmtmb-vs-brms maxrel=6.095e-16  frmtmb mean 0.128204  brms mean 0.128204
    R2 poisson (residual fallback)  frmtmb-vs-brms maxrel=9.830e-16  frmtmb mean 0.138940  brms mean 0.138940

and `poisson method = 'residual' (no warning) maxrel=9.830e-16`. The poisson
row prints brms's fallback warning. This exercises frmtmb.sample's
`R/loo.R`, which both ppout and trunc edited.

## ordinal

Copied and edited (from the release tree's `dev/` and `dev/reviews/`;
`diff` shows only these lines changed; line endings LF, as the originals):

- Every copy: the lane library `wt-ordinal-lib` became rellib-r26 and the
  third entry rellib-r25 was removed, so a lane/after arm reads
  `c(rellib-r26, uplib-r87, user library)`. Where the script has a base arm
  (`ordinal-ordinal-r87-fx-ctime.R` `before`, `ordinal-ordinal-rv-cauchit.R`
  `RV_ARM=base`, `ordinal-ordinal-r87-probe.R` and `-softmax.R`
  `ORD_ARM=before`), that arm reads `c(rellib-r25, uplib-r87, user library)`
  (an `else` branch on the first entry).
- One header line added (`KT header frmtmb <version> <path> brms <version>
  <path>`) to `ordinal-ordinal-r87-fx2-cauchy.R`, `-r87-fx-ctime.R`,
  `-rv-cauchit.R`, `-rv-atan2.R`. `-r87-probe.R` and `-r87-softmax.R`
  already print `lib: frmtmb <version> <path> | brms <version> <path>`.
- `ordinal-ordinal-r87-probe.R`: `out_dir` is `dev/rel087-kt/out/ordinal`
  (it writes `probe-after.tsv` there).
- No script reads a lane-tree file. The two Rmpfr scripts
  (`-fx2-cauchy.R`, `-rv-atan2.R`) load Rmpfr and gmp from the user
  library; they warn "built under R version 4.6.2", as on the lane.
- Not run here: the queue does not run the base arms of the probe and
  softmax (the record's before numbers are 0.86.0's and need no rerun);
  the stanc, brms-15, brms-20 and d238 items (brms223 arms or Stan
  compiles); omx (needs the OpenBLAS R); the 159-spec comparison and the
  perf battery (longer, and not named by the brief).

Every lane item must print `rellib-r26/frmtmb` (frmtmb 0.87.0); every base
item `rellib-r25/frmtmb` (0.86.0); brms `uplib-r87/brms` (2.24.0).

### ordinal-fx2-cauchy (about 1 min) [REQUIRED]

`Rscript dev/rel087-kt/ordinal-ordinal-r87-fx2-cauchy.R` (no argument: the
scaled gap form as installed). Read the three `ATAN2 <piece> value max err`
lines, and the `err` column of the 32 `GAP` lines (largest:
`grep '^GAP' <log> | awk '{for(i=1;i<=NF;i++) if($i=="err") e=$(i+1); if(e+0>m) m=e+0} END{print m}'`,
which gives 1.2e-16 on the lane's log). Expected, lane log
`frmtmb-wt-ordinal/dev/ordinal-r87-out/fx2-cauchy.txt` [lane build]:

    ATAN2 ord_lF        value max err 2.04e-16 (doubles) 2.04e-16 (tape) | derivative max rel 1.00e+00 over 56 points, non-finite 0 | at 0: 0.636620 (true 0.636620)
    ATAN2 ord_l1mF      value max err 2.04e-16 (doubles) 2.04e-16 (tape) | derivative max rel 1.00e+00 over 56 points, non-finite 0 | at 0: -0.636620 (true -0.636620)
    ATAN2 ord_logit_eta value max err 2.04e-16 (doubles) 2.04e-16 (tape) | derivative max rel 1.00e+00 over 63 points, non-finite 0 | at 0: 1.273240 (true 1.273240)

Each is preceded by `ATAN2 <piece> derivative off at |x| = 1e+160 1e+180
1e+200 1e+220 1e+240 1e+260 1e+280` (the "max rel 1.00e+00" is those
points, where the taped derivative is 0 and the true one is at most
1e-160). Record: `dev/reviews/2026-12-03-ordinal-fix.md:356-358` (value
max error 2.04e-16 for the tails and the log odds, 1.2e-16 on 32 gap pairs,
gap derivative max 3.1e-16 rel where the true value is above 1e-145,
0.636620 and 1.273240 at 0), `dev/ordinal-findings.md:19-24`. The
`at 1e16` pair: `GAP a=1e+16 b=1e+16 ...` value -74.13430568
(`dev/reviews/2026-12-03-ordinal-fix.md:362`, "exact").

### ordinal-ctime-before-1, -lane-2, -lane-3, -before-4 (about 30 s each) [REQUIRED]

`Rscript dev/rel087-kt/ordinal-ordinal-r87-fx-ctime.R before|lane`, four
processes interleaved before, lane, lane, before, as the lane's
`fx2-ctime.txt`. Read the one `CTIME` line of each. Expected
(`dev/reviews/2026-12-03-ordinal-fix.md:387-388`; lane log
`frmtmb-wt-ordinal/dev/ordinal-r87-out/fx2-ctime.txt`):

    CTIME before ops/row 16.9  500x(fn+jac) n=5000 0.170 s     [rellib-r25, 0.86.0]
    CTIME lane   ops/row 14.3  500x(fn+jac) n=5000 0.160 s     [lane build]

ops/row is a tape count and should match exactly (16.9 on rellib-r25;
14.3 on rellib-r26 unless the merge changed `ord_cum_pieces()` or the
cauchit link fields). The times are min of 3 and may move with load
(this machine runs a long test chain beside the queue). Record also
`dev/ordinal-findings.md:26` ("14.3 operations per row against
0.86.0's 16.9").

### ordinal-cauchit-base-1, -lane-2, -lane-3, -base-4 (about 40 s each) [REQUIRED]

`RV_ARM=base|lane Rscript dev/rel087-kt/ordinal-ordinal-rv-cauchit.R`,
interleaved base, lane, lane, base, as `dev/reviews/ordinal-rv-fix2.sh`.
Read the four `CAUCHIT <model> fn+gr ... fit min ... logLik ...` lines of
each log. The ratio is mean(lane fit min) / mean(base fit min) per model.

Expected, the lane's own run (`dev/reviews/2026-12-03-ordinal-fix.md:399-402`,
logs `frmtmb-wt-ordinal/dev/ordinal-r87-out/fx2b/cauchit-*.txt`) [lane build
against rellib-r25]:

| model | base fit | lane fit | ratio |
|---|---|---|---|
| cumulative, fixed | 0.06, 0.06 s | 0.07, 0.05 s | 1.00x |
| cumulative (1\|grp) | 0.41, 0.43 s | 0.43, 0.45 s | 1.05x |
| sratio (1\|grp) | 1.14, 1.03 s | 1.33, 1.14 s | 1.14x |
| acat (1\|grp) | 12.16, 12.07 s | 12.05, 12.50 s | 1.01x |

The reviewer's rerun (`dev/reviews/2026-12-03-ordinal.md:448-451`, logs
`frmtmb-wt-ordinal/dev/reviews/ordinal-rv-out/fix2-cauchit-*.txt`): cumulative
(1|grp) 0.45, 0.44 s / 0.48, 0.49 s (1.07x to 1.11x); sratio 1.09, 1.17 /
1.28, 1.21 (1.03x to 1.17x); acat 12.85, 11.95 / 13.47, 13.13 (1.02x to
1.13x). Claim under test: `dev/ordinal-findings.md:28-29` "fits with
`(1 | grp)` take 1.01x (acat) to 1.14x (sratio) of base". A ratio near
1.0x to 1.2x holds it; the superseded form A was 10x to 12x
(`dev/reviews/2026-12-03-ordinal.md:238`). Times move with load.

logLik, exact on both arms (lane logs; `dev/reviews/2026-12-03-ordinal-fix.md:404-405`
for the first):

    cumulative cauchit fixed     logLik -7635.8341314179 (base)  -7635.8341314178 (lane)
    cumulative cauchit (1|grp)   logLik -7343.6796312845 (both)
    sratio cauchit (1|grp)       logLik -7653.4259675995 (both)
    acat cauchit (1|grp)         logLik -7513.5308044555 (both)

### ordinal-atan2 (about 1 min) [optional]

`Rscript dev/rel087-kt/ordinal-ordinal-rv-atan2.R`. Read the `PAIR` lines,
the `FAM cumulative` lines at |eta| 1e154 and 1e160, and the four `FAMSUM`
lines. Expected (`dev/reviews/2026-12-03-ordinal.md:376-385, 397, 409-411`;
lane log `frmtmb-wt-ordinal/dev/reviews/ordinal-rv-out/atan2.txt`) [lane build]:

    PAIR a=1 b=-1 lane -0.69314718056 ref -0.69314718056
    PAIR a=0.5 b=-1e+300 lane -0.434507354518 ref -0.434507354518
    PAIR a=1e+300 b=0.5 lane -1.04294189806 ref -1.04294189806
    PAIR a=1e+16 b=1e+16 lane -74.1343056811 ref -74.1343056811
    FAM cumulative eta 1e+154  -355.7428342 -709.9354734 -709.9354734    0.0000000
    FAM cumulative eta 1e+160  -369.5583448         -Inf         -Inf    0.0000000
    FAMSUM cumulative non-finite 12 of 60
    FAMSUM sratio     non-finite 0 of 60
    FAMSUM cratio     non-finite 0 of 60
    FAMSUM acat       non-finite 0 of 60

The cumulative `-Inf` past about 2e154 is the recorded exception (MEDIUM D,
NEWS names it; `dev/ordinal-findings.md:40-54`).

### ordinal-probe-after (about 1 min) [optional]

`ORD_ARM=after Rscript dev/rel087-kt/ordinal-ordinal-r87-probe.R`; writes
`dev/rel087-kt/out/ordinal/probe-after.tsv`. Read the `TOTAL` and `MULTI`
lines. Expected (`dev/reviews/2026-12-03-ordinal-fix.md:511-512`; lane log
`frmtmb-wt-ordinal/dev/ordinal-r87-out/fx6/probe-after.txt`) [lane build,
fix round 2]:

    TOTAL nf_frm 2 nf_osa 488 nf_tape 2 nf_grad 2 nf_brms 6
    MULTI points 476 all-representable 434 non-finite value 0 non-finite gradient 0 max grad rel err 4.7e-09

(`dev/ordinal-findings.md:171` "after: TOTAL nf_frm 6 nf_osa 491 ..." is the
first pass, superseded; :179 gives the same MULTI line.) Runtime about 48 s
on the lane (digest).

### ordinal-softmax-after (about 30 s) [optional]

`ORD_ARM=after Rscript dev/rel087-kt/ordinal-ordinal-r87-softmax.R`. Read
the `SOFTMAX representable` line. Expected (`dev/ordinal-findings.md:270`;
lane log `frmtmb-wt-ordinal/dev/ordinal-r87-out/softmax-after.txt`) [lane
build, first pass; not rerun after the fix rounds]:

    SOFTMAX representable 56 non-finite frm 0 non-finite tape 0 non-finite grad or sim 0 max rel err 3.73e-11 max grad rel err 2.78e-16

## misc

Every misc copy takes `<out> [lib]` (mice-grid2: `<arm> <out> [lib]`) and
writes its result to `<out>` with `sink()`. The queue passes
`dev/rel087-kt/out/misc/<item>.txt` as `<out>` and no lib, so the copy's
default `rellib-r26` applies. The `KT header` line (frmtmb and brms version
and path) is printed before the `sink()`, so it is in
`dev/rel087-kt/out/<item>.txt`; each result file also starts with the
script's own `frmtmb <version> <library>` line, which must name
`C:/Users/adf44/source/r/rellib-r26`, and brms must be 2.24.0 from
`uplib-r87`.

Citations: `misc-findings.md:NN` is `dev/misc-findings.md`; `fix.md:NN` is
`dev/reviews/2026-12-03-misc-fix.md`; `review.md:NN` is
`dev/reviews/2026-12-03-misc.md` (release tree copies, equal to the lane
tree's). Lane logs quoted are in the lane tree,
`C:/Users/adf44/source/r/frmtmb-wt-misc/dev/misc-out/` and
`dev/reviews/misc-rv-out/` (read only).

Builds: "[lane build, final]" is wt-misc-lib after fix round 1 (12-04 05:04
or later); "[lane build, pre-fix]" is wt-misc-lib before fix round 1
(12-03 23:14 to 12-04 00:44), whose weight-SE code fix round 1 replaced.
rellib-r26 numbers may move by the merge.

### misc-wse-noprior (about 1 min) [REQUIRED]

`misc-misc-wse-noprior.R`. Read the three `... SE refcat=NA ... | reference
... | ratio ...` lines. Expected [lane build, final], lane log
`wse-noprior.txt` lines 2, 5, 6, 9:

    test data K=2 theta1: ... | ratio 1.000000 1.000001 0.999998
    test data K=3 theta1: ... | ratio 0.999996 0.999991 1.000002
    test data K=3 theta2: ... | ratio 1.000004 0.999991 1.000003
    review data K=2 theta1: ... | ratio 1.000001 1.000001 0.999997

Record fix.md:57-58: "ratios 1.000000 1.000001 0.999998 (K = 2), 0.999991
to 1.000004 (K = 3), 0.999997 to 1.000001 on the review's data". Each fit
gives exactly one warning, "Standard errors are not available for 4 of 8
parameters" (K = 2) or "6 of 12" (K = 3), and the weight SE is finite.

### misc-wse-ulps (about 3 min) [REQUIRED]

`misc-misc-wse-ulps.R`. Read the `K = 2:` and `K = 3:` lines. Expected
[lane build, final], lane log `wse-ulps.txt` lines 2-3:

    K = 2: prior |SE/ref - 1| max 2.356e-04 (test 0.02), no prior 1.550e-06 (test 1e-3), largest SE 0.0412, warnings of the prior fits 0
    K = 3: prior |SE/ref - 1| max 5.103e-04 (test 0.02), no prior 9.081e-06 (test 1e-3), largest SE 0.0402, warnings of the prior fits 0

Record fix.md:47-51.

### misc-refcat-probe (about 1 min) [REQUIRED]

`misc-misc-refcat-probe.R`, refcat = NA against the reference-category fit.
Read lines `logLik NA ... ref ...`, `mixture_probs max abs`, `fitted max
rel`, `theta1 weight ...`, `theta2 - theta1 ...` and the warnings block.
Expected [lane build, pre-fix], misc-findings.md:351-359 (lane log
`refcat-probe.txt` lines 2-17):

    logLik NA -777.906465555  ref -777.906465559
    mixture_probs max abs 7.03e-06
    fitted max rel 2.66e-06
    theta1 weight, refcat NA vs ref fit, max abs: 3.09e-06
    theta2 - theta1 (NA fit): -0.1139733 1.053007  ref fit theta2: -0.1139818 1.053

One warning of the refcat = NA fit, "Standard errors are not available for 4
of 8 parameters. theta1_(Intercept), theta1_x, theta2_(Intercept),
theta2_x: ..."; "warnings of the reference fit: 0"; fixef rownames
`mu1_Intercept mu2_Intercept theta1_Intercept theta2_Intercept theta1_x
theta2_x`. Fix round 1 changed only the prediction SE, which this script does
not print, so the numbers should hold.

### misc-refcat-probe3 (about 1 min) [REQUIRED]

`misc-misc-refcat-probe3.R`: three components, ordinal components, latent
classes. Read the `<case>, refcat = NA : logLik ... warnings N` and
`<case>, reference 1 : ...` lines and the AIC of the K = 3 summaries.
Expected [lane build, pre-fix], misc-findings.md:377-383 (lane log
`refcat-probe3.txt` lines 1, 13, 40, 49, 66, 98, 119, 151):

    K = 3, refcat = NA : logLik -1229.94855527  warnings 1
    K = 3, reference 1 : logLik -1229.94855527  warnings 0
    ordinal, refcat = NA : logLik -380.872328571  warnings 1
    ordinal, reference 1 : logLik -380.87232857  warnings 0
    groups, refcat = NA : logLik -461.829945303  warnings 1
    groups, reference 1 : logLik -461.829945302  warnings 0

AIC 2483.9 (refcat = NA) against 2479.9 (reference), K = 3.

### misc-refcat-ulps (about 2 min) [REQUIRED]

`misc-misc-refcat-ulps.R`, 20 ulp perturbations of y. Read the 20 `k NN`
lines. Expected [lane build, pre-fix], misc-findings.md:385-389 (lane log
`refcat-ulps.txt` lines 2-21), every k 0 to 19:

    k  0 warnings 1 names TRUE | logLik rel 4.97e-12 | dtheta/SE 7.27e-05 | probs/sd 1.44e-05 | prior fit warnings 0, SE finite TRUE

### misc-rv-refcat (about 1 min) [REQUIRED]

`misc-misc-rv-refcat.R`, the reviewer's refcat = NA edge cases, sections A
to H. The lane log (`dev/reviews/misc-rv-out/refcat-lane.txt`) is from the
pre-fix lane build, so sections F, G and H change by design; no post-fix
run of this script is on record.

- Sections A to E: as the lane log (lines 3-54), for example A's refusals
  "For mixture models, 'refcat' can only be NULL or NA." and "When 'refcat =
  NA', all mixing proportions must be predicted ..."; B "logLik na:
  -797.119828177"; C "C ref model ... logLik -804.702359696 na
  -797.138115285". [lane build, pre-fix; unchanged by fix round 1]
- Section G, the fix: read `SE frmtmb:`, `SE full delta:`, `ratio
  frmtmb/full:`. Pre-fix review.md:33-37: "frmtmb SE: 0.75866 0.83388
  1.18681", "Full delta method with `vcov(fit)`: 0.031797 0.029751
  0.041712", "Ratio frmtmb / correct: 23.86 28.03 28.45". Post-fix
  expectation: `SE frmtmb` equals `SE full delta` (0.031797 0.029751
  0.041712) and the ratio is 1.00 1.00 1.00; the reference fit's SE
  0.031798 0.029757 0.041720 (review.md:35-36) agrees to 3e-4.
- Section H (K = 3 with a reference): pre-fix review.md:55-56 "SE 0.034532
  0.023874 0.031078 against the full delta method 0.031476 0.023046
  0.028984 (ratio 1.097 1.036 1.072)". Post-fix expectation: `SE frmtmb`
  equals `full delta` 0.031476 0.023046 0.028984, ratio 1.000.
- Section F: post-fix, `fitted(dpar=theta1) Est.Error` is finite (it was
  `NaN NaN NaN` with a warning, lane log lines 62-63) and equals the
  reference fit's SE; fix.md:52-60 says `fitted(dpar = "theta1")` is
  silent there. `predict(newdata)` keeps its warning (fix.md:61-62).

The post-fix expectations are derived from fix.md:7-60 and the rv2 check
(misc-rv2-check below), not from a run of this script.

### misc-rv2-check (about 1 min) [optional]

`misc-misc-rv2-check.R`, the reviewer's short check of fix round 1. Section 0
parses `R/predict.R`, `R/fit.R`, `R/families.R`, `R/mixture-starts.R` of the
RELEASE tree and compares each function to the installed rellib-r26 one: a
merge check (the lane compared its own tree). Expected: "differing from
installed: none" on all four lines; the function counts may differ from the
lane's (170, 105, 275, 15, review.md:256-258) because other lanes changed
these files. Then [lane build, final], review.md:265-292 (lane log
`rv2-lane.txt`):

- Section 1 (K = 3, reference 3, seed 31): `max rel 1.7e-10` (theta1),
  `1.49e-10` (theta2); fitted rows `2.6e-10`, `2.39e-10`; SE frmtmb
  0.02389973 0.02617592 0.03452380.
- Section 2 (refcat = NA, normal(0, 5)): max rel 1.95e-10, 1.38e-10,
  6.21e-11; theta1 SE 0.02389811 against the reference fit's 0.02389973.
- Section 3 (flat K = 2): `ratio 1.000001 1.000001 0.999997`.
- Section 4: `max rel 2.22e-16`, new-level SE 0.19332895.
- Section 5: `method`, `reltol`, `abstol`, `rel.tol` refused; `fit: default
  optCtrl : 9.607716e-07`; `fit: factr = 1 : 1.137491e-14`; `nlminb with
  reltol still warns : 2.666034e-07` with "unrecognized control element
  named 'reltol' ignored".

### misc-rv-fixed (about 1 min) [optional]

`misc-misc-rv-fixed.R`. Read `draws 20, warnings 0  ratio frmtmb/full min
... max ...`. Pre-fix review.md:39 and lane log `fixed-lane.txt` line 7:
"draws 20, warnings 0  ratio frmtmb/full min 26.53 max 30.22  largest
reported SE of a probability 1.018". Post-fix expectation: min and max both
about 1.00 (to 1e-6, the tolerance of test-mixture-weight-se.R, fix.md:24-31)
and the largest SE below 0.1; derived, not measured. Lines 2-4 unchanged:
the fixed-theta refusals and "fixed theta1 = 0.3 only, default :
-814.22507646". [lane build, pre-fix]

### misc-optim-warn (about 1 min) [optional]

`misc-misc-optim-warn.R`, test-optim-ctrl.R's `iter.max = 1` fit over 20
ulp draws of x. Read the 20 lines `<k> <count> <message>`. Expected [lane
build, final], fix.md:87-89 and lane log `optim-warn.txt`: every k 0 to 19
gives `<k> 1 Optimizer did not report convergence: NEW_X. A Newton step f`.

### misc-mice-grid2-320 (about 1 min) [optional]

`misc-misc-mice-grid2.R 320`, mice 3.20.0 (uplib-r87). Read the `ctl bfgs`
and `ctl lb100` lines. Expected [rellib-r25, 0.86.0], misc-findings.md:85-90
and lane log `grid2-320.txt` lines 1-5:

    mice 3.20.0 frmtmb 0.86.0 C:/Users/adf44/source/r/rellib-r25
    ctl bfgs   warnings   0  worst rel D1 5.62e-07 D2 9.69e-07 D1c 7.50e-07 D2L 2.81e-13
    ctl lb100  warnings   0  worst rel D1 2.42e-08 D2 3.59e-08 D1c 2.73e-07 D2L 4.85e-13

The first line must now say rellib-r26 and frmtmb 0.87.0. The 0.87.0 change
to `optimizer = "optim"` controls (`optim_lbfgsb_ctrl()`, fix.md:70-80)
passes `factr` and `maxit` as before, so lb100 should not move. Tolerance in
test-pooled-anova.R: 1e-5 (digest-misc.md).

### Copied and edited (misc)

From the release tree's `dev/` and `dev/reviews/` (each equal byte for byte
to the lane tree's file), named `misc-<basename>`, LF line endings kept:
`misc-misc-wse-noprior.R`, `-wse-ulps.R`, `-refcat-probe.R`,
`-refcat-probe3.R`, `-refcat-ulps.R`, `-rv-refcat.R`, `-rv2-check.R`,
`-rv-fixed.R`, `-optim-warn.R`, `-mice-grid2.R`. In each:

- The default `lib` (`else NULL`) became
  `"C:/Users/adf44/source/r/rellib-r26"`, and the `rellib-r25` entry of
  `.libPaths()` was deleted, so the chain is c(rellib-r26, uplib-r87, user
  library).
- One line added after `suppressMessages(library(frmtmb))`: the `KT header`
  `cat()`. Line numbers after it equal the original's (one line deleted, one
  added).
- `misc-misc-rv2-check.R:30`: the source path `frmtmb-wt-misc` became
  `frmtmb-wt-rel087`.

Not ported: the mice 3.19.0 arms (`misc-mice-grid2.R 319`; mice 3.19.0 is
only in the user library, and the arm drops uplib-r87, so it cannot keep the
required c(lib, uplib-r87, user library) order); `misc-mice-d3.R` (base
libraries only, no lib argument); `misc-grcov-probe.R` (prints only the
chol(A) count, a property of the data; its LPCHECK numbers come from test
logs); `misc-mrf-*`, `misc-byfac.R`; `misc-rv-optctrl.R` (pre-fix, its
post-fix behavior is covered by misc-rv2-check section 5); the suite and
check drivers.

## trunc

Record citations are lines of the release tree's copies (each equal to
the lane tree's file). A log citation such as `trunc-out/tails2-lane.txt:71`
is a line of the lane's log under
`C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/` (read only; gitignored).

Builds. "lane" numbers are from `wt-trunc-lib` [lane build] (rellib-r26
numbers may move by the merge; lanes compois and ppout also touch the
CDF slots). "base" numbers are from rellib-r25 (0.86.0), the same build
the base arms read here, so they should reproduce exactly.

Every frmtmb item prints its own header from `trunc-trunc-common.R`:
`ARM lane | frmtmb 0.87.0 at C:/Users/adf44/source/r/rellib-r26 | brms
2.24.0 at C:/Users/adf44/source/r/uplib-r87` (base: `frmtmb 0.86.0 at
.../rellib-r25`). `trunc-compare` loads no frmtmb and prints no header.

### trunc-tails2-lane, trunc-tails2-base (about 2 min each) [REQUIRED]

`env TRUNC_ARM=lane|base Rscript dev/rel087-kt/trunc-trunc-tails2.R`.
One line per row, `<family> <up|lo> <1|2> <trunc|int> ref <v> | frm <rel>
| brms <rel> | grad <rel>`, 204 rows, then `DONE trunc-tails2`. The
per-family worst is taken by awk over the log (the record did the same).

Lane, `dev/trunc-findings.md:149-158`:

    every family       frm max 2.8e-11 (inverse.gaussian up 2 trunc,
                       which brms shares), nonfinite 0 in 204 rows;
                       grad at most 3.0e-07 (gen_extreme_value up 1
                       trunc; student up 1 and lo 1 trunc 1.4e-07)
                       except one row below

and the one exception, `gen_extreme_value up 2 trunc` grad 2.3e-5
(`dev/trunc-findings.md:160-166`). Log lines:
`gen_extreme_value           up 1 trunc ref     -20.821723 | frm 1.9e-15  | brms 1.7e-16  | grad 3.0e-07`
(`trunc-out/tails2-lane.txt:71`),
`gen_extreme_value           up 2 trunc ref     -149.76649 | frm 1.1e-15  | brms 7.8e-07  | grad 2.3e-05`
(`:73`),
`inverse.gaussian            up 2 trunc ref     -2.4957909 | frm 2.8e-11  | brms 2.8e-11  | grad 1.1e-08`
(`:81`). [lane build]

Base, `dev/trunc-findings.md:126-148` (the per-family table), e.g.

    student            rows 8 | frm max 4.4e+01, nonfinite 0 | grad max 7.8e+159, nonfinite 0
    weibull            rows 8 | frm max -1.0e+00, nonfinite 8 | grad max -1.0e+00, nonfinite 8
    exponential        rows 8 | frm max -1.0e+00, nonfinite 8 | grad max -1.0e+00, nonfinite 8
    discrete_weibull   rows 4 | frm max -1.0e+00, nonfinite 4 | grad max -1.0e+00, nonfinite 4

(`:128`, `:132`, `:133`, `:146`) and "worst zero_inflated_asym_laplace,
6.4e+02" (`:147-148`). [rellib-r25: should reproduce.] The `brms`
column is brms 2.24.0 on both arms; it should equal the lane's.

### trunc-sweep-lane, trunc-sweep-base, trunc-compare (about 1 min each) [REQUIRED, #1956]

`env TRUNC_ARM=lane|base Rscript dev/rel087-kt/trunc-trunc-rv-sweep.R`
writes `dev/rel087-kt/out/trunc/sweep-<arm>.rds` and ends
`DONE trunc-rv-sweep <arm> 897 rows` (`reviews/trunc-rv-out/sweep-lane.txt`,
last line). Its per-family lines `... | vector-vs-row max ...` should
all be 0 (record: "0 difference in every family",
`dev/reviews/2026-12-03-trunc.md:121-122`). Then
`Rscript dev/rel087-kt/trunc-trunc-rv-compare.R` reads both RDS files.

This is the #1956 "elsewhere the log density changes by rounding only"
claim (`NEWS.md:163-164`). Read in `trunc-compare.txt`
(`reviews/trunc-rv-out/compare.txt`, lane tree):

- `rows with dval > 1e-12: 11 of 888` (log :95), all case `tr 3-3`
  (zero-width), the largest `exgaussian 23 1.59e-03     tr 3-3` (log :15).
- In the per-family table, the largest `dval_max` on a case other than
  `tr 3-3`: `mix_pois_dw 23 1.04e-15     tr 4-5`. Record: "Lane against
  base, finite rows: value max 1.04e-15 relative; tape value against
  doubles max 4.5e-15" (`dev/reviews/2026-12-03-trunc.md:120-121`).
- `rows with tape != doubles beyond 1e-14: 0` (log :150).
- `lane tape values not finite: 2` and `lane gradients not finite: 4`,
  all `mix_gauss_lnorm` (log :153, :157), shared with base
  (`dev/reviews/2026-12-03-trunc.md:178-185`).

[lane build against rellib-r25. A merged lane arm differs from the lane
arm only if another lane changed a CDF slot: compois (com_poisson,
compois rows) is the candidate.]

### trunc-attack-lane, trunc-attack-base (about 1 min each) [REQUIRED, #1956]

`env TRUNC_ARM=lane|base Rscript dev/rel087-kt/trunc-trunc-rv-attack.R`:
49 rows against 2000-bit Rmpfr, `... ref <v> | frm <rel> (<value>) |
tape <rel> | grad <rel>`, then `DONE trunc-rv-attack`.

- The #1956 floor rows (`dev/reviews/2026-12-03-trunc.md:130-132`,
  "base -690.8, lane exact"; "(base 0, lane 7.2e-16)"):
  lane `gauss right 40 | ub 41  ref -804.608442 | frm 0.0e+00
  (-804.608442) | tape 0.0e+00 | grad 2.3e-14`
  (`reviews/trunc-rv-out/attack-lane.txt:16`; `:17` the same for `left
  -40 | lb -41`; `:18` `gauss right 40 | lb 39 ub 41 ... frm 7.2e-16`);
  base `... frm 1.4e-01  (-690.7755279) ... grad 1.0e+00`
  (`attack-base.txt:16-17`) and `... frm 1.0e+00  (0)` (`:18`).
- LOW 3: `gauss narrow 3,3+1e-9 ... frm 1.3e-08` lane, `frm 2.0e-09`
  base (`attack-lane.txt:14`, `attack-base.txt:14`; record
  `dev/reviews/2026-12-03-trunc.md:47-48`).
- Lane worst outside the narrow windows: value 5.9e-13, gradient
  1.3e-11, both `nbinom1 trunc far 2600-2620` (`attack-lane.txt:36`;
  record `dev/reviews/2026-12-03-trunc.md:141-143`).

[lane build; base rellib-r25 should reproduce]

### trunc-exact-lane (about 1 min) [REQUIRED, #1956]

`env TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-trunc-rv-exact.R`: the
far windows of `tests/testthat/test-trunc-tails.R` (release tree, equal
to the lane's) through `row_lpdf(exact = TRUE)`. These hold the NEWS
#1956 numbers: `gaussian, upper ref -804.608442 | objective 0.00e+00 |
exact 0.00e+00` and `student, upper ref -54.22796846 | ...`
(`reviews/trunc-rv-out/exact-lane.txt:4`, `:6`; `NEWS.md:160-162`).
Every `objective` and `exact` column at most 8.8e-16 (largest `weibull,
upper ... 8.77e-16`, log :11), the mixture rows `rel 1.26e-16` (:19-20).
Record: "agree with the closed forms to 8.8e-16 on both paths"
(`dev/reviews/2026-12-03-trunc.md:150-153`). [lane build]

### trunc-gevgrad-lane (about 1 min) [optional]

`env TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-trunc-gevgrad.R`: the
tails2 exception. `trunc row` `rel : 3.66e-70 2.34e-05 3.60e-14`, with
`lpdf` and `window` parts at most 3.82e-14 and 8.53e-15
(`trunc-out/gevgrad-lane.txt:10, 14, 18`; record
`dev/trunc-findings.md:160-166`, "agree with 2000-bit differences to
4e-14"). [lane build]

### trunc-replay-lane (about 1 min) [optional]

`env TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-trunc-rv-replay.R`:
every `tape-dbl` at most 2.9e-15, every `dgrad` at most 1.5e-7
(`dev/reviews/2026-12-03-trunc.md:145-149`). [lane build]

### trunc-zero-lane (about 1 min) [optional]

`env TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-trunc-rv-zero.R`: NaN
gradients on the unreachable `(0, y2]` rows, the same as base
(`dev/reviews/2026-12-03-trunc.md:178-185`; log
`reviews/trunc-rv-out/zero-lane.txt`). [lane build]

### trunc-logspace-lane (about 3 min) [optional]

`env TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-trunc-logspace.R`
(#1899 item 4; compiles a Stan program into the release tree's
`dev/stan-cache` unless cached). Record `dev/trunc-findings.md:244-252`:
`lane dbl : -Inf 2 Inf Inf Inf 3 0.693147 NaN NaN 2.693147`;
`log1m_exp(0)` lane -Inf; `log1m_exp(-Inf)` lane 0;
`log_diff_exp(1, -Inf)` lane 1. In the log these are the `frm dbl` rows
(`trunc-out/logspace-lane.txt:9` for log_sum_exp). [lane build]

### trunc: copied and edited

- `trunc-trunc-common.R` (from `dev/trunc-common.R`): `wt` is the release
  tree (so the stan cache and `tests/testthat/` helpers are the release
  tree's); `libs["lane"]` is rellib-r26; lane = `c(rellib-r26, uplib-r87,
  user)`, base = `c(rellib-r25, uplib-r87, user)`. It already printed
  frmtmb's and brms's versions and paths, so no header was added.
- Every other copy: only its `source()` of `trunc-common.R` now points to
  `dev/rel087-kt/trunc-trunc-common.R`.
- `trunc-trunc-rv-sweep.R`: `out_dir` is `dev/rel087-kt/out/trunc`; it
  still sources `dev/reviews/trunc-rv-cases.R` from the release tree
  (no hard-coded path; equal to the lane's).
- `trunc-trunc-rv-compare.R`: `out_dir` is `dev/rel087-kt/out/trunc`.
- Not ported: `trunc-1903.R` and `trunc-rv-1903.R` (#1903 was "ALREADY
  MATCHED"; Stan compile; the b223 arm needs brms 2.23.0 ahead of
  uplib-r87), `trunc-brms-warn.R`, `trunc-lbfrac.R`, the suite drivers.
  Every b223 arm is skipped.

## ordbeta

Lane records: `dev/ordbeta-findings.md` (F), `dev/reviews/2026-12-03-ordbeta.md`
(R), `dev/reviews/2026-12-03-ordbeta-fix.md` (X), release-tree copies.
Lane logs: `C:/Users/adf44/source/r/frmtmb-wt-ordbeta/dev/reviews/ordbeta-rv-out/<x>.txt`
and `.../frmtmb-wt-ordbeta/dev/ordbeta-out/probe5.txt`; a citation
`l.txt:31` is a line of that log. Every number is from the lane build
(`wt-ordbeta-lib`, frmtmb 0.86.0 + lane ordbeta) [lane build]: rellib-r26
numbers may move by the merge. All scripts have one arm (no base arm).
Each prints the lane's `lib:` line, then the `KT header` line; both must
show `rellib-r26` for frmtmb and brms 2.24.0 from `uplib-r87`.

"Exact-proof warning cases": since fix round 2 the no-0/no-1 warning
fires only on an exact direction of rise (F:237-260, X:125-181), and the
review's round-2 check confirmed each warning it could build by a profile
(R:313-369). Probes K and L hold those cases.

### ordbeta-rvc (about 3 min) [REQUIRED]

`Rscript dev/rel087-kt/ordbeta-ordbeta-rv-c.R`. Censored
`mixture(ordbeta, gaussian)` with `cens(cen, y2)` against a direct sum.
Read the line (`c.txt:13`):

    logLik frmtmb -201.8349159010 direct -201.8349159010 rel 3.94e-14

R:100-106: "frmtmb logLik -201.8349159010 ... a relative difference of
3.9e-14". Also `c.txt:28`: `right-censored at 1: model P(Y > 1) =
0.02869882 (ordbeta atom at 1 not counted)`; `fitted vs epred formula max
rel: 8.069624e-16` (line 39). Logged on the lane's first build (2026-12-03
22:38), before fix rounds 1 and 2; those rounds changed the fit-end check
and `var_fn`, not the censored likelihood, so the logLik should hold.
Section 3 runs `frm_sample()`, which compiles a Stan model if
`dev/stan-cache` lacks it. [lane build]

### ordbeta-rvk (about 3 min) [REQUIRED]

`Rscript dev/rel087-kt/ordbeta-ordbeta-rv-k.R`. Probe K: no row at 0,
`bf(y ~ x, kappa ~ 1 + (1 | g))`, log link, seeds 31 and 32. Each fit has a
finite maximum (the profile falls beyond the estimate), so the build must
NOT warn. Read per seed `ordbeta warning: ...`, `free fit: xi ...,
logLik ...` and the `xi held` lines.
- Expected now: `ordbeta warning: FALSE` for both seeds (X:154-156 "both
  failed before the fix"; R:334-336 "no ordbeta warning").
- The lane's log (`k.txt`, fix round 1 build, 23:57) shows `ordbeta
  warning: TRUE` on both; that is the false positive fixed in round 2.
- The profile numbers do not depend on the check and should hold
  (`k.txt:5,12-14`, R:207-210): seed 31 `free fit: xi -61.167 (SE
  224.778), logLik -169.7392`, `xi held -96: logLik -169.7441`, `-192:
  -169.7566`, `-384: -169.7657`. Seed 32 (`k.txt:18,26-27`, R:211-213):
  `free fit: xi -20.188 (SE 22.748), logLik -64.6218`, `-192: logLik
  -64.9237`, `-384: logLik -64.9600`.

[lane build, fix round 1]

### ordbeta-rvl (about 4 min) [REQUIRED]

`Rscript dev/rel087-kt/ordbeta-ordbeta-rv-l.R`. Probe L, round 2 (the
build that shipped). Read sections 1 to 5 (`l.txt`):
- 1, probe K seeds 31 and 32: `ordbeta warning: FALSE ; other warnings: 0`
  on both (`l.txt:5,7`; R:334-336).
- 2, priors with no row at 1 (R:337-340): class kappa `FALSE`; Intercept of
  kappa `FALSE`; bound only `ub = 3` `TRUE ; other warnings: 1`, kappa `3`,
  SE `NaN` (the LOW finding, R:318-329); prior on mu's slope only (absent
  case) `TRUE` (`l.txt:11-19`).
- 3, no 1, `kappa ~ 1 + (1 | g)` under log: `ordbeta warning: TRUE`;
  profile `-259.3784`, `-237.8725`, `-230.5924`, `-230.5923`
  (`l.txt:22-26`; R:355-359).
- 4, no 0, identity xi and kappa, `kappa ~ 1 + (1 | g) + offset(o)`:
  `ordbeta warning: TRUE`; profile `xi held -6: -610.2960`, `-12:
  -606.1001`, `-24, -48, -96: -606.0897` (`l.txt:30-35`; R:348-354). Same
  data, log kappa: `FALSE`; log kappa `~ s(x)`: `FALSE`. lp_plain: `kappa ~
  1 : TRUE`, `(1 | g) : FALSE`, `offset(o) : FALSE`, `s(x) : FALSE`, `0 + g :
  TRUE` (`l.txt:37-45`; R:340-347).
- 5, row groups: `-0 and 0: new same group TRUE ; old same group FALSE`;
  three lines `random 1e4 x 3: groups new 216 old 216 ; old on (M + 0) 216
  ; new == old on M + 0: TRUE` (`l.txt:58-61`; R:360-369).
- Section 6 prints `0 s` timings by a timer defect (R:381-382); ignore it
  (probe M has the timings).

[lane build]

### ordbeta-rvm (about 1 min) [optional]

`Rscript dev/rel087-kt/ordbeta-ordbeta-rv-m.R`. Timing at n = 1e5, the
minimum of 3 runs (`m.txt:2-6`; R:372-379 table): `xi_falls, log kappa ~ 0
+ f (50), xi ~ 1: 0.59 s`, `log1p xi: 0.7 s`, `kappa ~ 1 + x1 + x2: 0.03
s`, `rising, ~ 0 + f (50): 0.14 s`, `row groups, 1e5 x 50: 0.68 s`; then
`resolved entries: 0` (`m.txt:10`; R:323). Times are machine-load
dependent (X:195: the control read 0.78 and 1.49); the record's claim
is "under 1 s". [lane build]

### ordbeta-probe5 (about 1 min) [optional]

`Rscript dev/rel087-kt/ordbeta-ordbeta-probe5.R` (needs Rmpfr). Accuracy
against brms 2.24.0 and 200-bit, seed 101, 2000 rows per link. F:72-90
table; log `probe5.txt:6-15`:

    logit         finite in both: 2000; differ by more than 1e-10: 0
    probit        finite in both: 1989; differ by more than 1e-10: 39
      error against 200-bit: frmtmb max 3.03e-16, brms max 0.00273; frmtmb closer on 39 of 39
      brms -Inf, frmtmb finite, mu inside (0, 1): 6 rows; frmtmb error against 200-bit max 1.98e-16
    probit_approx finite in both: 1971; differ by more than 1e-10: 56
      error against 200-bit: frmtmb max 2.21e-16, brms max 0.00157; frmtmb closer on 56 of 56
      brms -Inf, frmtmb finite, mu inside (0, 1): 16 rows; frmtmb error against 200-bit max 5.19e-08
    cloglog       finite in both: 1810; differ by more than 1e-10: 1
      error against 200-bit: frmtmb max 1.91e-16, brms max 3.44e-10; frmtmb closer on 1 of 1
    cauchit       finite in both: 2000; differ by more than 1e-10: 0

F:87-90: the 5.19e-08 rows were "measured before `p = mu` replaced
`exp(log(mu))` and are not rerun", so that one number may now be smaller.
[lane build, first build, 2026-12-03 14:49]

### ordbeta-rvi (about 6 min) [optional]

`Rscript dev/rel087-kt/ordbeta-ordbeta-rv-i.R`. Probe I (fix round 1).
Section 3, the no-1 design table, should hold (R:243-257; `i.txt:43-60`):
`kappa ~ 0 + x + x2` FALSE; `0 + f:xp` TRUE; `0 + f:x` FALSE; `1 +
offset(off)` TRUE; `0 + x + offset(off)` FALSE; `0 + xp + x` TRUE; zero
weight on `xp > 1` rows, `kappa ~ 0 + x` TRUE with `kappa_x -136.1031`,
SE `NaN`, `logLik -67.52258441`. Section 4 (old condition): `ordbeta
warning: FALSE`, `logLik -208.0391949`, `xi held -10: -208.1072`, `-40:
-209.0954`, `-160: -209.4228` (`i.txt:65-73`; R:259-264). Changed by
design in round 2: section 1 (`kappa ~ 1 + (1 | g)`, log, no 0) now
`FALSE`, and both priors of section 2 now `FALSE` (X:125-181). Section 5
timings are the pre-round-2 check (`46.83 s` for 3 calls); round 2's
row-group codes cut them (X:183-196), so expect far less; the whole fit,
`218.02 s` in the lane, dominates the runtime. [lane build, fix round 1]

### Copied and edited (ordbeta)

From the release tree's `dev/reviews/ordbeta-rv-{c,i,k,l,m}.R` and
`dev/ordbeta-probe5.R` (each equal byte for byte to the lane tree's), LF
kept:
- `.libPaths()`: `wt-ordbeta-lib` became `C:/Users/adf44/source/r/rellib-r26`
  and the `rellib-r25` entry was removed, so each reads `c(rellib-r26,
  uplib-r87, user library)`.
- One `cat("KT header frmtmb", ...)` line added after the `lib:` line.
- No script writes a file; output is stdout only. The lane's runner
  `dev/ordbeta-rs.sh` (cd to the lane tree, lane stan cache) is not used;
  the queue's environment replaces it.
- Not ported: `ordbeta-brmsfit.R` (rstan fit, about 3 min, a brms
  comparison and not a key table here), `ordbeta-runrows.R` (gated
  test rows, covered by the release's gated suite), `-spike.R` (run
  before the weights edit), `-timing.R` (holds the old code in-process;
  rv-m gives the current timings), `-probe10.R` (base R only), rv-a, rv-b,
  rv-d to rv-h, rv-j (first-review probes; rv-b and rv-i parts changed by
  design).

## cox

Lane records: `dev/cox-findings.md` (F), `dev/reviews/2026-12-03-cox.md`
(R), `dev/reviews/2026-12-03-cox-fix.md` (X), release-tree copies (each
equal to the lane tree's). Lane logs are in the lane tree,
`C:/Users/adf44/source/r/frmtmb-wt-cox/dev/cox-out/` and
`.../frmtmb-wt-cox/dev/reviews/`; a log citation `probe-basis-after.txt:46`
is a line of that log. Every after arm number is from the lane build
(`wt-cox-lib`, frmtmb 0.86.0 + lane cox) [lane build]: rellib-r26 numbers
may move by the merge. Every before arm reads rellib-r25, the same build
as the lane's before arm, so a before arm should reproduce its log
exactly. The lane ran every item with `FRMTMB_BRMS_FIT_TESTS=true`
(`dev/cox-rt.sh`); only the two `test_file()` items read it, and the queue
passes it to them. The `b223` arm of `cox-probe-basis.R` (brms 2.23.0) is
not ported.

Every item prints the lane's `lib:` line; the after arms must show
`rellib-r26` for frmtmb, frmtmb.survival and frmtmb.eam, and brms 2.24.0
from `uplib-r87`; the before arms `rellib-r25`.

### cox-basis-after, cox-basis-before (about 2 min each) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-probe-basis.R after|before`. Per design
(`== <design>: n=... events=...`), read `knots rel diff`, then `Zbhaz ...
in eps*max|ref| units` and `Zcbhaz ...`. F:74-90 table (knots,
Zbhaz, Zcbhaz), for example F:77 `| bhaz18 df6 | 146/200 | 0.0729,
1.92e+14, 1.77e+14 | 0, 1.85, 2.5 |` and F:84 `| beyond df8 (brms's test
data) | 80/100 | 109, 1.48e+15, 4.42e+15 | 0, 1.11, 3.5 |`. After: knots
rel diff 0 on all 14 table rows. Log lines, after
(`probe-basis-after.txt:44-49`):

    == beyond df8: n=100 events=80
      brms knots: 0.1263788 0.6396958 1.002416 1.844067 | boundary: 0 1020
      frm  knots: 0.1263788 0.6396958 1.002416 1.844067 | boundary: 0 1020
      knots rel diff 0, boundary rel diff 0
      Zbhaz max abs diff 7.11e-15, in eps*max|ref| units 1.11
      Zcbhaz max abs diff 7.77e-16, in eps*max|ref| units 3.5

Two designs differ by construction (F:97-106):
`bhaz18 bk range` (knots rel diff 0.00953, log line 81) and `mixed cens`
(boundary rel diff 0.471, log line 99). Before: F:92-93 "beyond df8 put a
knot at 203.4597". [lane build] for after, logged 2026-12-03 14:40, before fix round 1 changed the quantile rule (X:7-27); the fix round put these designs in `test-cox-bhaz.R`, "all within 4 eps on the knots and 16 eps on `Zbhaz` and `Zcbhaz`" (X:34-35). rellib-r25 for before.

### cox-ties2sorted-new, cox-ties2sorted-old (about 1 min each) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-probe-ties2-sorted.R new|old`. Read the
`designs 4000, ...` line. X:23-27:
- new (`ties2-sorted-new.txt:3`): `designs 4000, splines2 warns 2431,
  frmtmb warns 2431, knots not identical 0, branch differs 0`.
- old (`ties2-sorted-old.txt:13`): `designs 4000, splines2 warns 2431,
  frmtmb warns 2480, knots not identical 130, branch differs 49`, after
  five `seed ...` detail pairs (seed 79 first: splines2 `3.5999999999999996
  3.6000000000000001 5.4000000000000004 6.4000000000000004`).

The old arm runs a rule held in the script, so it does not depend on the
build except through splines2. [lane build] for new.

### cox-rvties2 (about 1 min) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-rv-ties2.R`. X:17-21
(`rv-ties2-after.txt:2`): `designs 4000, splines2 warns 2431, frmtmb warns
2431, knots not identical 32, branch differs 0`. The 32 differ in order
only (this script compares splines2's unsorted knots). [lane build]

### cox-rvfixties (about 1 min) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-rv-fix-ties.R`. Three lines
(`cox-rv-fix-ties.txt:2-4`), R:239-244 and R:253-262:

    seeds 1..4000, given lower knot FALSE: designs 4000, splines2 spaces 2431, ulp pairs kept 49, knots not identical (sorted) 0, branch differs 0
    seeds 4001..8000, given lower knot FALSE: designs 4000, splines2 spaces 2448, ulp pairs kept 42, knots not identical (sorted) 0, branch differs 0
    seeds 1..2000, given lower knot TRUE: designs 2000, splines2 spaces 1396, ulp pairs kept 15, knots not identical (sorted) 4, branch differs 4

The third line's 4 of 2000 is the LOW, no-action finding (R:253-262):
frmtmb refuses those boundary knots. [lane build]

### cox-rvfixrefit-after, cox-rvfixrefit-before (about 1 min each) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-rv-fix-refit.R after|before`. R:276-297.
- Six non-aterm families (gaussian `(1 | g)`, poisson offset, gaussian
  `cens()`, gaussian `weights()`, `wiener()`, `wiener()` intervals): log
  lines 2 to 14 identical in the two arms (R:280-287), for example
  `gaussian refit: warnings 0 | logLik -295.434159539 | fixef 0.784623649
  0.448670821 -0.0143070218`.
- after (`cox-rv-fix-refit-after.txt:16-18`): `cox refit: warnings 0 |
  logLik -131.711823376 | fixef 1.97148637 0.122790927`; `cox fresh, fit's
  knots: ... logLik -131.711823376 | fixef 1.97148801 0.122790269`; `cox
  refit vs fresh: Zbhaz identical TRUE, Zcbhaz identical TRUE,
  |dlogLik|/|logLik| 1.34e-12` (R:291-293). Line 19: `cox refit past upper
  knot: ERROR refit(): the new response has 1 time(s) that ...`.
- before (`cox-rv-fix-refit-before.txt:16`): `cox refit: warnings 0 |
  logLik -127.93355352 | fixef 2.69797061 0.512531173` (R:297).

[lane build] for after; rellib-r25 for before. The lane's after arm read
frmtmb.eam from rellib-r25; here it reads rellib-r26 (same eam code per
R:276-278).

### cox-rvfixgddm-after, cox-rvfixgddm-before (about 1 min each) [REQUIRED]

`FRMTMB_BRMS_FIT_TESTS=true Rscript dev/rel087-kt/cox-cox-rv-fix-gddm.R
after|before`; runs the release tree's
`extensions/frmtmb.eam/tests/testthat/test-gddm-refit.R` (equal to the
lane's). Read the `RESULT` line. R:301-307, X:195-198:
- after: `RESULT pass=4 fail=0 err=0 skip=0 warn=0`.
- before: `[ FAIL 2 | WARN 0 | SKIP 0 | PASS 2 ]`, `Actual comparison:
  5.177642689 >= 0.000000002` (`cox-rv-fix-gddm-before.txt:4,9`). The
  before arm writes `_problems/test-gddm-refit-23.R` and `-25.R` beside the
  test file (gitignored).

[lane build] for after; rellib-r25 for before.

### cox-eamrefit-after, cox-eamrefit-before (about 2 min each) [REQUIRED]

`Rscript dev/rel087-kt/cox-cox-probe-eamrefit.R after|before`. X:90-95
table:
- after (`probe-eamrefit-after.txt:2-5`): `gddm: refit logLik -24.20692637,
  fresh fit logLik -24.20692637, diff 1.93e-12`; `refit's .gddm$i1 equals
  the fit's: FALSE ; equals the fresh fit's: TRUE`; `wiener interval: ...
  diff 8.87e-12`; `refit's cens_ylo equals the new response: TRUE`.
- before (`probe-eamrefit-before.txt:2-5`): `gddm: refit logLik
  -19.02928368, fresh fit logLik -24.20692637, diff 5.18`; `wiener
  interval: ... diff 8.92e-12`; `cens_ylo equals the new response: FALSE`.

[lane build] for after; rellib-r25 for before.

### cox-loglik-after, cox-loglik-before (about 1 min each) [optional]

`Rscript dev/rel087-kt/cox-cox-probe-loglik.R after|before`. Reads the
lane's brms 2.24.0 fits READ-ONLY from
`C:/Users/adf44/source/r/frmtmb-wt-cox/dev/cox-out/brmsfit-{heavy,beyond}.rds`
(both exist, so no Stan fit and no write). Read `total log lik over 50
draws: max |frm - brms| ..., ratio to max |brms| ...`. F:117-129: F:128
`| heavy (30 events of 200) | 5.68e-14, 7.79e-16 | 7.87, 0.108 |`, F:129
`| beyond (80 of 100) | 1.42e-13, 5.79e-16 | 58.9, 0.24 |` (after, then
before). Also `brms log_lik(newdata = rows 1:10) vs columns 1:10: 0` in
both. [lane build] for after.

### cox-oldruletest (about 1 min) [optional]

`FRMTMB_BRMS_FIT_TESTS=true Rscript dev/rel087-kt/cox-cox-probe-oldrule-test.R`:
the release tree's `test-cox-bhaz.R` test "the default knots are
splines2's on non-dyadic ties" with the first build's rule put ahead of
the namespace. X:42-46, R:250-252: `RESULT pass=80 fail=7 err=0`, with 7
`DETAIL FAIL` lines (`oldrule-test.txt`), the first `actual: 2.9 5.7 |
expected: 1.7 1.7 | tied3`. The count depends on the test file: if the
merge changed that test in `test-cox-bhaz.R`, the count can move.
[lane build]

### cox-rvbasis (about 2 min) [optional]

`Rscript dev/rel087-kt/cox-cox-rv-basis.R`. R:165-188 table, "Knots
identical, boundary identical, Zbhaz / Zcbhaz within the eps multiples
shown", for example `| n = 1e5, df 9 (brms 3.5 s, frmtmb 1.9 s) | 2.3, 4
|`. Measured on the lane's FIRST build, before fix round 1 changed the
knot rule (X:7-27); a design whose tied quantiles take splines2's ulp
branch may now differ from the table. [lane build, pre-fix]

### Copied and edited (cox)

From the release tree's `dev/` and `dev/reviews/` (each equal byte for
byte to the lane tree's file), LF kept:
- All ten: `LIB` (or the literal first entry) `wt-cox-lib` became
  `C:/Users/adf44/source/r/rellib-r26`; after arm `c(LIB, UP, REL, USR)`
  became `c(LIB, UP, USR)`; before arm `c(UP, REL, USR)` became
  `c(REL, UP, USR)` (rellib-r25 first). `cox-probe-oldrule-test.R`: the
  `rellib-r25` line of its literal `.libPaths()` removed.
- `cox-rv-fix-gddm.R`: the test file path `frmtmb-wt-cox` became
  `frmtmb-wt-rel087`.
- `cox-probe-loglik.R`: the brmsfit cache `dev/cox-out` became the lane
  tree's absolute `.../frmtmb-wt-cox/dev/cox-out` (read only).
- One `cat("KT header frmtmb", ...)` line added after the `lib:` line in
  seven scripts. Not added in `cox-probe-basis.R`, `cox-probe-loglik.R`
  and `cox-rv-basis.R`, which already print frmtmb's and brms's version
  and library.
- Not ported: the `b223` arm (brms 2.23.0), `cox-probe-newdata.R`,
  `-newcens.R`, the suite drivers (`cox-driver2.sh`, `-driver3.sh`).

## gpby

Records: `dev/reviews/2026-12-03-gpby-fix.md` (X), `dev/reviews/2026-12-03-gpby.md`
(R), `dev/gpby-findings.md` (F), release-tree copies (each equal to the lane
tree's file). Lane logs: `C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/gpby-r87-out/`
(read only; gitignored, not in the release tree).

Builds. Every "after", "lane" and m3 number is from `wt-gpby-lib`, the fix
round 1 build (installed before 20:33 on 2026-12-03) [lane build]. The later
rename of `bk` to `cell` in `gp_marginal_joint()` (X:307-314) changed no
value. "before" numbers are from rellib-r25, the same build as here: they
should reproduce exactly.

Every frmtmb item prints its own `ARM ...` or `lib: ...` line, then `KT header
frmtmb <version> <path> brms <version> <path>`: frmtmb 0.87.0 at `rellib-r26`
(0.86.0 at `rellib-r25` for `gpby-ulp-before`), brms 2.24.0 at `uplib-r87`.
`gpby-mgsum` and `gpby-cost3sum` load no package and print no header.

The grid script `gpby-gpby-r87-mgrid.R` mocks `gp_marginal_joint()` (arm
`off`) and sets `gp_joint_steps` (arms m1, m3, m11) in the frmtmb namespace;
both are in the merged `R/gp-start.R` (:700, :740, default 3L).

### gpby-sanity-a, gpby-sanity-b (about 40 s each) [REQUIRED]

`Rscript dev/rel087-kt/gpby-gpby-r87-mgrid.R rv byiso 4 80 0` and `... rv pois2
4 80 0` (the lane's `mg-sanity-a.log`, `mg-sanity-b.log`). Five `MG` rows each.

- sanity-a, the H1 row `MG rv byiso mix 80 4`: `off -120.849961 c0
  [frmtmb_gp_white]`, `m1 -120.849961 c0 [frmtmb_gp_white]`, `m3 -73.982844
  c0 []`, `m11 -73.982844 c0 []` (X:34-38; log `mg-sanity-a.log:2`).
- sanity-b, the M1 row `MG rv pois2 wig 80 4`: `-195.682961` on every arm
  (X:194, X:154).

[lane build for m1, m3, m11; `off` is the base start, so it should equal the
0.86.0 value on any build]

### gpby-mgrid-rv-a, -rv-b, -lane, -n160 (about 86 min together) [REQUIRED, long, last]

The four parts of `dev/gpby-r87-mgrid-driver.sh`, one at a time, same
arguments:

| item | arguments | `MG` rows | lane time |
|---|---|---|---|
| gpby-mgrid-rv-a | `rv by3,by3u,byhn,bymix,byiso,zby 1:4 "c(40, 80)" 1` | 240 | 21.4 min (20:33:59 to 20:55:21) |
| gpby-mgrid-rv-b | `rv pois2,binby,bernby,pby3,gamby 1:4 "c(40, 80)" 1` | 200 | 28.1 min (20:33:59 to 21:02:03) |
| gpby-mgrid-lane | `lane byc,by,twoc,two,byp 1:4 "c(40, 80)" 0` | 200 | 20.9 min (to 21:22:54) |
| gpby-mgrid-n160 | `lane byc,twoc 1:2 160 1` | 20 | 16.1 min (to 21:39:02) |

Times from `mg-driver.log` and the `EXIT` lines of the lane logs; the lane
ran chain A (rv-a) beside chain B (the other three). Each log ends `MG DONE`;
0 `ERROR` arms (X:51).

Rows to check in the logs (X:149-154, R:229-236; times cut):

    MG rv by3 two 80 1 | off -33.665532 c0[] | m1 -33.665532 c0[] | m3 -25.826499 c0[] | m11 -25.826499 c0[] | ref -25.826499
    MG rv byiso mix 80 1 | off -145.458769 c0[] | m1 -145.458769 c0[] | m3 -73.480868 c0[] | m11 -73.480868 c0[] | ref -73.480868
    MG rv byiso wig 40 1 | off -49.878916 c0[] | m1 -49.878916 c0[] | m3 -49.878916 c0[] | m11 -49.071706 c0[frmtmb_gp_white] | ref -42.745665
    MG rv byiso wig 80 1 | off -91.045389 c0[] | m1 -91.045389 c0[] | m3 -85.700394 c0[] | m11 -74.567846 c0[] | ref -74.567846

The 14 rows whose warnings or code change at m3 are listed at X:226-239.

[lane build]

### gpby-mgsum (under 1 min) [REQUIRED, after the four grid parts]

`Rscript dev/rel087-kt/gpby-gpby-r87-mgsum.R <the four grid outputs>`. The copy
reads the base build's logs READ-ONLY from the lane tree:
`frmtmb-wt-gpby/dev/reviews/gpby-rv-out/grid-g1-before.log`, `grid-g2-before.log`
and `frmtmb-wt-gpby/dev/gpby-r87-out/scope-g1-before.log` (BASECHECK, and the
lane set's base values), and `scope-g1-after.log` (references only: the best
of 10 theta starts per lane row, which enter `best`).

Read (X:73, X:138-145; lane `mg-sum.txt:2, 67-70, 119-122`):

    BASECHECK off equals the base build's own log on 620 of 620 rows
    SUM ALL          off rows 660 | short 151 silent 139 worst 147.042 | up   0 down  0 | warn/code changed   0 (not up  0) | warned->none not up 0 | wall 711.4 ratio 1.000
    SUM ALL          m1  rows 660 | short  88 silent  78 worst  83.166 | up  66 down  0 | warn/code changed  14 (not up  0) | warned->none not up 0 | wall 904.3 ratio 1.271
    SUM ALL          m3  rows 660 | short  70 silent  62 worst  25.897 | up  88 down  0 | warn/code changed  14 (not up  0) | warned->none not up 0 | wall 972.1 ratio 1.366
    SUM ALL          m11 rows 660 | short  46 silent  38 worst  14.067 | up 112 down  0 | warn/code changed  19 (not up  0) | warned->none not up 0 | wall 1329.2 ratio 1.869
    SILENT off | > 1: 103 | > 5: 69 | > 10: 45 | > 20: 26 | worst 147.042
    SILENT m1  | > 1: 48 | > 5: 27 | > 10: 12 | > 20: 6 | worst 83.166
    SILENT m3  | > 1: 36 | > 5: 17 | > 10: 6 | > 20: 2 | worst 25.897
    SILENT m11 | > 1: 14 | > 5: 6 | > 10: 1 | > 20: 0 | worst 14.067

- The NEWS numbers (X:202-207, X:164-166): silent short fits 139 on the
  base start and 62 at m3 (the default), worst 147.04 and 25.90 (25.9 nats);
  88 up, none down ("down 0" on every SUM line).
- 62 `SHORTM3` lines; by class `byiso` 13, `pby3` 13, `bymix` 9, `zby` 6,
  `gamby` 5, `bernby` 3, `byp` 3, `byc` 2, `by` 2, `by3u` 2, `pois2` 2,
  `by3` 1, `binby` 1 (X:179-183).
- Lane item grid at m3 (X:76, X:80): `SUM lane:by m3 rows 40 | short 2 silent
  2 worst 7.303 | up 5 down 0` and `SUM lane:byc m3 rows 50 | short 2 silent
  2 worst 4.092 | up 16 down 0` (50 rows: n 40 and 80 plus n 160).
- No `BASEDIFF` line. A `BASEDIFF` line means the merged build's base start
  (`off`) moved from 0.86.0 on that row: a merge effect, not a gpby one.
- Cost rows: the `wall` and `ratio` columns. The lane's ratios 1.271 (m1),
  1.366 (m3), 1.869 (m11) overall; per class at m3 the highest are 1.583
  (`by3u`), 1.551 (`byc`), 1.548 (`byiso`), 1.520 (`pby3`), 1.513 (`by3`)
  (X:167-172). Each arm ran once per row in rotated order; the lane ran
  two processes at once on a shared machine, so the ratios here (one
  process) can differ by noise of the order of 0.05 per class. The counts
  (short, silent, worst, up, down) must not depend on timing.

[lane build; the base logs are rellib-r25]

### gpby-ulp-after, gpby-ulp-before (under 1 min each) [optional]

`Rscript dev/rel087-kt/gpby-gpby-r87-ulp.R after|before`. The assertion of
the test "the levels of gp(x, by = f) find their length scales together"
(release tree `tests/testthat/test-gp-by.R`, equal to the lane's) on
`y * (1 + 2e-15 k)`, k 0 to 20. Read the last line:

- after: `ULPSUM after pass 21 of 21` (X:301-302; lane
  `fix1-ulp-after.log`, the m3 build).
- before: `ULPSUM before pass 0 of 21` (F:285, "gap
  6.928e+01 on every k"; lane `ulp-before.log`, rellib-r25).

[after: lane build; before: rellib-r25]

### gpby-cost3-gamma, gpby-cost3sum (about 7 min, then under 1 min) [optional]

`env GPBY_ARM=after Rscript dev/rel087-kt/gpby-gpby-r87-cost3.R gamma 1:4
"c(40, 80)"`, then `Rscript dev/rel087-kt/gpby-gpby-r87-cost3sum.R
dev/rel087-kt/out/gpby-cost3-gamma.txt`. Item 3 of the lane: the cost of the
gp() profile start off the gaussian (code unchanged by the lane). The script
stops at once if `gp_profile_relin()` no longer holds `150L` (it does:
`R/gp-start.R:1710`). Read (F:321-323):

    GAMMASUM n all rows 40 | wall real 116.85 off 33.51 ratio 3.487 | prof 81.64 (0.699 of real) | ladders 43 steps 370 evals 4628: first steps 1866, later 2762, down past 6th 534 | rows moved 3 (real above off by 1e-3)

The counts (ladders, steps, evals, rows moved) must reproduce; the walls
are machine-dependent. The lane log (`cost3-gamma.log`, ended 15:25:16) sums to 380 s of fit wall over the four arms.

[lane build, pre-fix-round; the code it measures did not change]

### gpby: copied and edited

- `gpby-gpby-r87-mgrid.R`: `.libPaths()` is rellib-r26, uplib-r87, user
  library (`wt-gpby-lib` became rellib-r26, the rellib-r25 line was
  deleted); KT header added (the script's `ARM mgrid` line printed no brms
  path).
- `gpby-gpby-r87-ulp.R`: after = rellib-r26, uplib-r87; before =
  rellib-r25, uplib-r87; then the user library. KT header added.
- `gpby-gpby-r87-cost3.R`: `GPBY_ARM=after` gives rellib-r26, otherwise
  rellib-r25; then uplib-r87, the user library. KT header added.
- `gpby-gpby-r87-mgsum.R`: the four base and reference log paths are the
  lane tree's (read only).
- `gpby-gpby-r87-cost3sum.R`: copied unchanged.
- Not copied: the drivers (`gpby-r87-mgrid-driver.sh`, `gpby-r87-run.sh`);
  the queue calls their Rscript lines one at a time. The run wrapper's
  `EXIT <code> <time>` line is replaced by the queue's `ITEM` line.
- Not ported: the reviewer's short check (`gpby-rv-sc2.R`, `gpby-rv-sccmp.sh`;
  the grid's m3 column on the merged build covers its 440 rows, and its
  arguments are not on record), #1979 parity (`gpby-r87-pred2.R`, ends EXIT 1
  by design; its brms223 arm needs brms 2.23.0), the superseded tables (digest
  section 6 e), and the suites.
