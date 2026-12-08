# Key-table reruns for frmtmb 0.88.0: what each item should show

This page is a reference for the person who reads the queue logs. It gives,
per item of `dev/rel088-kt/run-queue.sh`, the copy and how it runs, the lines
to read, the numbers that the lane's last record states with the record line
that holds them, the approximate runtime, and the build the number came from.

Sources: the digests `dev/rel088-log/digest-<lane>.md` (sections 3 and 6),
checked against the lane records, which win where they differ:
`dev/<lane>-findings.md` (latest sections) and
`dev/reviews/2026-12-06-<lane>*.md`. The release tree's copies of these
files are equal to the lane trees' files (checked with `cmp`). A citation
`gpdraw-findings.md:744` is a line of `dev/gpdraw-findings.md`. A log
citation is a line of the lane's own log in
`C:/Users/adf44/source/r/frmtmb-wt-<lane>/dev/...` (gitignored; read only).

## Builds

- Every "after", "lane", "lib" and "new" arm reads
  `.libPaths(c(rellib-r28, user library))`: frmtmb 0.88.0, the merge of the
  ten lanes (`rellib-r28/frmtmb/DESCRIPTION` says 0.88.0, built 2026-12-07
  07:06 UTC).
- Every "base", "before" and "old" arm reads
  `.libPaths(c(rellib-r27, user library))`: frmtmb 0.87.1.
- brms 2.24.0 and mice 3.20.0 come from the user library on both arms.
  There is no uplib.
- **[lane build]** marks a number measured on the lane's own library
  (`wt-<lane>-lib`, frmtmb 0.87.1 plus one lane, with rellib-r27 behind
  it). On rellib-r28 the other nine lanes are present too, so such a number
  can move by the merge. A "before" or "base" number is from rellib-r27,
  the same build as here, and should reproduce exactly (timings excepted).
- Two arms are injections into the merged build, as the lanes ran them:
  gpjoint's "off" arm (0.87.1's three marginal functions, from the lane's
  `gp-start-base.R`) and gpjoint-boot's "old" arm (0.87.1's `refit()`
  without `gp_relin`). Their reference numbers are [lane build].

No header line was added to any copy (the copies differ from the
originals by library lines and paths only). Each script's own first line
names the build: `lib: <path> <version>`, `ARM ... | frmtmb <version> at
<path>`, `arm <arm> frmtmb <version> lib: <path>` or `arm: <arm> | brms
<version> | frmtmb <version> (<path>)`. Check: frmtmb 0.88.0 at
`.../rellib-r28/frmtmb` on new arms, 0.87.1 at `.../rellib-r27/frmtmb` on
base arms. Items that print no build line: `gpjoint-sum*`,
`gpjoint-check*`, `compoisk-acc2`, `compoisk-costtab`,
`slopes2-mssum-*`, `slopes2-mscostsum`, `nlpole2-accsum`, and
`parity4-brmsbf*` (brms only).

Note: the outputs already in `out/` (`parity4-rv-gp.txt`,
`silent3-alias-perturb.txt`, 2026-12-06 21:22) print `rellib-r28 frmtmb
0.87.1`: they ran on rellib-r28 before its rebuild of 2026-12-07 02:07.

## Run it

```sh
bash dev/rel088-kt/run-queue.sh > dev/rel088-kt/out/driver.txt 2>&1
```

One R process at a time; each item's stdout and stderr go to
`dev/rel088-kt/out/<item>.txt`, and `dev/rel088-kt/out/queue.txt` gets one
line `ITEM <item> exit <code> <end time> <seconds>s` per item and the last
line `KT END <date>`. Files the scripts or the driver write:
`out/gpdraw/alloc-merged.rds`, `out/compoisk/acc-{after,before}.rds`,
`out/compoisk/cost2-{a,b}.txt`, `out/parity4/cdf-xbeta*.rds`,
`out/slopes2/*.tsv`, `out/nlpole2/<set>-<arm>/<file>`. To run a subset,
give item names or quoted patterns, for example
`bash dev/rel088-kt/run-queue.sh 'seremeas-*' 'gpdraw-renA-*'`;
`KT_OPT=0` skips the optional items. A summary item needs the items it
reads (named per item).

There is no `KT_N`: two items at once is not trivially safe here (the
cost tables of compoisk and slopes2 and gpdraw's timing measure wall time,
and the lanes' own two-at-a-time runs already made their timings noisy),
so the queue runs one process at a time, as 0.87.0's did.

## Order and time

Runtimes are for one process, from the lane logs' times or mtimes; where a
lane ran two processes at once, its times are an upper bound.

| part | items | about |
|---|---|---|
| required, cheap: silent3 refusal (2), parity4 bf() (1) | 3 | 5 min |
| required, cheap: seremeas invariance and year design | 11 | 3 min |
| required, cheap: gpdraw sd ratios, allocation, time | 6 | 15 min |
| required, cheap: aldglobal2 skewed set, refused attempts | 4 | 9 min |
| required, cheap: compoisk accuracy | 3 | 4 min |
| required, cheap: nlpole2 sinh and ebound rows | 4 | 2 min |
| optional (gpdraw, gpjoint, nlpole2, compoisk, parity4, seremeas) | 18 | 42 min |
| required, long: compoisk cost table (36 runs) and summary | 37 | 40 min |
| required, long: parity4 CDF rows | 1 | 30 min |
| required, long: slopes2 short counts and cost | 9 | 15 min |
| required, long: nlpole2 survey (50 runs) and summary | 51 | 32 min |
| required, long: gpjoint grid (3 parts) and summaries | 7 | 40 min |

Total: 154 items, about 4 h 0 min, plus about 10 min of process start-up:
about 4 h 10 min. With `KT_OPT=0`: 136 items, about 3 h 25 min.

No item is expected to run more than 3 h, so no reduced variant is
queued. The longest single items: `parity4-rv-cdf` (29 min on the
review's run; the lane's own rerun under load took about a minute a block
of 120, about 2 h), `gpjoint-fgrid-b` (about 25 min), and the optional
`gpdraw-pois-ess-200` (22 min).

## Not ported

- port224's ledger count (run separately), silent3's alias sweep and
  seremeas's rv-2 (already run).
- Suites, sessions, OpenBLAS runs, R CMD checks and test files of every
  lane (not key tables), and the lanes' drivers: the queue calls their
  Rscript lines one at a time.
- Per lane, the rest are named at the end of the lane's section.

## silent3

Record: `silent3-findings.md:640-711` ("Refusal in marginaleffects (user
decision of 2026-12-06)"). This supersedes the digest's "once per call"
rows (4 `frmtmb_interop_mean_na` warnings, 245 before the dedupe): those
are `silent3-findings.md:612-638`, marked "superseded" there.

Copied and edited: `silent3-silent3-me-refuse.R` (from
`dev/silent3-me-refuse.R`): the after arm's library `wt-silent3-lib`
became rellib-r28 and rellib-r27 left that arm (`libs[-1]`); the before arm
is `c(rellib-r27, user)` as it was. It writes no file.

### silent3-me-refuse-after (about 1 min) [REQUIRED]

`Rscript dev/rel088-kt/silent3-silent3-me-refuse.R after`. Lognormal,
`sigma ~ 1 + (1 | g)`, seed 7102; six marginaleffects calls, vcov TRUE and
FALSE, on `nd` (a new level in row 1) and `nd2`.

Read the 24 lines after `lib:`. Expected (`silent3-findings.md:673-690`;
lane log `dev/silent3-me-refuse-after.log`):

- Every `nd` line (12): `ERROR [frmtmb_interop_mean_na,frmtmb_error,error,condition]
  Of the 3 rows marginaleffects predicts, 1 (row 1) has an infinite
  expected response: ...`, including `comparisons vcov FALSE nd`.
- The `nd2` lines, the same with vcov TRUE and FALSE:
  `predictions 1.952018379 2.784907775`, `avg_predictions 2.368463077`,
  `comparisons 0.938674981 1.339189877`, `avg_comparisons 1.138932429`,
  `slopes 0.7664258329 1.0934452691`, `avg_slopes 0.929935551`.
- `lib:` line: `marginaleffects 1.0.0`.

[lane build, on the build before the lane's last edit, which only
suppresses the precheck's own warnings (`silent3-findings.md:701-703`).]

### silent3-me-refuse-before (about 1 min) [REQUIRED]

`... silent3-silent3-me-refuse.R before`. Expected (record :681-683; log
`dev/silent3-me-refuse-before.log`): no ERROR line; `nd` rows give
`predictions 2.089685690 1.952018379 2.784907775`, `avg_predictions
2.275537281`, `comparisons 1.004875618 0.938674981 1.339189877`,
`avg_comparisons 1.094246826`, `slopes 0.8204784918 0.7664258329
1.0934452690`, `avg_slopes 0.8934498646`; the `nd2` lines identical to
the after arm's (record :684-690: "the 12 lines of the after log are
identical to the before log (diff empty)"). [rellib-r27: reproduce
exactly.]

Check: `diff <(grep ' nd2 ' out/silent3-me-refuse-after.txt) <(grep ' nd2 '
out/silent3-me-refuse-before.txt)` is empty.

Not ported: the alias sweep (already run), `silent3-rv-alias.R`,
`silent3-anova.R`, `silent3-softmax*.R`, `silent3-ssr.R`,
`silent3-mean.R`, the dedupe runs (superseded), the pins.

## parity4

Record: `parity4-findings.md:403-422` (item 7687), the review
`dev/reviews/2026-12-06-parity4.md:142-177`, digest section 6 a and b.

Copied and edited (from the release tree's `dev/` and `dev/reviews/`):

- `parity4-parity4-rv-brms.R`, `parity4-parity4-rv-osa.R`: lane arm
  `c(rellib-r28, user)`, base arm `c(rellib-r27, user)` (the lane library
  became rellib-r28 with an `else`). `rv-brms.R` reads the lane's 7701
  brms fit `dev/parity4-out/fsce-brms.rds` (gitignored) by absolute path in
  `frmtmb-wt-parity4`, read only.
- `parity4-parity4-rv-cdf.R`, `parity4-parity4-rv-blend.R`:
  `c(rellib-r28, user)`. `rv-cdf.R` writes its two rds files to
  `dev/rel088-kt/out/parity4/` (was `dev/reviews/parity4-rv-out/`).
  `rv-blend.R` reads lines `PB <-` to `relerr <-` of the release tree's
  `dev/reviews/parity4-rv-cdf.R` (no library line among them).
- `parity4-parity4-brmsbf.R`, `-brmsbf2.R`: unchanged copies (brms from
  the user library; no frmtmb).

### parity4-rv-brms-lane (about 3 min) [REQUIRED]

`Rscript dev/rel088-kt/parity4-parity4-rv-brms.R lane`. 25 `CASE` blocks
(brms 2.24.0 against frmtmb), then conditional_effects() displays, the
7701 fit, rhat() dots, a mixture stancode.

Read the `CASE` blocks: lines `brmsM:` against `frmM :` and the summary
`same def <T/F>, same msg <T/F>`.

```sh
grep -c "same msg TRUE" out/parity4-rv-brms-lane.txt
grep -B5 "same msg FALSE\|same def FALSE" out/parity4-rv-brms-lane.txt
```

Expected after the fix (record :410-419; no post-fix run of this script is
on record): every `brmsM` equals its `frmM`. In particular
`bf(y ~ x, sigma ~ z, sigma ~ w, sigma ~ v)` and `bf(bf(y ~ x, sigma ~ z),
sigma ~ w, sigma ~ v)` give "Replacing initial definitions of parameters
'sigma', 'sigma'" on both sides; `bf(bf(y ~ a, a ~ 1, nl = TRUE) + nlf(b ~
exp(a)), b ~ 1)` gives "... parameters 'b'" and `a=a ~ 1; b=b ~ 1` on
both. The digest expects definitions to agree except the two `nlf()`
inside `bf()` cases (`bf(y ~ a, a ~ 1, nlf(b ~ exp(a)), b ~ 1, nl = TRUE)`
and `bf(y ~ a * x, nlf(sigma ~ c0), ...)`), "Cannot interpret bf()
argument" on frmtmb's side. The pre-fix lane log
(`dev/parity4-out/rv-brms-lane.log`, 06:02, before the last `R/bf.R`
edit) had `same msg FALSE` on 5 cases and `same def FALSE` on 5, among
them `bf(y ~ x, sigma ~ z, sigma = 'nu')` (log :37-42) and `bf(y ~ a * x,
a ~ 1, nl = TRUE) + nlf(a ~ exp(b)) + lf(b ~ 1)` (log :97-102), which the
record does not discuss: report what they show.

The conditional_effects block: 7 `same: TRUE`; the 7701 fit: `matched rows
100 of 100`, `max |diff| / brms se 0.126` (pre-fix log :194-208).
[lane build, pre-fix.]

### parity4-rv-cdf (about 30 min) [REQUIRED, long]

`Rscript dev/rel088-kt/parity4-parity4-rv-cdf.R`. 120 `block` lines, then
the summaries. The reference is 384 bits (`PB <- 384` in the script; the
log's "against 512 bits" label and the script's header comment are
wrong; the review says 384, `dev/reviews/2026-12-06-parity4.md:145,161`).

Expected (review's run, log
`dev/reviews/parity4-rv-out/cdf.log`, on the build before the L7 fix;
review :145-172):

- xbeta: `points 1680  NaN 0`; per phi, column `worst`: 1e-3
  3.543821e-11, 0.5 9.306480e-12, 5 8.002958e-12, 300 2.007281e-13, 1e4
  8.986854e-13, 1e5 2.421259e-12; `count rel err > 1.4e-11: 52`.
- zoib: `points 504  NaN 0`; `max tF 3.15e-09 at mu 0.0001 phi 0.5 zoi
  0.999 coi 1e-10`; `count rel err > 1.4e-11: 53`.
- Tape gradients: `gradients 432  non-finite 0`, `max eF 6.1e-14`, `max eS
  6.02e-14`.
- Blend: `mu 0.5 phi 10000 kap 0.01: max rel F 1.2e-09 S 1.2e-09` (base
  code `log_ibeta_two()`); the other two rows near 1e-15.
- Kappa rows: the review's build printed `kappa 0 lF NaN ...` at q 0;
  after the L7 fix expect `lF -Inf` and `lS 0` there (digest 6 b; test
  "xbeta's CDF at 0 with kappa held at exactly 0 is the beta's").

[lane build, before the L7 fix; the merge does not touch these slots
beyond parity4's own code, so the numbers should hold.] Time: 05:29 to
05:58 on the review's run; about a minute a block under the round's load.

### Optional parity4 items

- `parity4-rv-brms-base` (about 3 min): rellib-r27. Expected
  (`dev/reviews/parity4-rv-out/brms-base.log`): 0.87.1's own messages;
  the repeated-parameter cases differ from brms (0.87.1 refused or kept
  the first). [rellib-r27: reproduce the review's log.]
- `parity4-rv-osa-lane` (under 1 min): `interval-censored mixture:
  logLik -98.3791334573, reference -98.3791334573, rel 7.66e-15`
  (`dev/reviews/parity4-rv-out/osa-lane.log`; review :174-176). [lane
  build]
- `parity4-rv-blend` (about 1 min): `lane max rel lF 1.2e-09 lS 1.2e-09
  ; R pbeta max rel lF 2.83e-13` and `Beta() cdf_log at the same z, max
  rel vs xbeta's: 2.28e-13` (`blend.log`). [lane build]
- `parity4-brmsbf` (under 1 min): five `MESSAGE: Replacing initial
  definitions of parameters 'sigma'` lines, each followed by the later
  definition (record :405-409). `parity4-brmsbf2`: `messages: 0`,
  `pforms: sigma -> sigma ~ x` (`dev/parity4-out/brmsbf2.log`). brms
  only: these do not depend on the build.

Not ported: `parity4-rv-gp.R` (already run), `parity4-xbfix.R`,
`parity4-theta.R`, `parity4-fsce.R` (brms sampling), `parity4-prof.R`
(reverted item), the test runs.

## seremeas

Record: `seremeas-findings.md:645-670` ("Final validation"), the guards
review `dev/reviews/2026-12-06-seremeas-guards.md:31-60`. Logs in
`dev/seremeas-fix3-out/` (the lane's `dev/seremeas-rvrun3.sh`, two at a
time) and the reviewer's `dev/reviews/seremeas-guards-out/`.

Copied and edited: `seremeas-seremeas-small2.R` (lane arm
`c(rellib-r28, user)`, base arm `c(rellib-r27, user)`; the second
rellib-r27 entry removed), `seremeas-seremeas-guards-inv.R`,
`-rv-6.R`, `-guards-g1.R` (the lane library became rellib-r28 with an
`else`). `-guards-g1.R` still names the lane tree's
`seremeas-guards-patch.R`, which it sources only with a `patch=`
argument; the queue gives none. No copy writes a file.

### seremeas-small2-* (about 10 s each) [REQUIRED]

Four items: `K2g0-s1`, `K2g1-s2`, `K3g0-s3`, `K3g1-s1` (args `lane K
group seed 0:19`). Each prints 20 `RESULT` and 20 `SEVALS` lines and no
summary. Read:

```sh
for f in out/seremeas-small2-*.txt; do
awk '/^SEVALS/{sub(/.*: /,""); for(i=1;i<=NF;i++){
       if(!(i in mx)||$i+0>mx[i])mx[i]=$i+0; if(!(i in mn)||$i+0<mn[i])mn[i]=$i+0}}
     /^RESULT/{n++; if($0~/lost \[\]/)l0++; if($0~/remeasured TRUE/)rm++}
     END{w=0; for(i in mx){r=mx[i]/mn[i]; if(r>w)w=r}
       printf "%s RESULT %d lost[] %d remeasured %d worst max/min %.6f\n",
              FILENAME, n, l0, rm, w}' $f; done
```

Expected (record :653-658; this awk on the lane logs gives exactly these):
0 lost and 20 remeasured on each; worst max/min 1.000177 (K2g0-s1),
1.000175 (K2g1-s2), 1.000131 (K3g0-s3), 1.000142 (K3g1-s1). [lane build]

### seremeas-inv-* (about 10 s each) [REQUIRED]

Three items (args `lane K grp deg seed 0:19`). Read the `MAXMIN` line.
Expected (record :659-661; logs `inv-*.log`): `worst 1.0001418`
(K3g1d7s1), `worst 1.0001748` (K2g1d7s2), `worst 1.0000169` (K4g0d6s1);
0 lost, 20 remeasured. [lane build]

### seremeas-rv6-K4-s1, -s2 (about 10 s each) [REQUIRED]

Read the `se_pkg` (first number) and `se_rich(1e-2)` columns of the 20
`RESULT` lines:

```sh
for f in out/seremeas-rv6-K4-s*.txt; do
awk -F'|' '/^RESULT/{split($1,a,"se_pkg "); split(a[2],p," ");
       split($3,b,") "); split(b[2],r," "); v=p[1]+0; q=v/(r[1]+0)
       if(n==0||v>mx)mx=v; if(n==0||v<mn)mn=v; if(n==0||q>qx)qx=q; if(n==0||q<qn)qn=q; n++}
     END{printf "%s n %d se %.2f to %.2f max/min %.6f of Richardson %.5f to %.5f\n",
         FILENAME, n, mn, mx, mx/mn, qn, qx}' $f; done
```

Expected (record :662-663; `seremeas-findings.md:483-484`): seed 1
tau_raw_1 SE 4047.01 to 4047.08, max/min 1.000017, 0.99987 to 1.00017 of
Richardson (step 1e-2); seed 2 3911.97, max/min 1.000000, 0.99999 to
1.00002. [lane build]

### seremeas-g1-lane-yr, seremeas-g1-base-yr (about 30 s each) [REQUIRED]

`... seremeas-seremeas-guards-g1.R lane|base yr 1 0:19`: the centered year
design (cumulative REML, K = 4, x..x^6, `(1 + v | g)`, v = 2000 + 3 z).

```sh
grep -c "lost \[tau_raw_1 flat\]" out/seremeas-g1-lane-yr.txt
grep -c "remeasured TRUE" out/seremeas-g1-lane-yr.txt
```

Expected (record :665-666; guards review :41-46; log
`seremeas-fix3-out/g1-lane-yr.log`, which gives 11 and 0 on these greps):
tau_raw_1 lost "flat" on 11 of 20 draws, remeasured FALSE on all 20; the
other 9 draws' tau_raw_1 SE 3801.6 to 5506.6 (0.88 to 1.28 of the twin's
4309.3). First RESULT: `obj 338.9052973717 | ... | lost [tau_raw_1 flat]
| remeasured FALSE | se 0.8957889 0.8950224 301.4181 NaN 0.1423475
0.1578418`. The base arm: identical to the lane on 20 of 20 draws
(objective, verdicts, 7-digit SEs; review :46; the reviewer's
`g1-base-yr-s1.log` holds the first 5 draws). Filed, not fixed.
[lane build for lane; rellib-r27 for base.]

### seremeas-g1-lane-twin (about 30 s) [optional]

Expected (guards review :43): 0 of 20 lost, tau_raw_1 SE 4309.28 to
4309.35 (max/min 1.000016), 20 of 20 remeasured
(`g1-lane-twin-s1.log`). [lane build]

Not ported: rv-2 (already run), rv-1, -3, -4, -5, -7, -8, the osa and
summarize runs, the secant, routes, muffle and probe scripts, the test
runs.

## gpdraw

Record: `gpdraw-findings.md:706-884` ("Second fix round: two-stage joint
draw" and "Allocations per draw"). Logs `dev/gpdraw-out/fix2-*.txt` and
`fix3-*.txt` (the lane ran the review scripts two at a time).

Copied and edited:

- `gpdraw-gpdraw-rv-renA.R`, `-rv-closed.R`, `-rv-time.R`,
  `-rv-renA3.R`, `-rv-pois-ess.R` (from `dev/reviews/`),
  `gpdraw-gpdraw-newlev.R`: the lane arm's line `libs <- c(wt-gpdraw-lib,
  libs)` became `libs <- c(rellib-r28, libs[-1])`, so lane reads
  `c(rellib-r28, user)`; base stays `c(rellib-r27, user)`.
- `gpdraw-gpdraw-alloc.R`: `.libPaths(c(rellib-r28, user))`; it saves its
  5 draws to `dev/rel088-kt/out/gpdraw/alloc-<tag>.rds` (was the lane
  tree's `gpdraw-out/`) and, given a compare tag, reads
  `frmtmb-wt-gpdraw/dev/gpdraw-out/alloc-<tag>.rds` read only (path
  unchanged).

### gpdraw-renA-d1, gpdraw-renA-d2 (about 40 s, 80 s) [REQUIRED]

`... gpdraw-gpdraw-rv-renA.R lane d1|d2 4000`. Read the two `RENA` lines
of each: `ratio <r5> <r30> cov <c5> <c30>`. Expected
(`gpdraw-findings.md:744-754`; logs `fix2-renA-d1.txt:2-3`,
`fix2-renA-d2.txt:2-3`):

    RENA lane d1 ml   ... ratio 0.994 0.969 cov 0.951 0.943
    RENA lane d1 reml ... ratio 0.992 0.972 cov 0.950 0.944
    RENA lane d2 ml   ... ratio 1.017 0.979 cov 0.956 0.950
    RENA lane d2 reml ... ratio 0.999 0.965 cov 0.953 0.953

Band 0.965 to 1.017, coverage 94.3 to 95.6 percent. [lane build]

### gpdraw-closed-d1, gpdraw-closed-d2 (about 70 s, 3 min) [REQUIRED]

`... gpdraw-gpdraw-rv-closed.R lane d1|d2 4000`. Six `Z` lines each (ml,
reml, profile; `re=full` and `re=NA`). Read `var z: pooled <v>, rows
<lo>..<hi>` and `max|row| ... (<k> se)`. Expected
(`gpdraw-findings.md:765-774`; logs `fix2-closed-d1.txt:4-13`,
`fix2-closed-d2.txt:4-13`): pooled 0.996 to 1.010, per row 0.921 to
1.054, max |mean| 2.4 se over all 12 lines. Extremes: d1 reml re=full
`rows 0.921..1.050`; d2 ml re=full `rows 0.962..1.054`; d1 ml re=full
`max|row| 0.0377 (2.4 se)`; d2 ml re=NA `(2.4 se)`. ml and profile lines
are equal. [lane build]

### gpdraw-alloc-merged (about 3 min) [REQUIRED]

`... gpdraw-gpdraw-alloc.R merged 500 after`. Read the `ALLOC` lines and
the two `BITWISE merged vs after` lines. Expected
(`gpdraw-findings.md:836-855`; log `fix3-alloc-after.txt:2-24`):

    ALLOC ... ml m 500 | 67 allocations, 124.6 MB
      EvalADFunObject 15 27.7 MB, chol.default 14 26.7, chol 12 22.9,
      f 11 21.0, gp_field_newton 5 9.5, gp_corr 4 7.6, gp_factor 2 3.8,
      diag<- 1 1.9, sytrisol 1 1.9, .updateCHMfactor 2 1.5
    ALLOC ... reml m 500 | 69 allocations, 126.1 MB
      (the same rows plus ..subscript.2ary 2 1.5 MB)

`BITWISE merged vs after ml|reml: <n> of 5 draws identical` compares the
merged build's draws with the lane build's (`alloc-after.rds`). 5 of 5
means no other lane moved the draw on this fixture; fewer is a merge
effect to explain, not by itself a defect (seremeas and silent3 changed
SE code that the fit's covariance reads). The lane's own line was `after
vs before`, 5 of 5 (record :854-855). [lane build]

### gpdraw-time-500 (about 6 min) [REQUIRED]

`... gpdraw-gpdraw-rv-time.R lane 500 50`. Read the two `TIME` lines:
`per draw <s>`, `one draw: <n> allocations >= 1e5 B, <MB> MB`, `peak <MB>
MB`. Expected (`gpdraw-findings.md:857-862`; log `fix3-time-500.txt:2-3`):
ML 0.6054 s, 67 allocations, 124.6 MB, peak 912 MB; REML 0.5628 s, 69,
126.1 MB, peak 1240 MB. The allocation counts and MB should reproduce;
times move with load ("0.53 to 1.37 s" over the round, record :864-865).
`sd 0.299 0.326` on both lines. [lane build]

### Optional gpdraw items

- `gpdraw-renA3-d2` (about 75 s): 12 `MOVE` lines; theta_1 rows: ML `lane
  var 0.1417 0.1292 closed 0.1365 0.1305`, REML `0.1557 0.1444 closed
  0.1497 0.1451`; every `z` within 0.4 (record :756-763; log
  `fix2-renA3-d2.txt:6,13`). [lane build]
- `gpdraw-newlev-d1`, `-d2` (about 45 s, 85 s): `NEWLEV` ratios 0.964 to
  0.990, coverage 0.939 to 0.950 (record :776-778; logs
  `fix2-newlev-d*.txt:2-3`). [lane build]
- `gpdraw-pois-ess-60` (about 5 min), `gpdraw-pois-ess-200` (about 22
  min): `POISFIX` lines; m 60 row 30 `rel 0.0287`, 7.8 se, `sd ratio
  1.037`; row 10 2.5 se, 0.995; m 200 row 10 5.2 se, 1.025; row 100 4.8
  se, 1.014 (record :779-790; logs `fix2-pois-ess-*.txt:5-6`). [lane
  build]

Not ported: `gpdraw-probe.R`, `-pois.R`, `-pois2.R`, `-isref.R`,
`-5490.R`, `-ulp2.R`, `-time.R`, `rv-chol.R` (first-round or not in the
brief), the test runs.

## aldglobal2

Record: `aldglobal2-findings.md:778-993` ("Fix round 1"). Logs in
`dev/aldglobal2-out/`.

Copied and edited:

- `aldglobal2-aldglobal2-common.R`: `lane_lib` is rellib-r28 and the lane
  arm is `c(lane_lib, user_lib)` (rellib-r27 removed from it); base is
  `c(rellib-r27, user)`.
- `aldglobal2-aldglobal2-skewtab.R`, `-refusetime.R`: source the common
  copy (`dev/rel088-kt/aldglobal2-aldglobal2-common.R`).
- `aldglobal2-aldglobal2-rv-edge.R` (from `dev/reviews/`): `setwd()` is
  the release tree (was the lane tree) and it sources the common copy.
- None writes a file.

### aldglobal2-skewtab-lane (about 4 min) [REQUIRED]

`... aldglobal2-aldglobal2-skewtab.R lane gauss,exp,lnorm,t3,zout,chisq
1:8`. 48 `SKEW` lines: `ll`, `code`, kind (`global`, `nomax`, `capped`,
`unproved`), `evals` (linear programs), time.

```sh
grep "^SKEW" out/aldglobal2-skewtab-lane.txt | awk -F'|' '{print $4}' | sort | uniq -c
```

Expected (`aldglobal2-findings.md:857-872`; log `skew-lane.txt`): 43
searched and 5 `unproved` with `evals NA` (exp s1, 3, 5, 6, 7: they stop
before the search). The record says "32 global, 9 no maximum, 1 capped",
which sums to 42; its own table (:861-868) and the log give 33 global
(gauss 8, lnorm 4, t3 8, zout 8, chisq 5), 9 `nomax` (exp s2, 4, 8; lnorm
s4 to s7; chisq s1, s5), 1 `capped`. Expect 33. Rows: lnorm 1 `ll
-280.8058496099 | code 0 | global | evals 6540` (+1.9555 over base);
chisq 7 `code 1 | capped | evals 71429 | 86.91 s` (`skew2-chisq7.txt`,
record :848-849); zout 9,035 to 14,444 evals.

Build caution: the record's table merges two builds. Every row but chisq
7 is from `skew-lane.txt` (fixrun, 09:37, before installs 12 to 14),
whose chisq 7 line reads `capped | evals 125001 | 449.84 s`; chisq 7 was
rerun after the preallocated store and `ald_qm_lp_rows` = 500
(`skew2-chisq7.txt`, 10:08: 71,429, 86.91 s). The final build (install14)
also changed the quantile_elf() route (HIGH 1), which asym_laplace()
does not take. So expect the table's numbers, with chisq 7 at about
71,429 linear programs. [lane build]

### aldglobal2-skewtab-base (about 1 min) [REQUIRED]

Same args, base. Expected (record :859; log `skew-base.txt`): every row
`local` or `unproved`, 0.02 to 0.64 s; e.g. `SKEW base gauss 1 | ll
-303.8993185570 | code 1 | local`. The lane is higher than base on 11
rows by 1.5e-4 to 1.96 (record :870-872). [rellib-r27: reproduce]

```sh
paste <(grep "^SKEW" out/aldglobal2-skewtab-base.txt) <(grep "^SKEW" out/aldglobal2-skewtab-lane.txt) |
  awk -F'|' '{split($2,b," "); split($7,l," "); d=l[2]-b[2]; if (d>1e-4) {n++; print $1, d}} END {print n, "higher"}'
```

### aldglobal2-refusetime-lane (about 1 min) [REQUIRED]

`... aldglobal2-aldglobal2-refusetime.R lane`. Read the two `minimum`
lines and the `ll` values. Expected (`aldglobal2-findings.md:954-957`;
log `refusetime2-lane.txt`):

    REFUSE lane mm       minimum: default 0.44 s, laplace 0.47 s, quadrature (refused) 0.08 s
    REFUSE lane nest2000 minimum: default 6.42 s, laplace 6.32 s, quadrature (refused) 0.68 s

with the error class `[frmtmb_quad_refused,frmtmb_error,error,condition]`
on every quadrature line, `ll -168.9397572651 code 0 quad FALSE` (mm) and
`ll -3067.8323323064 code 0 quad FALSE` (nest2000) on both other arms.
The memory guard's message names "11 x 15 nodes ... about 6.03 GB". The
times move with load (the lane's first run: 0.12 / 0.65 / 0.45 s and
0.89 / 7.32 / 6.83 s, record :923-927). [lane build]

### aldglobal2-edge-E1n20000-lane (about 2 to 3 min) [REQUIRED]

`... aldglobal2-aldglobal2-rv-edge.R lane E1n20000`. Expected (record
:853-855, :957-958; log `edge3-lane.txt`):
`CASE E1n20000 n 20000 | ll -29498.519978835557 | code 1 | global FALSE |
evals 2442 | time 161.20 | warn ald_local,ald_no_se`, local with the
work-cap reason ("reached its work cap before it settled"). The time was
on a loaded machine. [lane build]

Not ported: the multi-start tables, roundings, design E cost, search
alone, elf tables, reprofile, rel.tol, key files, the review's other
scripts (none in the brief's list).

## compoisk

Record: `compoisk-findings.md:505-551` (interleaved cost table),
`:591-597` (final accuracy), `:745-760` (cost summary). Logs in
`dev/compoisk-out/`.

Copied and edited:

- `compoisk-compoisk-libs.R`: after = `c(rellib-r28, user)` (was
  `c(wt-compoisk-lib, rellib-r27, user)`), before = `c(rellib-r27,
  user)`; `FRMTMB_STAN_CACHE` is the release tree's `dev/stan-cache`.
  `compoisk_wt` stays the lane tree: `acc.R` reads the Rmpfr reference
  `dev/compoisk-out/ref.rds` (gitignored) there, read only.
- `compoisk-compoisk-acc.R`, `-cost2.R`, `-mem.R`: source the libs copy;
  `acc.R` saves `acc-<arm>.rds` to `dev/rel088-kt/out/compoisk/`.
- `compoisk-compoisk-acc2.R`: reads `ref.rds` from the lane tree (path
  unchanged) and `acc-<arm>.rds` from `dev/rel088-kt/out/compoisk/`.
- `compoisk-compoisk-costtab.R`: reads `cost2-a.txt` and `cost2-b.txt`
  from `dev/rel088-kt/out/compoisk/`, which the driver fills from the
  cost items' `COST` lines in the lane driver's order (as
  `dev/compoisk-cost-driver.sh`'s `one()` did, with its FAILED line).

### compoisk-acc-after (about 1.5 min) [REQUIRED]

`env COMPOISK_ARM=after Rscript dev/rel088-kt/compoisk-compoisk-acc.R`.
Read the "mode form" table and "worst points". Expected (record :591-597;
log `acc-after-final3.txt:7-34`):

    beyond 1e4 terms  30 logZ 9.95e-14 lpmf 2.75e-15 lF 6.44e-15 lS 6.22e-15 grad 9.05e-16 hess 2.40e-15
    series           128      5.82e-11      1.87e-12    1.90e-12    1.90e-12      5.02e-14      1.35e-12
    TMB Laplace       52      9.31e-09      1.34e-12    1.66e-12    2.46e-12      3.15e-15      2.84e-13
    t3_finite 30 / 128 / 52; "t3 not finite at: none"; "points: 210  skipped (no reference): 1"

The logZ column is absolute (9.31e-9 at log Z near 1e7, mu 1e4, nu
1000). The brief's "1.4e-14" is the RELATIVE log Z error, from
`dev/compoisk-dbg4.R` (record :144-146), which this script does not
print (its worst, 1.38e-14, is at mu 300, shape 1e-4). The worst log S
is `2.463e-12 at mu 10000 nu 1000`. [lane build]

### compoisk-acc-before (about 1.5 min) [REQUIRED]

Same, `COMPOISK_ARM=before`. Expected (record :136-139; log
`acc-before.txt`): `beyond 1e4 terms` logZ 9.36e-02, `TMB Laplace` logZ
1.05e-04. [rellib-r27: reproduce]

### compoisk-acc2 (under 1 min) [REQUIRED]

Reads both rds files. Read the "after: mean form" block. Expected (record
:595-597; log `acc2-final3.txt`):

    beyond 1e4 terms                12 4.85e-15 1.63e-14 2.27e-14   9.25e-08   12
    ill-conditioned (Var/E < 1e-8)   6 1.65e-01 3.88e-17 1.65e-01  3.64e+116    5
    series                         123 3.43e-11 5.77e-12 3.43e-11   3.73e-01  123
    TMB Laplace                     68 2.30e-11 3.15e-12 2.14e-11   4.61e-09   68
    ill-conditioned points: (1, 199.9) (1, 200.1) (3, 200.1) (1, 1000) (3, 1000) (10, 1000)
    derivatives not finite at: (1, 1000)
    well-conditioned worst m_lpmf 3.432e-11 at mu 1 nu 50

`grad_vs_fd` 0.373 at mean 50, shape 1000 is the finite difference's
noise, not the tape (record :176-179). The "before" block: series lpmf
1.99e+02, lS 9.99e+02. [after: lane build; before: rellib-r27]

### compoisk-cost-<q>-<case>-<family>-<form>-<arm> (36 items, about 40 min) [REQUIRED, long]

`env COMPOISK_ARM=before|after Rscript dev/rel088-kt/compoisk-compoisk-cost2.R
<case> <family> <form>`, each case's before arm then after arm. Queue a:
cases 20 (plain, cens, re), lap150 plain, obs500 re, per family; queue b:
3000 (plain, cens, re), obs1500 re. Each prints one `COST` line.

### compoisk-costtab (seconds) [REQUIRED, long]

Read the table `case family form fit_base fit_rows ratio fn5_base
fn5_rows nnz logLik_diff`. Expected (record :512-551; lane
`costtab.txt`), fit seconds base -> after:

    20 com_poisson plain 0.25 -> 2.06; cens 0.97 -> 2.09; re 6.53 -> 18.00 (nnz 20/20)
    lap150 com_poisson plain 0.14 -> 3.42; obs500 re 3.42 -> 24.94 (500/500)
    20 compois plain 2.66 -> 7.67; cens 4.70 -> 7.96; re 112.30 -> 56.71
    lap150 compois plain 0.84 -> 11.65; obs500 re 55.92 -> 63.75
    3000 com_poisson plain 28.11 -> 60.05; cens 62.17 -> 56.53; re 0.31 -> 52.52; obs1500 re 9.19 -> 60.44 (1500/1500)
    3000 compois plain 288.81 -> 169.76; cens 372.17 -> 226.52; re 4.98 -> 170.87; obs1500 re 162.99 -> 196.62

The nnz columns must be equal on both arms (20, 500, 1500). logLik_diff
1.82e-04 on the two lap150 rows (TMB's Laplace region, the fix), 9.49e-07
on the two 3000 re rows, and at most 5.69e-08 elsewhere (the digest's
"else <= 5.69e-8" leaves out the two 9.49e-07 rows). Times: the lane ran
two queues at once on a loaded machine; here one process, so expect
lower absolute times; the ratios should keep their order. [base:
rellib-r27; after: lane build]

### compoisk-mem (about 30 s) [optional]

`mu 1e4 nu 1e-05 / 3e-06 / 1e-06 order 4: 0.6, 4.3, 10.3 s, peak 64 to 67
MB`; `nu 1e-07 ... value NaN, limit TRUE` (record :598-601; log
`mem-final3.txt`). [lane build]

Not ported: the fits against brms and glmmTMB (`compoisk-fit.R`, a 745 s
brms refit), `compoisk-fit3.R`, split, engines, the review probes, the
prefix tests.

## nlpole2

Record: `nlpole2-findings.md:630-753` (section 15, fix round, driver 4),
`:113-118` (acceptance table), `:320-324` (roundings), section 16 (no
change to R/). Logs in `dev/nlpole2-out/`.

Copied and edited:

- `nlpole2-nlpole2-common.R` (from `dev/nlpole2-common.R`): after =
  `c(rellib-r28, user)` (an `else` on the first entry), before =
  `c(rellib-r27, user)`; `FRMTMB_STAN_CACHE` is the release tree's
  `dev/stan-cache`.
- `nlpole2-nlpole2-survey.R`, `-repro.R`, `-other.R`, `-ulp.R`: source the
  common copy (`dev/rel088-kt/nlpole2-nlpole2-common.R`). The survey
  still reads lane nlstop2's scripts from the release tree's
  `dev/nlpole2-hist/` (equal to the lane tree's).
- `nlpole2-nlpole2-rv-common.R` (from `dev/reviews/`): as the common copy,
  for `RV_ARM`. `nlpole2-nlpole2-rv-sinh.R`, `-rv-ebound.R` source it
  (they sourced the lane tree's file by absolute path).
- `nlpole2-nlpole2-accsum.sh`: reads `dev/rel088-kt/out/nlpole2/` (was
  `dev/nlpole2-out/`).

### nlpole2-sinh-after, nlpole2-sinh-before (about 30 s each) [REQUIRED]

`env RV_ARM=after|before Rscript dev/rel088-kt/nlpole2-nlpole2-rv-sinh.R`.
Read the `SINH sinh s1..s5` lines (`short`, `msg`) and `SINH lin s5`.

Expected after (record :694-696; log `rv-sinh-f4.txt:2-6`): sinh s1 to s5
at the maximum, `short -0.000` or `0.000`, `msg frmtmb_nl_pole_start`,
code 0, b 2.48 to 2.50 (e.g. `SINH sinh s1 | default ll 316.953673 code 0
a 0.99299 b 2.4896`); cube, pow5, exp rows short 0.000 (pow5 s5 code 1
with `frmtmb_converged_at_max`); `SINH lin s5 | default ll 31.107589 ...
short 284.454 | limitmsg TRUE` (`a / (b - x)` seed 5, filed).

Expected before (log `rv-sinh-before-f4.txt:2-6`): sinh short 267.426,
290.982, 248.001, 295.157, 284.454; code 0; no warning, no message; b
-16.2 to -17.6. [after: lane build; before: rellib-r27]

### nlpole2-ebound-after, nlpole2-ebound-before (about 30 s each) [REQUIRED]

`env RV_ARM=after|before ... nlpole2-nlpole2-rv-ebound.R`. Ten `EB`
lines. Expected after (record :696-698; log `rv-ebound-f4.txt:2-11`): all
10 `short` 0.000 or -0.000, K -1.58 to -2.37, every line `warn
frmtmb_warning` (SE of c on its bound), `msg frmtmb_nl_pole_start` on 6
(s1, 2, 3, 5, 8, 9), `frmtmb_nl_restart` on 4. Before (log
`rv-ebound-before-f4.txt`): 6 short (s1 6.730, s2 5.420, s3 5.538, s5
7.724, s8 3.525, s9 7.787) with K 3.3e8 to 5.8e8, warned. [after: lane
build; before: rellib-r27]

### Optional nlpole2 items (about 1 min each)

- `nlpole2-acc20`: sum with `bash dev/nlpole2-sum.sh
  dev/rel088-kt/out/nlpole2-acc20.txt`. Expected the six `SUM after`
  lines of `nlpole2-findings.md:113-118` line for line (expb 0 short both
  holes, pole message 20; hill hole 0.0 short 2, to 452.656; hill 0.3
  short 1, to 33.473; logb warned 9 and 0, message 11 and 10).
- `nlpole2-past`: 20 of 20 at the best start, 0 warned, 20 with the
  message, K -7.384 to -5.472 (record :174-175, :706-707).
- `nlpole2-two`: two 20 of 20 at the maximum, 0 warned; sq 7 of 7 (record
  :707).
- `nlpole2-ulp`: five `ULPSUM` lines, `reach 20 of 20 | message 20 of 20`,
  worst rel 5.27e-15 (exp), 3.49e-15 (cube), 1.96e-16 (log), 9.21e-15
  (two), 4.73e-14 (past) (record :320-324). [lane build]

### nlpole2-sv-<arm>-<set>-<job> (50 items, about 30 min) [REQUIRED, long]

The 25 jobs of `dev/nlpole2-acc.jobs.tpl` (limit A, B, Cprior, Cstart;
fresh and fresh2 for six families; scan for nine), first all `before`
(rellib-r27) then all `after` (rellib-r28), each `env NLPOLE2_ARM=<arm>
[REVIEW_PLACE=...] [REV_BODIES=...] Rscript
dev/rel088-kt/nlpole2-nlpole2-survey.R dev/nlpole2-hist/<script> <args>`.
Each item's output is copied to `out/nlpole2/<set>-<arm>/<file>`. Each
ends with a `COST script ...` line. Check that every `lib:` line names the
right library (driver 1's survey was invalid because of a wrong arm
variable, digest 6 e).

### nlpole2-accsum (seconds) [REQUIRED, long]

`bash dev/rel088-kt/nlpole2-nlpole2-accsum.sh before after`. Read `ALL
rows ... differ ...`, the `JOB ... differ` lines with a non-zero count and
their diff lines, and the two `COSTSUM` lines. Expected (record :708-722;
log `accsum4.txt`):

    ALL rows 2555 differ 18
    JOB fresh/bernoulli.log ... differ 1:  mm 22 -206.007057 (K 2.075e+09, frmtmb_warning) -> -205.523827 (K -6.394, no warning)
    JOB fresh/binomial.log ... differ 1:   mm 22 -643.501398 (K 9.781e+07, warned) -> -638.885255 (Vm -0.1775, K -6.327)
    JOB limit/Cstart.txt ... differ 16:    fn_mmlin rows, same value and estimates, now also frmtmb_nl_pole
    COSTSUM before jobs 25 escapes 1984 holes 12 past 11 evals 4088238 in escape 1452 secs 783.3
    COSTSUM after jobs 25 escapes 1989 holes 12 past 11 evals 4152697 in escape 65911 secs 762.7

The 16 Cstart rows: n 50 seeds 2, 3, 5, 8, 9; n 200 seeds 1, 3, 4, 6, 7, 8,
9, 10; n 1000 seeds 3, 7, 8 (digest 6 e). `before` must reproduce
exactly (rellib-r27, same rows and COSTSUM evals; secs move). `after` is
[lane build]: a row that differs from the lane's `accsum4.txt` beyond
these 18 is a merge effect to explain (slopes2 and gpjoint do not touch
nl code, per nlpole2's review; seremeas's SE checks can change a ROW's
warning column).

Not ported: the far checks (`farcost`, `mm55`, `mmlin`, `wallcase`,
`rv-farkeep`), section 16's `ms4` probes, the test runs.

## slopes2

Record: `slopes2-findings.md:482-525` ("Fix round 1, measured"). Logs in
`dev/slopes2-log/` (`msrun-f1.log`, `mssum-*-f1.txt`,
`mscostsum-f1.txt`).

Copied and edited: `slopes2-slopes2-ms.R`, `-mscost.R`: lib =
`c(rellib-r28, user)`, base = `c(rellib-r27, user)` (the lane library
became rellib-r28 with an `else`). `-mssum.R`, `-mscostsum.R`: unchanged
copies. `ms.R` reads `dev/reviews/slopes2-rv-bulk.R` and sources
`dev/slopes2-designs.R` from the release tree (equal to the lane's). The
two fitting scripts append to the tsv named in their arguments; the driver
removes it first.

### slopes2-ms-sweep-base, -lib; slopes2-mssum-sweep (about 1.5, 3 min) [REQUIRED, long]

`... slopes2-slopes2-ms.R base|lib $O/slopes2/ms-sweep-<arm>.tsv sweep
1:20`, then the summary. Expected (`slopes2-findings.md:487-512`; log
`mssum-sweep-f1.txt`):

    TOTAL 240 | short 70 (silent 46) max 24.5 | short 21 (silent 16) max 24.5 | 49
    at the best on base and short on lib: 0
    (b) own start kept on lib: 191 ; identical to base (...bitwise...): 191
    another start kept on 49 ; gain over the base default: min 0.00205 max 22
    time, lib D over base D: median 2.8 90th 4.31 max 10.6

Per design: noint 16 (silent 16) max 24.5 on both arms (16 of the 21);
grby lib 5 (silent 0) max 2.27; every other design 0 on lib. [base:
rellib-r27; lib: lane build. On the merged build, (b)'s "identical to
base" count can drop if another lane moved a fit (seremeas's SE code,
for example, can change a warning count); the short counts should hold.]

### slopes2-ms-lane-base, -lib; slopes2-mssum-lane (about 1.5, 2.5 min) [REQUIRED, long]

`... lane 1:40`. Expected (record :501-506, :513-515; log
`mssum-lane-f1.txt`):

    outfar 40 | short 19 (silent 14) max 21.2 | short 0 (silent 0) ...
    outlier_dose 40 | short 29 (silent 28) max 35.2 | short 0 ...
    year_zero30 40 | short 9 (silent 5) max 1.79 | short 2 (silent 0) max 0.374
    TOTAL 120 | short 57 (silent 47) max 35.2 | short 2 (silent 0) max 0.374 | 55
    at the best on base and short on lib: 0
    (b) own start kept on lib: 65 ; identical to base ...: 65
    time, lib D over base D: median 2.82 90th 4.34 max 7

### slopes2-mscost-base, -lib; slopes2-mscostsum (about 2, 5 min) [REQUIRED, long]

`... slopes2-slopes2-mscost.R base|lib $O/slopes2/mscost-<arm>.tsv`, then
the summary. Read its last two lines and the table. Expected
(`slopes2-findings.md:517-525`; log `mscostsum-f1.txt`):

    time ratio lib / base: median 3.23 worst 6.33 | by kind: year median 3.29 plain median 3.23
    memory (gc max used, MB) lib / base: median 1 worst 1.29

Worst cell `200 reml 2 year 0.09 0.57 6.33`; largest absolute `5000
poisson 2 year 4.06 13.91`; `dll` 0 on every cell (log-likelihood equal).
The lane ran both arms at once "in one window"; here base then lib, one
process each, so the ratios can move with load; the `dll` column must
stay 0. [base: rellib-r27; lib: lane build]

Not ported: roundings (`slopes2-ulp.R`), `jmeas`, `cost`,
`rv-cost.R` (3510 joint parameters), `memo`, the test runs.

## gpjoint

Record: `gpjoint-findings.md:470-501` ("Results of fix round 1"), H1 rows
:527-530, bootstrap :538-545. Logs in `dev/gpjoint-out/`.

Copied and edited:

- `gpjoint-gpjoint-fgrid.R`: `.libPaths(c(rellib-r28, user))` (was
  `c(wt-gpjoint-lib, rellib-r27, user)`). The off arm's source,
  `gp-start-base.R` (= `git show 259949fc:R/gp-start.R`, 0.87.1's own
  source), and the reference logs `grid-base-*.log` are read READ-ONLY by
  absolute path from `frmtmb-wt-gpjoint/dev/gpjoint-out/` (gitignored), as
  the lane read them. `source("dev/gpjoint-data.R")` reads the release
  tree's copy.
- `gpjoint-gpjoint-sum.R`, `-check.R`: unchanged copies; the driver passes
  the lane's base logs and this queue's fgrid outputs.
- `gpjoint-gpjoint-rv-confirm.R`: lane = `rellib-r28` (was
  `c(wt-gpjoint-lib, rellib-r27)`); base unchanged. Reads lines 38 to 105
  of the release tree's `dev/reviews/gpjoint-rv-prof3.R`.
- `gpjoint-gpjoint-rv-boot.R`: `.libPaths(c(rellib-r28, user))`.
- The rows files `rows-a.txt` (330), `rows-b.txt` (330), `rows-ctrl.txt`
  (80) are read from the lane tree, read only.

Build caution: "off" is 0.87.1's `gp_marginal_cov()`,
`gp_marginal_joint()` and `gp_marginal_joint_max()` injected into the
MERGED build, so it carries the other nine lanes too. BASECHECK compares
it with rellib-r27's own run (`grid-base-*.log`): a `BASEDIFF` line is a
row another lane moved (its logLik beyond 1e-6 + 1e-8 |ll|, or its code
and warning classes; seremeas's SE checks could change a warning class).

### gpjoint-fgrid-a, -b, -ctrl (about 15, 22, 2 min) [REQUIRED, long]

`Rscript dev/rel088-kt/gpjoint-gpjoint-fgrid.R <rows file>`. One `TRY
<key> | off <ll> c<code> [<warnings>] <s> | lane ... | ref <ll>` line per
row, last line `FGRID DONE`. The lane's `fgrid-a.log` took 16.7 min and
`fgrid-b.log` 25 min with another R process beside them; `fgrid-ctrl.log`
2.1 min.

### gpjoint-sum, gpjoint-check (seconds) [REQUIRED, long]

`gpjoint-sum`: `Rscript ... gpjoint-gpjoint-sum.R off,lane
grid-base-rv.log grid-base-lane.log grid-base-n160.log <fgrid-a>
<fgrid-b>`. `gpjoint-check`: base logs, then fgrid logs, comma lists.

Expected (`gpjoint-findings.md:474-494`; log `fgrid-sum-f6.txt:1,34-43`):

    ROWS 660 | with ref 660
    SUM ALL off  rows 660 | short 65 silent 59 worst 25.897 | up 0 down 0 | ... | wall 1047.9 ratio 1.000
    SUM ALL lane rows 660 | short 48 silent 42 worst  7.303 | up 20 down 0 | warn/code changed 8 (not up 6) | wall 1344.9 ratio 1.283
    SILENT off  | > 1: 35 | > 5: 17 | > 10: 6 | > 20: 2 | worst 25.897
    SILENT lane | > 1: 20 | > 5: 6 | > 10: 0 | > 20: 0 | worst 7.303
    CHANGED lane rv by3 wig 40 1, bymix wig 40 1, 40 2, 40 3, 40 4, zby wig 40 4
    (no DOWN line)
    BASECHECK off equals the base build's own log on 660 of 660 rows
    NOTUP rows 640 | largest relative difference 1.936e-06 | warning or code changed 6

"None lower than 0.87.1 by more than 1e-3" is `down 0` on the lane line
and no `DOWN` line. Rows lower at all (record :486-490): `bymix wig 40 3`
-44.58362 against -44.58359, `bymix wig 40 4` -37.29524 against
-37.29522 (both code 1 at the nugget); `bymix wig 40 2` 8.9e-5 above. By
class (record :483-486): `byiso` silent 13 -> 7 (worst 25.90 -> 5.26;
wall 1.446), `bymix` 9 -> 0 (2.122), `zby` 6 -> 4 (9.89 -> 6.02; 1.405).
[lane build; the wall ratios move with load.]

### gpjoint-sum-ctrl, gpjoint-check-ctrl (seconds) [REQUIRED, long]

The same on `grid-base-ctrl.log` and the ctrl output. Expected (record
:496-501):

    SUM rv:aniso1 lane rows 40 | short 4 silent 3 worst 3.141 | up 4 down 0 | ratio 1.533 (off: silent 7, worst 14.221)
    SUM rv:hsmix  lane rows 40 | short 0 silent 0 worst 0.000 | up 2 down 0 | ratio 1.594 (off: silent 2, worst 29.843)
    BASECHECK off equals the base build's own log on 80 of 80 rows
    NOTUP rows 74 | largest relative difference 5.558e-11 | warning or code changed 0

### Optional gpjoint items

- `gpjoint-confirm-lane` (about 30 s): `CONFIRM lane gx005 multi 60 12 |
  ll 17.675481 ... gap -0.0000`, `gx01 multi 60 18 | ll -0.072513`,
  `gbylow multi 80 13 | ll -14.609223`, each gap 0 (record :527-530; log
  `rv/confirm-lane.log`). [lane build]
- `gpjoint-boot` (about 1.5 min): 12 `BOOT` lines; ratios gsig 2.345,
  2.019, 3.713, 3.520 (every replicate equal); gp1 0.869 to 1.227; hs
  1.536, 1.469, 1.548, 2.077 with `higher 2 ... max 0.3858` on the mix
  rows (record :538-545; log `rv/boot.log`). These are the numbers in
  NEWS, `?refit` and `?frm_bootstrap` (2.0 to 3.7, 1.5 to 2.1). [lane
  build; timings]

Not ported: the review's M1 grid (`gpjoint-rv-hs.R`, 140 rows, about 18
min; `gpjoint-hscmp.R` reads `dev/gpjoint-out/rv/`), roundings
(`gpjoint-rv-ulp.R`, `gpjoint-ulp.R`), refit counts, the cost scripts
(the stop was withdrawn), the test runs. parity4's review asks the merged
build to rerun `test-gp-one-position.R` after gpjoint's start rewrite;
that is a test file, not queued here.
