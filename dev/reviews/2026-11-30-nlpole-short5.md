# Fifth short check of lane nlpole, fix round 6 (2026-11-30)

Build `wt-nlpole-lib` (install 23). I read:
- the fix round 6 section of `dev/nlpole-findings.md`;
- `nl_rows_beside()` and its call in `nl_pole_carried()`
  (`R/fit-restart.R`);
- the `nl_starts` help (`R/fit.R`) and NEWS;
- the lane's `dev/nlpole-out/fr6/probe11-{loose,t2,pair}.txt`.

No probe was needed: every claim checked here is shown by those logs
and by my short-check-4 probes (`dev/reviews/nlpole-short4-{pair,opp}`).
No git operations, and no package code touched.

## Verdict: SHIP

The help's definition matches the code exactly, `d` is the right
quantity, and no warning in my designs names a wrong row. One LOW note
remains, on what `d > 0` can and cannot tell.

## Checks

### Is the help's definition exact?

The help and NEWS say the clause covers a named row "whose wall borders
the gap the pole sits in, or is cut off from it only by the other named
row, and which the kept fit gains on". Against `nl_rows_beside(wl, c1,
s, d)`:

- **"Borders the gap the pole sits in."** The code takes no wall strictly
  between the row's wall and the kept coefficient `c1`, in any of the
  body's denominators. A row with no wall (NA) is never named. The
  comparison is strict, so a row on the same wall (a replicate) does not
  block. That is still "borders".
- **"Cut off from it only by the other named row."** The walls of
  `setdiff(rows, i)` are masked, and `rows` is the warning's named
  rows, whether or not that row passes the gain test. This matches "the
  other named row", the row named in the warning.
- **"Which the kept fit gains on."** The code tests `d[rows] > 0`, where
  `d <- l1 - l0` in `nl_pole_carried()`. That is each row's
  log-likelihood at the kept fit minus that at the fit it beat, on all
  the data. This matches.

So the definition is exact.

### Is d > 0 the right gain test?

`d` is the right quantity: the kept fit's gain over the beaten fit on
that row. It removes every false clause I found in short check 4. The
second rows of 7004, 7005, 7101 and 7102 have `d` of -47.6, -48.6, -6.28
and -39.7, so they are no longer named. Both rows of 7001 and 7002 are
named (+73.6/+56.1 and +79.7/+61.5).

LOW, for the record: under a family with a scale parameter, `d` also
holds the common shift that a fall of sigma gives every row. In my
second short check, rows far from the pole gained +0.40 to +1.90 in
outlier fits (`nlpole-short2-carried2-{pair,a}.log`: pair 7001 row 136
+0.76, pair 7002 row 375 +0.82, pair 7005 row 137 +0.40, t2 seed 1 rows
453 and 953 +1.90 and +1.61). The smallest gains on rows the clause
names are +0.55 and +0.60 (loose set seed 4) and +0.96 (loose60 508).
So `d > 0` alone cannot tell a bordering row the pole fits from one
that only shares the shift.

No warning shows that. Every clause row has a pole-sized gain, or sits
right beside a weak pole (0 walls between). If it is ever needed, the
measured form is `d` above the median row's `d`, with no new
threshold.

### Does any warning in my designs still name a wrong row?

No. The lane's 45 warnings cover all of mine: loose60, the loose set,
same-side and opposite pairs, the triple 7303, edge, outlier, t2 and
the poisson outlier. On each, `probe11` counts 0 walls between for every
clause row, and every clause row has a gain above 0 (0 WRONG). The
gains on rows named in a clause are:

| warnings | gain on each clause row |
|---|---|
| loose60 501, 512, 514, 518 (row 46) | 1.47 to 3.87 |
| loose60 508 and 530 (row 28) | 0.96, 1.34 |
| loose set seed 3 (row 6) | 0.41 |
| loose set seed 4 (rows 30, 46) | 0.60, 0.55 |
| two-row and one-row outlier, edge, poisson outlier and t2 fits | 56 to 464 |

Unchanged from short check 4, and right:
- Rows that fail the gain test are dropped: 356, 385, 147 and 134, and
  row 15 of loose60 530 (-0.0064).
- The triple 7303 names rows 47 and 172 (+48.0, +39.7) but gives no
  clause, since an unnamed wall blocks each. Its text is "The standard
  errors do not reflect that choice", which is accurate.

The help's other sentences:
- "Flips or is left open, as far as the refits without them reached"
  matches the two branches of the warning ("trails the other by",
  "leads the other by only").
- The three-row sentence matches seeds 7301 (silent) and 7303 (two
  rows named).

I read the lane's test, mock, ulp and check results, and did not rerun
them.
