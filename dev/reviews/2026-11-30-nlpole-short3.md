# Third short check of lane nlpole, fix rounds 3 and 4 (2026-11-30)

Build `wt-nlpole-lib` (install 21), lane library only. Scripts and logs
are `dev/reviews/nlpole-short3*`. Each Rscript ran alone in its shell
command, at most 2 at once. No git operations: the code was read in the
worktree and compared with the copies of the 00c68f48 files I took at
the first review. No package code touched.

## Verdict: SHIP

Nothing in my one-row and two-row designs is silent any more. I found
no false warning outside the weak loose-pole class, which the user
decided to keep. The "flips" claim holds, within the pole's piece, on
every warning but one, and that one is a text nuance. The documented
counts match my runs. What is left is LOW: text and scope notes, below.

## Checks

### My adjacent-pair and t2 designs on the new rule

`nlpole-short3.R pair,t2` (log `-pair`):

| design | fits | kept | warned |
|---|---|---|---|
| pair +8 +8, seeds 7001 to 7005 | 5 | 5 | 5 |
| pair +8 -8, seeds 7101 to 7103 | 3 | 2 | 2 |
| edge, seeds 7201 to 7203 | 3 | 2 | 2 |
| outlier, seeds 101, 102, 104 | 3 | 3 | 3 |
| t2 n 1000, seeds 2001 to 2020 | 20 | 6 | 6 |

The two-row warnings name the moved pair (7001: 114 and 228; 7002: 72
and 216; 7004: 248 and 356; 7005: 24 and 385; 7101: 304 and 147; 7102:
351 and 134). Seed 7003 warns on one row, 161 of the pair 147 and 161:
without it the choice flips by 14.2. t2 seed 11 warns (row 608, no
clause). Nothing in these designs is silent.

New design, three adjacent rows moved +8 (seeds 7301 to 7303; 2 kept):
seed 7303 warns on two of the three rows. Seed 7301 is kept with no
warning: three rows carry it, so leaving out two does not flip it. That
is outside "one or two rows" (see L3).

### Is the clause right on two-row warnings?

The clause names a row only where no other row's wall lies between
that row's wall and the pole. On a same-side pair, the outer row is
always blocked by the inner one, so the clause names one row on 4 of
the 5 same-side pairs:

| seed | rows named | clause names |
|---|---|---|
| 7001 | 114, 228 | 114 |
| 7002 | 72, 216 | 72 |
| 7004 | 248, 356 | 248 |
| 7005 | 24, 385 | 24 |

Both opposite-side pairs name both rows ("beside rows 304 and 147").
The text is not false, since the pole does sit beside the inner row. But
it is incomplete: the pole fits both, and leaving out the inner row
alone moves the pole onto the outer one (the second short check). See
L1.

### Is "flips the choice between the two starts" true on every warning?

I probed the claim on 30 warnings (18 above, 12 loose60).

- **Exact check, the 12 loose60 warnings.** I took the exact profile
  (a and sigma in closed form) over the same pieces, on the data less
  the named rows (`nlpole-short3-exact.R`, then `nlpole-short3-grid.R`
  on a dense grid where optimize() was not trusted):
  - 11 of 12 hold. For 9 the package's lead is exact. On 511 and 515
    the value differs but the sign does not: 515's exact lead is -1.11
    against the package's -0.72, and 511 cannot be read exactly (the
    beaten fit sits at b 4e8, past my grid).
  - On edge seed 7202 (in the frm() check below) the two refits tie
    (lead 0.0000), which is within the claim's tolerance.
  - Seed 517 fails. The package's lead is -0.0475, but the exact best
    of each piece is -129.17624 (kept, at the piece's wall, a near 0)
    and -129.17695 (beaten, at b to infinity). Both are the no-pole
    limit, so the lead is +0.0007. The warning is still due (0.0007 is
    no more than `nl_probe_gain()`), but the right text is "leaves open
    the choice", not "flips". Both package refits stopped short, by
    0.137 and 0.077. See L2.
- **frm() check, the other 18 warnings.** I refit with frm(), from each
  start, `nl_starts = FALSE`, on the data less the named rows. The
  claim holds on all 18 (pairs, edge, outlier, t2). On loose60 501 and
  530 the frm() refit from the kept start crosses walls out of its
  piece (`nlpole-short3-probe.R`), so that check is no test there. The
  claim is about the two starts' pieces, which the exact check covers.

### Does the weak-pole doc text match the counts?

Yes. `nlpole-short3.R loose`: loose60 seeds 501 to 530 give 21 kept and
12 warned. 6 of the 12 have the clause (501, 508, 512, 514, 518, 530)
and 6 do not (504, 506, 509, 511, 515, 517). The leads without the
named rows are -0.05 to -2.08. These numbers match `?frmtmb_control`
(`nl_starts`), NEWS and the backlog. NEWS's "all 28 fits that put the
pole on one or two outlying rows warned, 26 of them naming a row beside
the pole" agrees with my designs: every one warned, and only t2 seed 11
and pair seed 7003 lack the clause.

### Cost on my designs

On 39 kept gap fits that called `nl_pole_carried()`, it took 0.03 to
1.31 s, median 0.22 s. As a share of the fit's time that is 0.10 to
0.93, median 0.75, 90th percentile 0.875. That matches the lane's 105
(median share 0.76). The most expensive call is the silent triple, seed
7301: 1.31 s of 1.41, four refits that do not flip it.

### Backlog

They read correctly:
- The first loose MEDIUM is CLOSED on the decision of 2026-11-24.
- The weak-pole MEDIUM is marked "(was: needs a user decision)", with
  its history, and CLOSED on "keep, fix text" (2026-11-30), pointing to
  `?frmtmb_control` and NEWS.
- Short check 2's finding 5 is filed LOW ("A runaway coefficient that
  stops at a bound gets no message") with my numbers.
- The linear-certificate MEDIUM and the cost LOW are present.

One nit: the cost item says the refit shortfall turned no warning. It
did not turn one, but on loose60 517 it turned the text (L2).

## LOW follow-ups (none blocks)

- **L1. Name both rows of a same-side pair.** In `nl_rows_beside()`,
  leave the other named row's wall out of the walls that can block, so
  that seed 7005 says "beside rows 24 and 385".
- **L2. Choose the verb from a refit that did not stop short.** Loose60
  517 says "flips" where the exact lead is +0.0007. Either word the
  verb by the band (lead within 0.01 of 0, "leaves open"), or note the
  refit shortfall in the cost item.
- **L3. Say where the check stops.** Three adjacent outlying rows
  (seed 7301) give a kept spike fit with only the pole message. One
  sentence in `nl_starts` would do: "a pole that three or more rows
  carry is not flagged".
