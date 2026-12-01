# Fourth short check of lane nlpole, fix round 5 (2026-11-30)

Build `wt-nlpole-lib` (install 22), lane library only. I read the fix
round 5 section of `dev/nlpole-findings.md`, `nl_rows_beside()` and
`nl_pole_carried_warning()` in `R/fit-restart.R`, the `nl_starts` help
and NEWS. I ran two probes, `dev/reviews/nlpole-short4-pair.R` and
`dev/reviews/nlpole-short4-opp.R` (logs beside them), each Rscript alone
in its shell command. No git operations, and no package code touched.

## Verdict: FIX

The clause "The pole sits beside rows a and b, where it fits those
rows" is false on 4 of the 6 two-row warnings in my designs. Two of the
four are new with L1; the other two date from fix round 4, and short
check 3 passed them in error. The fix is one measured condition. L2 is
right; L3 overstates by one word.

## Findings

### 1. MEDIUM: the clause says the pole fits a row it does not fit

The probes print, for each named row, its fitted value at the kept fit
against its response, and its gain over the fit it beat (rank among 400
rows):

| warning | named rows | first row: y, fitted, gain (rank) | second row: y, fitted, gain (rank) | clause names |
|---|---|---|---|---|
| pair 7001 | 114, 228 | 9.78, 11.01, +73.6 (1) | 10.53, 7.56, +56.1 (2) | both |
| pair 7002 | 72, 216 | 10.12, 11.24, +79.7 (1) | 10.46, 7.84, +61.5 (2) | both |
| pair 7004 | 248, 356 | 10.15, 10.15, +88.7 (1) | 10.19, 2.32, -47.6 (400) | both |
| pair 7005 | 24, 385 | 10.29, 10.29, +90.7 (1) | 9.97, 2.31, -48.6 (400) | both |
| opposite 7101 | 304, 147 | -5.84, -5.46, +91.5 (1) | 9.99, 4.13, -6.3 (399) | both |
| opposite 7102 | 351, 134 | 10.41, 10.31, +92.8 (1) | -5.75, 1.97, -39.7 (400) | both |

On 7004, 7005, 7101 and 7102 the kept pole fits the first row only. The
second row is named because the refit without the first moves the pole
onto it, and that part of the warning is true. But at the kept fit that
row is the worst-fitted row of the 400, or the next to worst. So "where
it fits those rows" is false for it.

The lane's own example, 7005 "beside rows 24 and 385, where it fits
those rows", is one of the four. Row 385 lies at x 1.9376, 0.046 from
the pole at 1.8914, with fitted 2.31 against y 9.97. The 7101 and 7102
clauses date from fix round 4. Short check 3 noted only that both rows
were named, and passed them in error.

The geometric rule cannot see this, so it applies to opposite-side
pairs as well as same-side ones. The question asked was whether L1 can
name a row that does not border the gap. By design it can: the outer
row of a same-side pair, whose partner's wall is masked. That is right
when the pole fits both rows (7001, 7002), and wrong otherwise.

Fix: in `nl_rows_beside()`, add the measured condition that the kept
fit gains on that row (its row log-likelihood is above that of the
fit it beat, the `d` that `nl_pole_carried()` already has). On these six
warnings that gives:
- both rows for 7001 and 7002;
- the first row only for 7004, 7005, 7101 and 7102.

Then say in the help and NEWS that the clause names a row "whose wall
borders the gap, or is cut off from it only by the other named row,
and which the kept fit gains on". Re-assert seed 7005's text in the test
(row 24 only).

### 2. LOW: L2 reads correctly, with one pronoun

- Lead below 0: "fitted again without it, as far as the refits
  reached, the fit with the pole trails the other by X, so leaving out
  that row flips the choice between the two starts". This reads
  correctly. The hedge covers the loose60 517 case (refits -0.0475,
  exact +0.0007).
- Lead 0 to 0.01: "... the fit with the pole leads it by only X, so
  leaving out that row leaves open the choice ...". This is correct,
  but "it" has no clear antecedent; "leads the other by only X" matches
  the other branch.
- A lead of exactly 0 cannot reach the text, since refits that meet
  return NULL.
- The help still says only "with them left out, the choice between the
  two starts flips". It could add "or is left open" and the refits'
  hedge.

### 3. LOW: L3 is too absolute

"A pole that three or more rows carry is not flagged" is not what was
measured. On the triple design, seed 7303 warns, naming two of the
three moved rows (47 and 172, gains +48.0 and +39.7; no clause, since
an unnamed row's wall lies between them and the pole). Only seed
7301 was silent. "The pole that fits them" was also not measured on
7301. Suggested wording: "A pole that three or more rows carry is
flagged only where leaving out one or two of them flips the choice:
with three adjacent rows moved by 40 noise sd under `c + a / (x + b)`,
one fit of three kept the pole with only the `frmtmb_nl_pole_start`
message, and one warned, naming two of the rows."

## Confirmed

- `nl_rows_beside()` masks only the other named rows, so an unnamed
  row's wall still blocks. On 7303 an unnamed row (perhaps the third moved row;
  I did not check which) blocks
  both named rows, and the warning gives "The standard errors do not
  reflect that choice", which is accurate.
- The lane's test, ulp and check results were read, not rerun.
