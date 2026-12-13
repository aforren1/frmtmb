# Progress of the 0.89.0 consolidation (after the flat fix, 2026-12-10)

Done since main's message:
- Backlog: `dev/rel089-backlog.pl 2026-12-10` rebuilds `dev/test-backlog.md`
  from bb39de74 (via `dev/rel089-d089-backlog.pl` into dev/rel089-log/), the
  R1 CLOSED lines (with the flat fix's REOPENED line under the gp() item),
  the new 0.89.0 section, and `dev/rel089-backlog-cons.md` (consolidation
  items: the flat-conflict HIGH and the SE-NaN MEDIUM now CLOSED; "From the
  flat fix of the consolidation": the log's backlog lines plus the
  `off`-fit item). Rerun with the final hand-back date.
- Reinstalled everything at the new versions (`install-2.txt`: core
  roxygen moved nothing; latent's hmm.Rd from the ?hmm edit); codemeta.json
  0.89.0 (`dev/rel089-codemeta.R`).
- Wide added lines fixed (gp-start.R, par-template.R roxygen; six test
  files reflowed, three test names shortened): provenance grep WIDE 0.
- Commit script: flat-fix scratch excluded (out/, review/out/,
  NEWS-before.md), CONS_EDITS extended, the release message has a marked
  "Flat fix" section (main's option: part of the release message).

Running (started 2026-12-10 14:17):
- Chain A `bash dev/rel089-chain.sh` (msys PID 3377903): port (bin 1 done;
  bin 2 stopped on its missing log folder, as at 0.88.0), plain, gated,
  newbase, ob, sess, check, docs, survey (+ equiv delta, audit). Progress
  `dev/rel089-log/chain.txt`; final line "CHAIN END" in
  `dev/rel089-log/chain-run.txt`.
- Chain B `bash dev/rel089-chainb.sh` (msys PID 3377904): corpus (r30 all
  cases, r29 controls, `dev/rel089-corpus-score.R` -> `corpus-score.txt`),
  caught (`dev/rel089-caught.R` -> `caught-r30.txt`), accept (R2 r30/r29,
  R3, precedence, dstarts-nest + acc). Progress `dev/rel089-log/chainb.txt`;
  final line "CHAINB END" in `chainb-run.txt`.
- Chain C `bash dev/rel089-chainc.sh 3377903` (msys PID 3382546): waits for
  A, then bin 2 with test hashes, ledger diff. Final line "CHAINC END" in
  `dev/rel089-log/chainc.txt`.

Next, after the chains:
1. Read chain.txt, the tier sums (`dev/ciharden-log/r089-*.sum`), sessions
   sums, check Status lines, docs-check, survey + `equiv-delta.txt`,
   `ledger-diff.txt`, `corpus-score.txt`, `caught-r30.txt`, kt outputs.
2. Delete `dev/rel089-check/`, `dev/ciharden-out/`, `dev/docsci-site-rel089`.
3. Write `dev/round-20261209.md`, update `dev/round-handoff.md`, append the
   log; rerun `perl dev/rel089-backlog.pl <date>` if the date moves.
4. Dry run: `bash dev/rel089-commit.sh --dry-run` once with REL_PATHS
   unset to read the count, then hard-code REL_PATHS (remove the
   REL089_PATHS env override) and dry run again.
5. Provenance grep (`dev/rel089-provgrep.sh`), old-class grep, hand-back 2.

## 2026-12-11 06:10

Blocked: the user library is hollow (see rel089-log.md "After the
reboot"). Done since: the user's decision on R1 (ship below the
silent-draw targets) is in the release message of dev/rel089-commit.sh
(paragraph "Shipped below R1's three silent-draw targets"); the gp()
short-vs-white-limit item is marked R2's first lane; dev/test-backlog.md
rebuilt (perl dev/rel089-backlog.pl 2026-12-11). Next, once the library
is restored: bash dev/rel089-chaind.sh (detached), then the records,
the commit-script dry runs and hand-back 2.

## 2026-12-11, end

Done: all tiers, check, docs (rerun after the _pkgdown.yml fix), survey,
chain C, records (dev/round-20261209.md, dev/round-handoff.md), commit
script dry run exit 0 with REL_PATHS=1841, check trees and docs site
removed. Hand-back 2 delivered. Nothing running.
