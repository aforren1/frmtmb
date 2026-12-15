#!/usr/bin/env bash
# Lane startchk: the levers of dev/startchk-levers.R on a vignette's
# per-start traces (dev/startchk-out/cost2-<vignette>.checks): seconds
# saved, and the moved checks at risk (a lever cuts or skips a start that
# came within 1e-3 of the fit, which may be the one that ended higher;
# worst: every such move is lost; best: lost only where no such start
# runs in full).
#   bash dev/startchk-cost2-levers.sh <file.checks>
awk -F' [|] ' '
function lever(name, kind, p,    i, j, n, sv, risk, lostb, hit, stop, kf, full, cut) {
  sv = 0; risk = 0; lostb = 0
  for (i = 1; i <= nc; i++) {
    n = ns[i]; hit = 0; stop = 0; full = 0; cut = 0
    if (kind == "first") {
      stop = 0
      if (n > p) { stop = p; for (j = 1; j <= p; j++) if (RA[i, j] == "-") stop = 0 }
    }
    for (j = 1; j <= n; j++) {
      kf = 1
      if (kind == "cap" && EV[i, j] > p) kf = p / EV[i, j]
      if (kind == "k" && j > p) kf = 0
      if (kind == "reach") { if (hit >= p) kf = 0; if (RA[i, j] != "-") hit++ }
      if (kind == "first" && stop > 0 && j > stop) kf = 0
      sv += SC[i, j] * (1 - kf)
      if (RA[i, j] != "-") { if (kf < 1) cut = 1; else full = 1 }
    }
    if (MV[i] == "TRUE" && cut) { risk++; if (!full) lostb++ }
  }
  printf "%-36s saves %7.1f s of %.1f in starts | moved checks at risk %d of %d (best case lost %d)\n", name, sv, tst, risk, nmov, lostb
}
{
  nc++
  line = $0
  MV[nc] = (line ~ /moved TRUE/) ? "TRUE" : "FALSE"
  if (MV[nc] == "TRUE") nmov++
  match(line, /\| reach_at [^|]*/); ra = substr(line, RSTART + 11, RLENGTH - 12)
  match(line, /\| evals [0-9][^|]*/); ev = substr(line, RSTART + 8, RLENGTH - 9)
  match(line, /\| sec [^|]*/); sc = substr(line, RSTART + 6, RLENGTH - 7)
  n = split(ra, a, ","); split(ev, b, ","); split(sc, c, ",")
  ns[nc] = n
  for (j = 1; j <= n; j++) { RA[nc, j] = a[j]; EV[nc, j] = b[j] + 0; SC[nc, j] = c[j] + 0; tst += c[j] }
}
END {
  printf "checks %d, moved %d, seconds in starts %.1f\n", nc, nmov, tst
  lever("eval cap 100", "cap", 100); lever("eval cap 200", "cap", 200)
  lever("eval cap 300", "cap", 300); lever("eval cap 500", "cap", 500)
  lever("k = 4", "k", 4); lever("k = 8", "k", 8); lever("k = 12", "k", 12)
  lever("stop after 2 starts reach the fit", "reach", 2)
  lever("stop after 3 starts reach the fit", "reach", 3)
  lever("stop after 4 starts reach the fit", "reach", 4)
  lever("stop if the first 2 starts all reach", "first", 2)
  lever("stop if the first 4 starts all reach", "first", 4)
}' "$1"
