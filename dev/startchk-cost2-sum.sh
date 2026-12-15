#!/usr/bin/env bash
# Lane startchk: summarize dev/startchk-out/cost2-<vignette>.checks (one
# line per start check, from dev/startchk-cost2.R): totals, where the
# time goes (starts that reach the fit, starts that never do, starts at
# the evaluation cap, reading, the refit, the rest), and the top checks.
# Fields are found by their labels: a formula can hold " | ".
#   bash dev/startchk-cost2-sum.sh <file.checks> [top]
f=$1
top=${2:-12}
awk -v top=$top '
function grab(re, off,   s) { if (match(line, re)) return substr(line, RSTART + off, RLENGTH - off); return "" }
{
  line = $0; n++
  s = grab("^CHECK [0-9.]+", 6) + 0
  kk = grab("[|] k [0-9]+", 4)
  moved = grab("moved [A-Z]+", 6); gain = grab("gain [^ ]+", 5)
  reach = grab("reach [0-9NA]+", 6); refit = grab("refit [a-z]+ failed", 6); sub(/ failed/, "", refit)
  st = grab("[|] starts [0-9.]+", 9) + 0; rd = grab("read [0-9.]+", 5) + 0
  rf = grab("refit [0-9.]+ [|]", 6); sub(/ [|]/, "", rf); rf += 0
  cap = grab("at cap [0-9]+", 7) + 0
  ra = grab("[|] reach_at [^|]*", 11); nra = split(ra, R, ",")
  ev = grab("[|] evals [0-9][^|]*", 8); split(ev, E, ",")
  sc = grab("[|] sec [^|]*", 6); split(sc, S, ",")
  nm = grab("nomax [^|]*", 6); gsub(/ /, "", nm)
  fm = line; sub(/^CHECK [0-9.]+ s [|] /, "", fm); sub(/ [|] [^|]* [|] tier .*$/, "", fm); gsub(/  +/, " ", fm)
  tot += s; tst += st; trd += rd; trf += rf
  for (i = 1; i <= nra; i++) {
    if (R[i] ~ /-/) never += S[i]; else reachs += S[i]
    if (E[i] + 0 >= 1000) capsec += S[i]
  }
  if (nm != "") nnomax++
  if (moved == "TRUE") { nmov++; movs += s }
  ncap += cap
  line_[n] = sprintf("%8.2f s | moved %-5s gain %-8s reach %-3s refit %-5s | starts %6.2f read %5.2f refit %6.2f | evals max %s | %s", s, moved, gain, reach, refit, st, rd, rf, grab("max [0-9]+", 4), substr(fm, 1, 70))
  sec[n] = s
}
END {
  printf "checks %d (no-maximum skips %d); seconds %.1f: starts %.1f (reaching %.1f, never reaching %.1f, of which at the cap %.1f), read %.1f, refit %.1f, rest %.1f\n", n, nnomax, tot, tst, reachs, never, capsec, trd, trf, tot - tst - trd - trf
  printf "moved %d (%.1f s in their checks); starts at the cap %d\n", nmov, movs, ncap
  for (i = 1; i <= n; i++) idx[i] = i
  for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) if (sec[idx[j]] > sec[idx[i]]) { x = idx[i]; idx[i] = idx[j]; idx[j] = x }
  c = 0
  for (i = 1; i <= n && i <= top; i++) { c += sec[idx[i]]; print line_[idx[i]] }
  printf "top %d: %.1f s of %.1f (%.2f)\n", (n < top ? n : top), c, tot, (tot > 0 ? c / tot : 0)
  for (i = 1; i <= n; i++) { if (sec[i] >= 10) { n10++; s10 += sec[i] } else if (sec[i] >= 1) { n1++; s1 += sec[i] } else { n0++; s0 += sec[i] } }
  printf "checks >= 10 s: %d (%.1f s); 1 to 10 s: %d (%.1f s); < 1 s: %d (%.1f s)\n", n10, s10, n1, s1, n0, s0
}' "$f"
