#!/usr/bin/env bash
# Lane gp, 6390: summary of dev/gp-gscost.R's log: rows that moved, warning
# changes, wall time by arm and by n.
f=$1
awk '/^GSC/ && !/ERROR/ {k=$3" "$4" "$5; a=$2; ll[a" "k]=$7; cv[a" "k]=$9; w[a" "k]=$11; wall[a" "k]=$13; rows[k]=1}
END {
  nup=0; ndn=0; nw=0; lw=0; bw=0
  for (k in rows) {
    d=ll["lane "k]-ll["base "k]
    if (d>1e-6) {nup++; printf "MOVE %s | lane %.6f c%s %s | base %.6f c%s %s | d %+.6f\n", k, ll["lane "k], cv["lane "k], w["lane "k], ll["base "k], cv["base "k], w["base "k], d}
    if (d< -1e-6) {ndn++; printf "DOWN %s | lane %.6f | base %.6f | d %+.6f\n", k, ll["lane "k], ll["base "k], d}
    if (w["lane "k]!=w["base "k] || cv["lane "k]!=cv["base "k]) {nw++; printf "WCHG %s | lane c%s %s | base c%s %s\n", k, cv["lane "k], w["lane "k], cv["base "k], w["base "k]}
    split(k, p, " "); lw+=wall["lane "k]; bw+=wall["base "k]; ln[p[2]]+=wall["lane "k]; bn[p[2]]+=wall["base "k]; nr++
  }
  printf "SUM rows %d | up %d down %d | warn/code changes %d | wall lane %.1f base %.1f ratio %.3f\n", nr, nup, ndn, nw, lw, bw, lw/bw
  for (n in ln) printf "SUMN n %s wall lane %.1f base %.1f ratio %.3f\n", n, ln[n], bn[n], ln[n]/bn[n]
}' "$f" | sort
