#!/usr/bin/env bash
# Lane startchk: the cost table from dev/startchk-cost.R's two TSVs (no
# R process): per vignette and per example, seconds with the check on
# and off, the fits that ran the check and the seconds in it, and the
# totals. Rows over 1 s either way, and every row with a check, print.
#   bash dev/startchk-cost-sum.sh dev/startchk-out/cost-on.tsv dev/startchk-out/cost-off.tsv
awk -F'\t' '
FNR == 1 { next }
NR == FNR { key = $1 "\t" $2; on[key] = $4; chk[key] = $5; cs[key] = $6; err[key] = $7; order[++n] = key; next }
{ key = $1 "\t" $2; off[key] = $4; erroff[key] = $7 }
END {
  printf "%-8s %-42s %9s %9s %6s %7s %9s %6s\n", "kind", "name", "on_s", "off_s", "ratio", "checks", "check_s", "share"
  for (i = 1; i <= n; i++) {
    k = order[i]; split(k, p, "\t")
    t[p[1], "on"] += on[k]; t[p[1], "off"] += off[k]; t[p[1], "chk"] += chk[k]; t[p[1], "cs"] += cs[k]
    if (chk[k] > 0 || on[k] > 1 || off[k] > 1 || err[k] != "" || erroff[k] != "") {
      printf "%-8s %-42s %9.2f %9.2f %6.2f %7d %9.2f %6.2f %s %s\n", p[1], p[2], on[k], off[k],
        (off[k] > 0 ? on[k] / off[k] : 0), chk[k], cs[k], (on[k] > 0 ? cs[k] / on[k] : 0),
        (err[k] != "" ? "ERR_ON:" err[k] : ""), (erroff[k] != "" ? "ERR_OFF:" erroff[k] : "")
    }
  }
  for (kd in kinds) {}
  split("vignette example", ks, " ")
  for (j = 1; j <= 2; j++) {
    kd = ks[j]
    printf "TOTAL %-8s on %.1f s off %.1f s ratio %.2f checks %d check_s %.1f share %.2f\n", kd,
      t[kd, "on"], t[kd, "off"], (t[kd, "off"] > 0 ? t[kd, "on"] / t[kd, "off"] : 0),
      t[kd, "chk"], t[kd, "cs"], (t[kd, "on"] > 0 ? t[kd, "cs"] / t[kd, "on"] : 0)
  }
}' "$1" "$2"
