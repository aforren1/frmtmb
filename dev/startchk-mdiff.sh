#!/usr/bin/env bash
# Lane startchk: two [JOIN] runs draw by draw: outcome, the warning and
# message classes, the certificate's level, the start check's refit.
#   bash dev/startchk-mdiff.sh <join-a> <join-b>
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
awk -F'\t' -v A="$1" '
FNR == 1 { for (i = 1; i <= NF; i++) c[FILENAME, $i] = i; next }
{
  f = FILENAME; key = $1 " " $3
  ev = $c[f, "starts_ev"]; rf = "?"; if (match(ev, /;refit=[a-z]+/)) rf = substr(ev, RSTART + 7, RLENGTH - 7)
  if (ev == "" || ev == "NA") rf = "-"
  v = $c[f, "outcome"] "|" $c[f, "wcls"] "|" $c[f, "policy_wcls"] "|" $c[f, "mcls"] "|" $c[f, "cert_level"] "|refit=" rf
  if (f == A "/results.tsv") a[key] = v; else b[key] = v
}
END {
  n = 0; d = 0
  for (k in a) { n++; if (!(k in b) || a[k] != b[k]) { d++; print "DIFF " k ": " a[k] " -> " b[k] } }
  for (k in b) if (!(k in a)) { d++; print "ONLY b " k }
  print "rows", n, "differ", d
}' $1/results.tsv $2/results.tsv | LC_ALL=C sort
