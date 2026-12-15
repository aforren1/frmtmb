#!/usr/bin/env bash
# Lane startchk: join-m6 against join-m5, draw by draw: outcome, the
# warning and message classes, the certificate's level. The end values
# recorded in m6 are evidence only, so every one must match.
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
awk -F'\t' '
FNR == 1 { for (i = 1; i <= NF; i++) c[FILENAME, $i] = i; next }
{
  f = FILENAME; key = $1 " " $3
  v = $c[f, "outcome"] "|" $c[f, "wcls"] "|" $c[f, "policy_wcls"] "|" $c[f, "mcls"] "|" $c[f, "cert_level"]
  if (f ~ /m5/) a[key] = v; else b[key] = v
}
END {
  n = 0; d = 0
  for (k in a) { n++; if (!(k in b) || a[k] != b[k]) { d++; print "DIFF " k ": " a[k] " -> " b[k] } }
  for (k in b) if (!(k in a)) { d++; print "ONLY m6 " k }
  print "rows", n, "differ", d
}' $O/join-m5/results.tsv $O/join-m6/results.tsv
