#!/bin/bash
# Review of lane gpby, short check: the current build's rerun (sc-*.log)
# against the lane's m3 column (mg-rv-*.log) and the base (grid-g*-before.log).
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
o=dev/reviews/gpby-rv-out
cat dev/gpby-r87-out/mg-rv-a.log dev/gpby-r87-out/mg-rv-b.log | awk '/^MG rv /{
  split($0, p, "|"); split(p[1], k, " "); key = k[3]" "k[4]" "k[5]" "k[6]
  split(p[4], a, " "); print "M3", key, a[2], a[3], a[4]; split(p[6], r, " "); print "REFM", key, r[2]}' > $o/sc-m3.txt
cat $o/grid-g1-before.log $o/grid-g2-before.log | awk '/^GRID .*\|/{split($0, p, "|"); split(p[1], k, " ");
  split(p[2], a, " "); print "BASE", k[2]" "k[3]" "k[4]" "k[5], a[2], a[3], a[4], a[5], a[6]}' > $o/sc-base.txt
cat $o/sc-a.log $o/sc-a2.log $o/sc-b.log | awk '/^SC .*\|/{split($0, p, "|"); split(p[1], k, " ");
  split(p[2], a, " "); split(p[4], q, " "); split(p[5], r, " ");
  print "SCR", k[2]" "k[3]" "k[4]" "k[5], a[2], a[4], a[6], q[2], r[2]}' > $o/sc-cur.txt
awk 'FILENAME ~ /sc-m3/ && $1 == "M3" {m3[$2" "$3" "$4" "$5] = $6; m3w[$2" "$3" "$4" "$5] = $7" "$8}
     FILENAME ~ /sc-m3/ && $1 == "REFM" {ref[$2" "$3" "$4" "$5] = $6}
     FILENAME ~ /sc-base/ {b[$2" "$3" "$4" "$5] = $6; bw[$2" "$3" "$4" "$5] = $8}
     FILENAME ~ /sc-cur/ {K = $2" "$3" "$4" "$5; n++;
       if (K in m3) {nm++; d = $6 - m3[K]; if (d > 1e-6 || d < -1e-6) {nd++; printf "DIFFM3 %s cur %s m3 %s d %.2e\n", K, $6, m3[K], d}}
       if (K in b) {nb++; d = $6 - b[K]; if (d < -1e-3) {dn++; printf "DOWN %s cur %s base %s\n", K, $6, b[K]} if (d > 1e-3) up++}
       if ($9 == "TRUE") {np++; printf "PROOF %s ll %s conv %s w %s ref %s gap %s\n", K, $6, $7, $8, $10, ($10 == "NA" ? "NA" : $10 - $6)}
       if ($7 != "0" && $9 != "TRUE") nc++}
     END {printf "SCSUM rows %d | in m3 %d differ>1e-6 %d | in base %d up %d down %d | proof fired %d | code!=0 warned %d\n", n, nm, nd+0, nb, up+0, dn+0, np+0, nc+0}' \
  $o/sc-m3.txt $o/sc-base.txt $o/sc-cur.txt
