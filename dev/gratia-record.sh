#!/usr/bin/env bash
# Lane gratia: print the generated blocks of dev/gratia-findings.md from
# the lane's logs, so every number in the record is read off a log.
set -u
O=C:/Users/adf44/source/r/frmtmb-wt-gratia/dev/gratia-out
R=C:/Users/adf44/source/r/frmtmb-wt-gratia/dev/release
echo "### arms (dev/gratia-arms.R)"
for v in 0112 0121; do
  echo "-- $O/arms-$v.txt"
  grep -a -E "^(lib|ARM|SE|GRATIA|FRM_CURVE)" "$O/arms-$v.txt"
done
echo "### design (dev/gratia-design.R)"
grep -a -E "^(lib|VCOV|DESIGN|SHARED)" "$O/design.txt"
echo "### eps (dev/gratia-eps.R)"
grep -a -E "^(lib|D2)" "$O/eps-0121.txt"
echo "### four arms (dev/gratia-fourarms.sh)"
for t in old-0121 old-0112 new-0121 new-0112; do
  echo "-- $t"
  grep -a -E "^(lib|DETAIL|RESULT)" "$O/four-$t.txt"
done
echo "### seeds (dev/gratia-seeds.R)"
for v in 0121 0112; do
  echo "-- $O/seeds-$v.txt"
  grep -a "^lib" "$O/seeds-$v.txt"
  grep -a "^SEED" "$O/seeds-$v.txt" | awk '{
    for (i = 1; i <= NF; i++) { split($i, a, "="); v[a[1]] = a[2] }
    n++; n1[v["a1"]]++; n2[v["a2"]]++
    zn = v["z_new"] + 0; zo = v["z_old"] + 0
    if (n == 1 || zn < mn) mn = zn; if (n == 1 || zn > mx) mx = zn
    if (n == 1 || zo < mno) mno = zo; if (n == 1 || zo > mxo) mxo = zo
  } END {
    printf "draws=%d a1 held=%d failed=%d; a2 held=%d failed=%d; ", n,
      n1["TRUE"], n1["FALSE"], n2["TRUE"], n2["FALSE"]
    printf "z_new in [%.2f, %.2f]; z_old in [%.2f, %.2f]\n", mn, mx, mno, mxo
  }'
done
for t in "$@"; do
  echo "### tier $t"
  L="$R/$t.log"
  [ -f "$L" ] || { echo "no log $L"; continue; }
  grep -a -E "^(== .* files ==|NO RESULT)" "$L"
  tail -1 "$L"
  grep -a "^RESULT" "$L" | awk '{
    for (i = 3; i <= NF; i++) { split($i, a, "="); s[a[1]] += a[2] }
    if ($0 ~ /fail=[1-9]|err=[1-9]|warn=[1-9]|LOADERROR/) bad = bad "\n  " $0
  } END {
    printf "sum pass=%d fail=%d err=%d skip=%d warn=%d%s\n", s["pass"],
      s["fail"], s["err"], s["skip"], s["warn"], bad
  }'
done
echo "### ratios (from arms-0121.txt)"
awk '/^ARM/{split($3,a,"="); c[substr($2,1,1)]=a[2]} /^GRATIA/{split($3,g,"="); s+=g[2]; n++}
  END{printf "A/C=%.4f B/A=%.4f B/C=%.4f gratia0121_mean=%.5f\n", c["A"]/c["C"], c["B"]/c["A"], c["B"]/c["C"], s/n}' \
  "$O/arms-0121.txt"
awk '/^GRATIA/{split($3,g,"="); s+=g[2]; n++} END{printf "gratia0112_mean=%.5f\n", s/n}' "$O/arms-0112.txt"
