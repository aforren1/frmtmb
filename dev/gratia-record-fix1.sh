#!/usr/bin/env bash
# Lane gratia, fix round 1: the generated blocks of "Fix round 1" in
# dev/gratia-findings.md, read off the logs.
set -u
O=C:/Users/adf44/source/r/frmtmb-wt-gratia/dev/gratia-out
strip() { sed 's/\r$//; s/ *$//'; }
echo "### factor fit (dev/gratia-fac-seeds2.R)"
for v in 0121 0112; do
  echo "-- dev/gratia-out/facseeds2-$v.txt"
  grep -a -E "^(lib|CMX|FACDATA|FRM_CURVE)" "$O/facseeds2-$v.txt" | strip
  grep -a "^SEED" "$O/facseeds2-$v.txt" | awk '{
    for (i = 1; i <= NF; i++) { split($i, a, "="); v[a[1]] = a[2] }
    n++; n1[v["a1"]]++; n2[v["a2"]]++
    th += v["theirs"]; cm += v["cm"]; ab += v["at_b"]; aa += v["at_a"]
    zc = v["z_cm"] + 0; za = v["z_a"] + 0; zb = v["z_b"] + 0
    if (n == 1) { mc = Mc = zc; ma = Ma = za; mb = Mb = zb }
    if (zc < mc) mc = zc; if (zc > Mc) Mc = zc
    if (za < ma) ma = za; if (za > Ma) Ma = za
    if (zb < mb) mb = zb; if (zb > Mb) Mb = zb
  } END {
    printf "draws=%d a1 held=%d failed=%d; a2 held=%d failed=%d\n", n,
      n1["TRUE"], n1["FALSE"], n2["TRUE"], n2["FALSE"]
    printf "mean gratia=%.5f column-mean=%.5f at_a=%.5f at_b=%.5f\n",
      th / n, cm / n, aa / n, ab / n
    printf "z_cm in [%.2f, %.2f]; z_a in [%.2f, %.2f]; z_b in [%.2f, %.2f]\n",
      mc, Mc, ma, Ma, mb, Mb
  }'
done
echo "### first form, without fac in gratia's data, on 0.11.2"
grep -a -E "^(lib|Error)" "$O/facseeds-0112.txt" | strip
echo "### test files (dev/gratia-fix1-tests.sh)"
for f in "$O"/fix1-*-0121.txt "$O"/fix1-*-0112.txt; do
  echo "-- $(basename "$f" .txt)"
  grep -a -E "^(lib|DETAIL (FAIL|ERROR|WARN)|RESULT)" "$f" | strip
done
