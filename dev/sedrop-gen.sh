#!/usr/bin/env bash
# Lane sedrop: fill the generated blocks of dev/sedrop-findings.md from
# the logs. A block is the text between "<!-- gen:NAME -->" and
# "<!-- /gen:NAME -->"; each is replaced by the output of its command.
#   bash dev/sedrop-gen.sh
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop || exit 1
O=dev/sedrop-out
F=dev/sedrop-findings.md
gen() {
  # gen NAME: stdin is the block's new text
  local name="$1" tmp
  tmp=$(mktemp)
  cat > "$tmp"
  perl -e '
    my ($name, $txtf, $f) = @ARGV;
    local $/; open(my $t, "<", $txtf) or die; my $txt = <$t>; close $t;
    open(my $h, "<", $f) or die; my $s = <$h>; close $h;
    $s =~ s/(<!-- gen:\Q$name\E -->\n).*?(<!-- \/gen:\Q$name\E -->)/$1```\n$txt```\n$2/s
      or warn "no block $name\n";
    open($h, ">", $f) or die; print $h $s; close $h;
  ' "$name" "$tmp" "$F"
  rm -f "$tmp"
}
rows() {
  # rows <results.tsv>: k, outcome, se_rel, wcls per draw
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    {print $c["outcome"], "wcls=" $c["wcls"], "se_lost_wrong=" $c["se_lost_wrong"]}' "$1" |
    sort | uniq -c
}
sed -n '/^frmtmb/p;/^== R2/,$p' dev/sedrop-repro-r2-before.log | gen r2-before
sed -n '/^frmtmb/p;/^== R2/,$p' dev/sedrop-repro-r2-after.log | gen r2-after
cat dev/sedrop-probe2-before.log | gen zoib-before
cat dev/sedrop-probe2-after.log | gen zoib-after
cat dev/sedrop-probe3.log | gen zoib-seed3
{
  echo "0.88.0 (rellib-r29):"; grep "^frmtmb\|s  " $O/sep-before.log; rows $O/sep-before/results.tsv
  echo "lane build:"; grep "^frmtmb\|s  " $O/sep-after.log; rows $O/sep-after/results.tsv
  echo "lane build, se_rel over the 20 draws (min, max):"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {print $c["se_rel"]}' \
    $O/sep-after/results.tsv | sort -g | sed -n '1p;$p'
} | gen sep-corpus
{
  echo "0.88.0 (rellib-r29):"; grep "^frmtmb" $O/sep-twin-before.log; grep "^separation" $O/sep-twin-before.log
  echo "lane build:"; grep "^frmtmb" $O/sep-twin-after.log; grep "^separation" $O/sep-twin-after.log
} | gen sep-twin
{ echo "0.88.0:"; cat dev/sedrop-probe1-before.log; echo "lane build:"; cat dev/sedrop-probe1-after.log; } | gen probe1
{
  for a in before after; do
    for t in prec sepp; do
      echo "-- $a $t"
      grep -a "^lib:\|^RESULT" $O/t-$t-$a.log
      grep -a "^  \[" $O/t-$t-$a.log | cut -c1-160 | sort | uniq -c
    done
  done
} | gen tests
{
  for v in 026 032; do
    for t in prec sepp; do grep -a "^R:\|^RESULT" $O/ob$v-$t.log; done
  done
} | gen openblas
if [ -f $O/join-compare.log ]; then cat $O/join-compare.log | gen join; fi
if [ -f $O/files/results.log ]; then
  {
    awk '{p=$1; n[p]++; for(i=1;i<=NF;i++){ if($i ~ /^pass=/){split($i,a,"="); ps[p]+=a[2]} if($i ~ /^fail=/){split($i,a,"="); fl[p]+=a[2]} if($i ~ /^error=/){split($i,a,"="); er[p]+=a[2]} if($i ~ /^skip=/){split($i,a,"="); sk[p]+=a[2]} if($i ~ /^warn=/){split($i,a,"="); wn[p]+=a[2]} } }
      END{for(p in n) if (p != "FILES") printf "%-16s files=%d pass=%d fail=%d error=%d skip=%d warn=%d\n", p, n[p], ps[p], fl[p], er[p], sk[p], wn[p]}' $O/files/results.log | sort
    grep -v " fail=0 error=0 " $O/files/results.log | grep -v "^FILES" || true
    tail -n 1 $O/files/results.log
    echo "lib lines not naming the lane's frmtmb:"
    grep -a -h "^lib:" $O/files/*.txt | grep -vc "frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib$" || true
  } | gen files
fi
if [ -f $O/sessions/summary.log ]; then
  {
    cat $O/sessions/summary.log
    echo "LEAK lines without a bracketed tag (with load of ..., extension session state):"
    grep -a -h "^LEAK" $O/sessions/*.txt | grep -vc "\[" || true
    echo "LEAK lines in all (each tagged):"
    grep -a -h "^LEAK" $O/sessions/*.txt | wc -l
    echo "LEAK lines from the two new test files:"
    grep -a -h "^LEAK" $O/sessions/*.txt | grep -c "precedence\|separation-prior" || true
    echo "frmtmb lib lines in the sessions:"
    grep -a -h "^lib: frmtmb " $O/sessions/*.txt | sort | uniq -c
  } | gen sessions
fi
if [ -f $O/provenance.log ]; then cat $O/provenance.log | gen provenance; fi
if [ -f dev/sedrop-check/frmtmb/check.log ]; then
  grep -E "^Status:|WARNING|NOTE" dev/sedrop-check/frmtmb/check.log | gen check
fi
weak_part() {
  # the first part of the wrapped table: header and the draw-0 rows
  awk 'NR == 1 {print; next} /^ scale k/ {print; on = 1; next}
       on && NF >= 10 && $2 == 0 {print} /^ +lost/ {on = 0}' "$1"
  echo "fits with frmtmb_separation: $(grep -c frmtmb_separation "$1") of 30"
  echo "fits with a lost-SE warning (frmtmb_warning): $(grep -c 'frmtmb_warning' "$1") of 30"
  echo "fits naming (Intercept) and z: $(grep -c '(Intercept) z$' "$1") of 30"
}
{ echo "rellib-r29:"; weak_part $O/weak-base.log; echo "lane build:"; weak_part $O/weak-lane.log; } | gen weak
{ cat $O/gamma-before.log; echo; cat $O/gamma-after.log; } | gen gamma
if [ -f $O/join2-compare.log ]; then cat $O/join2-compare.log | gen join2; fi
if [ -f $O/files2/results.log ]; then
  {
    awk '$1 == "frmtmb" {n++; for(i=1;i<=NF;i++){ split($i,a,"="); if(a[1]=="pass") ps+=a[2]; if(a[1]=="fail") fl+=a[2]; if(a[1]=="error") er+=a[2]; if(a[1]=="skip") sk+=a[2]; if(a[1]=="warn") wn+=a[2]} }
      END{printf "frmtmb files=%d pass=%d fail=%d error=%d skip=%d warn=%d\n", n, ps, fl, er, sk, wn}' $O/files2/results.log
    grep -v " fail=0 error=0 " $O/files2/results.log | grep -v "^FILES" || true
    tail -n 1 $O/files2/results.log
    echo "lib lines not naming the lane's frmtmb:"
    grep -a -h "^lib:" $O/files2/*.txt | grep -vc "frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib$" || true
  } | gen files2
fi
if [ -f $O/sessions2/summary.log ]; then
  {
    cat $O/sessions2/summary.log
    echo "LEAK lines without a bracketed tag:"
    grep -a -h "^LEAK" $O/sessions2/*.txt | grep -vc "\[" || true
    echo "LEAK lines from the two new test files:"
    grep -a -h "^LEAK" $O/sessions2/*.txt | grep -c "precedence\|separation-prior" || true
    echo "frmtmb lib lines in the sessions:"
    grep -a -h "^lib: frmtmb " $O/sessions2/*.txt | sort | uniq -c
  } | gen sessions2
fi
if ls $O/ob2-*-se-precedence.log > /dev/null 2>&1; then
  for f in $O/ob2-0.3.26-se-precedence.log $O/ob2-0.3.26-separation-prior.log \
           $O/ob2-0.3.32-se-precedence.log $O/ob2-0.3.32-separation-prior.log; do
    [ -f "$f" ] && grep -a "^R:\|^RESULT" "$f"
  done | gen ob2
fi
if [ -f $O/check2.log ] && [ -f dev/sedrop-check/frmtmb/00check.log ]; then
  { grep -a -E "^Status:" $O/check2.log; grep -a -A1 "NOTE$\|WARNING$" dev/sedrop-check/frmtmb/00check.log; } | gen check2
fi
echo "GEN DONE"
