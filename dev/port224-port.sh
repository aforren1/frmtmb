#!/bin/sh
# Lane port224's whole bin-2 pass after a record: verdicts, ledger and
# generator (dev/port224-post.sh), then a second generator run that must
# reproduce every generated file byte for byte, then the gated tier and
# the plain tier on the lane build, and the gated tier of the log_lik
# and posterior_predict files on the base build alone (the before arm:
# the rows the lane's fix turns into passes must fail there).
#   sh dev/port224-port.sh <tag> > dev/port224-log/port-<tag>.txt 2>&1
cd "$(dirname "$0")/.." || exit 1
tag=${1:-final}
sh dev/port224-post.sh "$tag" > "dev/port224-log/post-$tag.txt" 2>&1
cat "dev/port224-log/post-$tag.txt"
. dev/port224-env.sh
snap=dev/port224-log/gen-snap-$tag
rm -rf "$snap"
mkdir -p "$snap"
cp -r dev/brmsport-bin2/frmtmb dev/brmsport-bin2/frmtmb.sample "$snap/"
"$RS" dev/brmsport-bin2-gen.R > "dev/port224-log/gen2-$tag.txt" 2>&1
echo "second gen exit $?"
for f in dev/brmsport-bin2/*/test-brms-suite-bin2-*.R; do
  s="$snap/$(basename "$(dirname "$f")")/$(basename "$f")"
  if cmp -s "$f" "$s"; then echo "REPRODUCED $f"; else echo "NOT REPRODUCED $f"; fi
done
n_new=$(ls dev/brmsport-bin2/*/test-brms-suite-bin2-*.R | wc -l)
n_old=$(ls "$snap"/*/test-brms-suite-bin2-*.R | wc -l)
echo "files: $n_new now, $n_old in the snapshot"
sh dev/port224-record.sh tier
sh dev/port224-record.sh plain
PORT224_LIBS=C:/Users/adf44/source/r/rellib-r27 \
  sh dev/port224-record.sh tier log_lik posterior_predict
echo "PORT DRIVER END $(date '+%F %T')"
