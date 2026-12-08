#!/bin/sh
# Record (or, with "tier", run as the gated tier; with "plain", as the
# plain tier, the gate unset) every generated bin-2 file, one R process
# at a time, with lane port224's libraries. Topics after the mode limit
# the run to those topics' files. With PORT224_LIBS set (the before arm,
# dev/port224-env.sh) every log and record name ends in "-before", so
# the arms never overwrite each other and the ledger, which reads
# rec-*.tsv, never reads a before-arm record as a run of the build.
#   sh dev/port224-record.sh record|tier|plain [topic ...] > dev/port224-log/<name>.txt 2>&1
cd "$(dirname "$0")/.." || exit 1
. dev/port224-env.sh
mode=${1:-record}
shift
arm=""
if [ -n "${PORT224_LIBS:-}" ]; then arm="-before"; fi
mkdir -p dev/brmsport-bin2-log
echo "START $mode$arm $(date '+%F %T') FRMTMB_PORT_LIB=$FRMTMB_PORT_LIB"
for f in dev/brmsport-bin2/*/test-brms-suite-bin2-*.R; do
  pkg=$(basename "$(dirname "$f")")
  topic=$(basename "$f" .R | sed 's/^test-brms-suite-bin2-//')
  if [ $# -gt 0 ]; then
    case " $* " in *" $topic "*) ;; *) continue ;; esac
  fi
  t0=$(date +%s)
  if [ "$mode" = record ]; then
    log="dev/brmsport-bin2-log/run-$pkg-$topic$arm.txt"
    if [ -n "$arm" ]; then
      rec="dev/port224-log/rec-$pkg-$topic$arm.tsv"
    else
      rec="dev/brmsport-bin2-log/rec-$pkg-$topic.tsv"
    fi
    "$RS" dev/brmsport-bin2-run.R "$pkg" "$f" "$rec" > "$log" 2>&1
  elif [ "$mode" = plain ]; then
    log="dev/brmsport-bin2-log/plain-$pkg-$topic$arm.txt"
    FRMTMB_PORT_TIER=plain "$RS" dev/brmsport-bin2-run.R "$pkg" "$f" \
      > "$log" 2>&1
  else
    log="dev/brmsport-bin2-log/tier-$pkg-$topic$arm.txt"
    "$RS" dev/brmsport-bin2-run.R "$pkg" "$f" > "$log" 2>&1
  fi
  echo "exit $? $pkg $topic $(( $(date +%s) - t0 ))s"
  grep -h "^lib:" "$log"
  grep -h "^RESULT" "$log" || echo "NO RESULT $pkg $topic"
  grep -h -A 30 "^FAILING BLOCK" "$log"
done
echo "END $mode$arm $(date '+%F %T')"
