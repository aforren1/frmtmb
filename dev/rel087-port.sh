#!/usr/bin/env bash
# The ported brms suite against brms 2.24.0, run in a copy of the release
# tree while the chain (dev/rel087-chain.sh) still runs: the port's gen
# step rewrites tests/testthat/test-brms-suite-*.R, which the chain's
# phases and its R CMD check read from the release tree. The copy is
# outside the worktree (C:/Users/adf44/source/r/rel087-porttree, no .git,
# no Stan cache: the release tree's cache is shared, content-addressed).
# One R process at a time (the chain holds two). After the chain ends,
# the files the run changed in the copy are copied back
# (dev/rel087-port-back.sh) and the copy is deleted.
#   bash dev/rel087-port.sh > dev/rel087-log/port-driver.txt 2>&1
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel087
C=/c/Users/adf44/source/r/rel087-porttree
export GIT_OPTIONAL_LOCKS=0
if [ ! -d "$C" ]; then
  mkdir -p "$C"
  ( cd "$REL" && tar --exclude=./.git --exclude=./dev/stan-cache \
      --exclude=./dev/ciharden-log --exclude=./dev/ciharden-out \
      --exclude=./dev/rel087-check --exclude=./dev/release/rel0.87.0-sessions \
      --exclude=./dev/release/rel0.87.0g-sessions -cf - . ) | ( cd "$C" && tar -xf - )
  # the ledgers before, from HEAD (the copy has no .git)
  mkdir -p "$C/dev/rel087-log"
  for f in brmsport-ledger.tsv brmsport-bin2-ledger.tsv brmssuite-classified.tsv; do
    git -C "$REL" show HEAD:dev/$f | tr -d '\r' > "$C/dev/rel087-log/${f%.tsv}-before.tsv"
  done
  ( cd "$C" && find . -type f ! -path './dev/rel087-log/*' | sort | xargs md5sum ) > "$C/../rel087-porttree.md5"
fi
echo "copy: $(find "$C" -type f | wc -l) files, $(date '+%F %T')"
export REL087_ROOT=C:/Users/adf44/source/r/rel087-porttree
export REC_JOBS=1
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/stan-cache
bash "$C/dev/rel087-ledger.sh" all; echo "ledger script exit $?"
bash "$C/dev/rel087-bin2.sh" all; echo "bin2 script exit $?"
echo "PORT DRIVER END $(date '+%F %T')"
