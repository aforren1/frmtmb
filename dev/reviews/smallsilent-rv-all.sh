#!/bin/bash
# Reviewer of lane smallsilent: every remaining run, as two chains of
# one R process each (2 R processes at most), then a final line.
#   nohup bash smallsilent-rv-all.sh &
D=C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews
cd "$D" || exit 1
LOG=$D/smallsilent-rv-all.log
echo "SMALLSILENT-RV start $(date)" > "$LOG"
C=smallsilent-rv-cover.R
bash smallsilent-rv-drv.sh chainA \
  $C lane rr 200 100 ";;" $C lane pois 200 100 ";;" $C base slope 200 100 ";;" \
  smallsilent-rv-same.R base ";;" smallsilent-rv-same.R lane ";;" \
  smallsilent-rv-gev.R base ";;" smallsilent-rv-gev.R lane ";;" \
  smallsilent-rv-brms.R slope ";;" smallsilent-rv-brms.R mixed &
pa=$!
bash smallsilent-rv-drv.sh chainB \
  $C base rr 200 100 ";;" $C lane crossed 200 100 ";;" \
  smallsilent-rv-anova.R base ";;" smallsilent-rv-anova.R lane ";;" \
  smallsilent-rv-farcdf.R base ";;" smallsilent-rv-farcdf.R lane ";;" \
  smallsilent-rv-brms.R pois ";;" smallsilent-rv-brms.R crossed ";;" \
  smallsilent-rv-brms.R partial &
pb=$!
wait $pa; echo "chainA ended $(date)" >> "$LOG"
wait $pb; echo "chainB ended $(date)" >> "$LOG"
cat smallsilent-rv-out-chainA-drv.txt smallsilent-rv-out-chainB-drv.txt >> "$LOG"
echo "SMALLSILENT-RV done $(date)" >> "$LOG"
