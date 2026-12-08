#!/usr/bin/env bash
# Lane seremeas, second fix round of 2026-12-06: the review's scripts and the
# test designs (dev/seremeas-rvrun2.sh), the 63 latent-residual and SE
# files, every suite one file per process (traced, core and extensions),
# the sessions, the SE files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK,
# and R CMD check --as-cran with the vignettes built; one stage after
# another, two R processes at most. Last line "SEREMEAS FIXROUND2 DONE".
#   nohup bash dev/seremeas-fixround.sh > dev/seremeas-fixround2.log 2>&1 &
WT=/c/Users/adf44/source/r/frmtmb-wt-seremeas
cd "$WT" || exit 1
bash dev/seremeas-rvrun2.sh
for s in 5 1 2 3; do bash dev/seremeas-validate5.sh $s | grep -v "SEREMEAS DONE"; done
rm -rf "$WT/dev/ciharden-out"
bash dev/seremeas-validate5.sh 4 | grep -v "SEREMEAS DONE"
echo "SEREMEAS FIXROUND2 DONE $(date '+%F %T')"
