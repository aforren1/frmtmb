#!/usr/bin/env bash
# Lane aldglobal2, fix round: the measurements for the review's findings,
# never more than two R processes at once.
#   nohup bash dev/aldglobal2-fixrun.sh > dev/aldglobal2-out/fixrun.txt 2>&1 &
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal2
cd "$ROOT"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/aldglobal2-out
RV=dev/reviews
echo "FIXRUN start $(date)"
# 1. the skewed table, base and lane side by side (interleaved: the two
#    arms run at the same time over the same list)
"$R" dev/aldglobal2-skewtab.R base gauss,exp,lnorm,t3,zout,chisq 1:8 > $O/skew-base.txt 2>&1 &
"$R" dev/aldglobal2-skewtab.R lane gauss,exp,lnorm,t3,zout,chisq 1:8 > $O/skew-lane.txt 2>&1
wait
echo "STEP1 DONE $(date)"
# 2. the review's edge cases where the cap mattered: 12 rows and design E
#    at 20000 rows, and the default fits of its HIGH 2 table
"$R" $RV/aldglobal2-rv-edge.R base small,E1n20000 > $O/edge-base.txt 2>&1 &
"$R" $RV/aldglobal2-rv-edge.R lane small,E1n20000 > $O/edge-lane.txt 2>&1
wait
for c in "lnorm 1" "chisq 1" "zout 1"; do
  set -- $c
  "$R" $RV/aldglobal2-rv-lnorm.R base $1 $2 > $O/dflt-base-$1-$2.txt 2>&1 &
  "$R" $RV/aldglobal2-rv-lnorm.R lane $1 $2 > $O/dflt-lane-$1-$2.txt 2>&1
  wait
done
echo "STEP2 DONE $(date)"
# 3. frm_bootstrap(), base and lane alternated (the review's drv3)
for rep in 1 2; do
  for arm in base lane; do
    "$R" $RV/aldglobal2-rv-boot.R $arm 200 20 1 > $O/boot-$arm-200-r$rep.txt 2>&1
  done
done
for arm in base lane; do
  "$R" $RV/aldglobal2-rv-boot.R $arm 1000 5 1 > $O/boot-$arm-1000.txt 2>&1
done
echo "STEP3 DONE $(date)"
# 4. the quadrature route: the review's models and the nested 2000 rows
"$R" $RV/aldglobal2-rv-route.R base > $O/route-base.txt 2>&1 &
"$R" $RV/aldglobal2-rv-route.R lane > $O/route-lane.txt 2>&1
wait
"$R" $RV/aldglobal2-rv-nest2000.R base > $O/nest2000-base.txt 2>&1 &
"$R" $RV/aldglobal2-rv-nest2000.R lane > $O/nest2000-lane.txt 2>&1
wait
echo "STEP4 DONE $(date)"
# 5. fits the change must not move (LOW 6)
"$R" $RV/aldglobal2-rv-same.R base > $O/same-base.txt 2>&1 &
"$R" $RV/aldglobal2-rv-same.R lane > $O/same-lane.txt 2>&1
wait
echo "STEP5 DONE $(date)"
# 6. the cost on design E at 200, 1000 and 5000 rows; the multi-start
#    table on the final search
"$R" dev/aldglobal2-cost.R lane E 200 1:5 3 > $O/cost5-lane-E200.txt 2>&1 &
"$R" dev/aldglobal2-cost.R lane E 1000 1:3 1 > $O/cost5-lane-E1000.txt 2>&1
wait
"$R" dev/aldglobal2-cost.R lane E 5000 1:2 1 > $O/cost5-lane-E5000.txt 2>&1 &
"$R" dev/aldglobal2-multistart.R lane E 1:40 > $O/ms3-lane-E.txt 2>&1
wait
"$R" dev/aldglobal2-multistart.R lane Q,B,T,W 1:20 > $O/ms3-lane-QBTW.txt 2>&1 &
"$R" dev/aldglobal2-ulps.R lane "c(18, 2, 22)" > $O/ulps3-lane.txt 2>&1
wait
echo "STEP6 DONE $(date)"
# 7. the touched test files, lane then base
export NOT_CRAN=true
printf 'frmtmb tests/testthat/test-ald-fixed.R\nfrmtmb tests/testthat/test-ald-laplace.R\nfrmtmb tests/testthat/test-families-quantile.R\nfrmtmb tests/testthat/test-compat.R\n' > dev/aldglobal2-jobs-key.txt
bash dev/aldglobal2-key.sh key4 > $O/key4-driver.txt 2>&1
cat dev/release/aldglobal2-key4-lane.log dev/release/aldglobal2-key4-base.log
echo "STEP7 DONE $(date)"
echo "FIXRUN DONE"
