#!/usr/bin/env bash
# Reviewer: test-cert-flat.R and test-cert.R without tracer, review build then rellib-r31; then
# the lane's spatial against the 0.89.1 core, and the join recount. Two R processes at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-certlow
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/certlow-rev-out
"$R" dev/certlow-rev-run.R rev frmtmb tests/testthat/test-cert-flat.R $O/none1.tsv notrace > $O/clean-rev-cert-flat.log 2>&1 &
"$R" dev/certlow-rev-run.R rev frmtmb tests/testthat/test-cert.R $O/none2.tsv notrace > $O/clean-rev-cert.log 2>&1 &
wait
"$R" dev/certlow-rev-run.R base frmtmb tests/testthat/test-cert-flat.R $O/none3.tsv notrace > $O/clean-base-cert-flat.log 2>&1 &
"$R" dev/certlow-rev-run.R base frmtmb tests/testthat/test-cert.R $O/none4.tsv notrace > $O/clean-base-cert.log 2>&1 &
wait
"$R" dev/certlow-rev-mixed.R > $O/mixed-sar.log 2>&1 &
"$R" dev/certlow-rev-join.R > $O/join.log 2>&1 &
wait
echo CLEAN-ALL-DONE
