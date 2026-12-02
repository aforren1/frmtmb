#!/usr/bin/env bash
# Merge step 3, second pass: dev/rel086-gpdraw2.R on rellib-r25, then on
# rellib-r24, one R process at a time. Final line "GPDRAW2 DRIVER END".
#   nohup bash dev/rel086-gpdraw2.sh > dev/rel086-log/gpdraw2.txt 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
. dev/rel086-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
for l in rellib-r25 rellib-r24; do
  "$RS" dev/rel086-gpdraw2.R C:/Users/adf44/source/r/$l > dev/rel086-log/gpdraw2-$l.txt 2>&1
  echo "$l exit $? $(tail -1 dev/rel086-log/gpdraw2-$l.txt)"
done
echo "GPDRAW2 DRIVER END $(date '+%F %T')"
