#!/usr/bin/env bash
# the defect decisions' build: roxygenise core (man/ moves only for
# ?frmtmb-certificate), then install core only into rellib-r30
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export REL089_LIB=C:/Users/adf44/source/r/rellib-r30
export R_LIBS="$REL089_LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6"
md5sum man/*.Rd NAMESPACE > dev/rel089-flatfix/rox-d-before.txt
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/rel089-rox.R frmtmb 2>&1 | tail -3
md5sum man/*.Rd NAMESPACE > dev/rel089-flatfix/rox-d-after.txt
diff dev/rel089-flatfix/rox-d-before.txt dev/rel089-flatfix/rox-d-after.txt
bash dev/rel089-install.sh C:/Users/adf44/source/r/rellib-r30 core
echo "INSTALL-D END"
