#!/usr/bin/env bash
# install the scratch copy into the scratch library
S=C:/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad
export R_LIBS="$S/lib;C:/Users/adf44/source/r/rellib-r30;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library="$S/lib" --no-multiarch --no-test-load "$S/pkg" 2>&1 | grep -E 'DONE|ERROR|Error|WARN' | head -8
