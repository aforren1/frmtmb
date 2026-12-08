#!/bin/sh
# Lane port224's environment for the ported brms suite, sourced by its
# drivers: the lane's library ahead of the round's base build, Rtools at
# the END of PATH (first on PATH, Rscript segfaults under Git Bash), and
# the worktree's Stan cache. PORT224_LIBS overrides the library list
# (the before arm: rellib-r27 alone).
export FRMTMB_PORT_ROOT=C:/Users/adf44/source/r/frmtmb-wt-port224
export FRMTMB_PORT_LIB="${PORT224_LIBS:-C:/Users/adf44/source/r/wt-port224-lib;C:/Users/adf44/source/r/rellib-r27}"
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-port224/dev/stan-cache
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export GIT_OPTIONAL_LOCKS=0
export R_PARALLEL_PORT=11224
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
