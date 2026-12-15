#!/usr/bin/env bash
# Review build: copy the package (no dev/, extensions/), roxygenise the copy,
# report man/ drift against the worktree, install into the review lib.
set -e
WT=C:/Users/adf44/source/r/frmtmb-wt-runoff
SRC=$WT/dev/runoff-rev-src/frmtmb
LIB=C:/Users/adf44/source/r/wt-runoff-rev-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
rm -rf "$WT/dev/runoff-rev-src"; mkdir -p "$SRC"
cd "$WT"
for f in DESCRIPTION NAMESPACE NEWS.md R man inst tests vignettes data .Rbuildignore; do
  [ -e "$f" ] && cp -r "$f" "$SRC/"
done
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/runoff-rev-roxy.R "$SRC"
echo "MAN DRIFT:"; diff -r "$WT/man" "$SRC/man" && echo "none"
diff "$WT/NAMESPACE" "$SRC/NAMESPACE" && echo "NAMESPACE same"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$SRC"
echo "REV BUILD DONE"
