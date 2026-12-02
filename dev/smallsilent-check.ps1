# Lane smallsilent: R CMD build and R CMD check --as-cran of frmtmb from
# this worktree, inside dev/smallsilent-check/, with vignettes and the
# manual (see dev/release/run-check.ps1 for why neither is skipped).
#   powershell -File dev/smallsilent-check.ps1
$ErrorActionPreference = "Stop"
$WT  = "C:/Users/adf44/source/r/frmtmb-wt-smallsilent"
$R   = "C:/Program Files/R/R-4.6.1/bin/R.exe"
$OUT = "$WT/dev/smallsilent-check"
$LOG = "$OUT/check.log"
$env:R_LIBS = "C:/Users/adf44/source/r/wt-smallsilent-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
$env:NOT_CRAN = "true"
$env:R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win"
$env:FRMTMB_STAN_CACHE = "$WT/dev/stan-cache"
$env:_R_CHECK_CRAN_INCOMING_REMOTE_ = "FALSE"
$env:RSTUDIO_PANDOC = "C:\Program Files\RStudio\resources\app\bin\quarto\bin\tools"
$env:PATH = "C:\Program Files\RStudio\resources\app\bin\quarto\bin\tools;C:\Users\adf44\AppData\Roaming\TinyTeX\bin\windows;" + $env:PATH + ";C:\rtools45\usr\bin;C:\rtools45\x86_64-w64-mingw32.static.posix\bin"
if (Test-Path $OUT) { Remove-Item -Recurse -Force $OUT }
New-Item -ItemType Directory -Force $OUT | Out-Null
# which build the check reads, as the test logs say it
$ver = (Select-String -Path "C:/Users/adf44/source/r/wt-smallsilent-lib/frmtmb/DESCRIPTION" -Pattern "^Version:").Line
Add-Content -Path $LOG -Value ("lib: R_LIBS=" + $env:R_LIBS + "; first library frmtmb " + $ver + "; source " + $WT)
$ErrorActionPreference = "Continue"
Push-Location $OUT
& $R CMD build $WT 2>&1 | Out-File -FilePath $LOG -Append -Encoding utf8
$tgz = Get-ChildItem -Path $OUT -Filter "frmtmb_*.tar.gz" | Select-Object -Last 1
if ($tgz) {
  & $R CMD check --as-cran $tgz.FullName 2>&1 | Out-File -FilePath $LOG -Append -Encoding utf8
  Add-Content -Path $LOG -Value "CHECK DONE"
} else {
  Add-Content -Path $LOG -Value "NO TARBALL BUILT"
}
Pop-Location
