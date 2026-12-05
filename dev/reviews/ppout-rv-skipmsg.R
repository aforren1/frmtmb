# Reviewer short check: the skip text testthat writes for an absent
# package, which .github/scripts/skip-gate.sh matches.
.libPaths(c("C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("testthat", as.character(packageVersion("testthat")), "\n")
r <- tryCatch(testthat::skip_if_not_installed("zzNoSuchPkg"),
              condition = function(e) conditionMessage(e))
cat("skip message:", r, "\n")
