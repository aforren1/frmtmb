# Lane ordbeta: every frm_compat() row that names ordbeta, by status,
# against xbeta's on the same pairs. Output: dev/ordbeta-out/compat.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
res <- frm_compat()
pick <- function(f) {
  r <- res[res$feature_a == f | res$feature_b == f, ]
  other <- ifelse(r$feature_a == f, r$feature_b, r$feature_a)
  stats::setNames(r$status, other)
}
ob <- pick("ordbeta")
xb <- pick("xbeta")
cat("ordbeta rows:", length(ob), "\n")
print(table(ob))
both <- intersect(names(ob), names(xb))
diff <- both[ob[both] != xb[both]]
cat("pairs where ordbeta's status differs from xbeta's:", length(diff), "\n")
if (length(diff)) print(data.frame(pair = diff, ordbeta = ob[diff],
                                   xbeta = xb[diff]))
cat("only ordbeta:", setdiff(names(ob), names(xb)), "\n")
cat("only xbeta:", setdiff(names(xb), names(ob)), "\n")
r <- res[(res$feature_a == "ordbeta" | res$feature_b == "ordbeta") &
           res$status != "untested", c("feature_a", "feature_b", "status",
                                       "note")]
r$note <- substr(r$note, 1, 110)
print(r, row.names = FALSE)
cat("DONE\n")
