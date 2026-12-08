# Review of lane compoisk (lane build): (1) compois()'s solve from a
# warm start in the staircase region, and the log mass it gives; (2)
# what a fit past the mode limit (counts above 1e9) returns and reports;
# (3) which rows of rv-1 had non-finite derivative scores.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
cs <- frmtmb:::cmp_sums
