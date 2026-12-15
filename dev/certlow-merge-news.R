# The scratch merge's NEWS.md: the three lanes' new bullets one after
# another under the one development heading (the conflict is textual only).
p <- "C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-pkg/NEWS.md"
s <- sub("\r$", "", readLines(p))
mk <- grepl("^(<<<<<<< |=======$|>>>>>>> )", s)
stopifnot(sum(mk) == 6)
s <- s[!mk]
writeLines(s, p)
cat("NEWS RESOLVED\n")
