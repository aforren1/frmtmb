# Lane slopes2, fix round: restructure dev/slopes2-findings.md: drop the
# superseded commit message, mark the fix round measured, append its
# measurements (dev/slopes2-fr1.md) after it and the new commit message
# (dev/slopes2-cm.md) at the end. Run once.
p <- "dev/slopes2-findings.md"
s <- readLines(p)
a <- grep("^## Commit message$", s)
b <- grep("^## Fix round 1 ", s)
stopifnot(length(a) == 1L, length(b) == 1L, a < b)
s <- s[-(a:(b - 1L))]
i <- grep("^In progress; measurements in `dev/slopes2-msrun.sh f1` [(]log$", s)
stopifnot(length(i) == 1L)
s[i] <- "Measured in `dev/slopes2-msrun.sh f1` (log"
j <- grep("^Changes [(]not yet measured[)]:$", s)
s[j] <- "Changes:"
c0 <- grep("^## Consolidation$", s)
s <- append(s, c(readLines("dev/slopes2-fr1.md"), ""), after = c0 - 1L)
s <- c(s, "", readLines("dev/slopes2-cm.md"))
writeLines(s, p)
cat("done\n")
