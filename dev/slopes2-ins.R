# Lane slopes2: insert a block (file 2) before "## Consolidation" of the
# findings. Usage: Rscript dev/slopes2-ins.R <block.md>
p <- "dev/slopes2-findings.md"
s <- readLines(p)
i <- grep("^## Consolidation$", s)
stopifnot(length(i) == 1L)
writeLines(append(s, c(readLines(commandArgs(TRUE)[1]), ""), after = i - 1L), p)
