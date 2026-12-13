# Lane dsynth (design round d089): copy the generated table blocks of
# dev/dsynth-out/tables.md (dev/dsynth-tables.R) into
# dev/design-certification.md, between its "<!-- BEGIN name -->" and
# "<!-- END name -->" marks. From the worktree root:
#   Rscript dev/dsynth-paste.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dsynth")
tb <- readLines("dev/dsynth-out/tables.md")
doc <- readLines("dev/design-certification.md")
b <- grep("^<!-- BEGIN ", tb)
n <- 0L
for (i in b) {
  nm <- sub("^<!-- BEGIN (.*) -->$", "\\1", tb[i])
  j <- which(tb == paste0("<!-- END ", nm, " -->"))[1]
  s <- which(doc == tb[i]); e <- which(doc == tb[j])
  if (length(s) != 1 || length(e) != 1) next
  doc <- c(doc[seq_len(s)], tb[(i + 1):(j - 1)], doc[e:length(doc)])
  n <- n + 1L
}
writeLines(doc, "dev/design-certification.md")
w <- max(nchar(doc, type = "width"))
cat("DSYNTH PASTE DONE blocks", n, "of", length(b), "| widest line", w, "\n")
