# Reviewer of lane base3: [JOIN] numbers of 0.88.0 on RTMB 3.0, read as
# baseline-088 with the 7 rerun cases replaced by dev/base3-out/r88on31
# (the other 192 cases assumed unmoved by the library). No fit.
#   Rscript dev/base3-rev-join88.R
rd <- function(p) utils::read.delim(p, sep = "\t", quote = "", colClasses = "character",
                                    na.strings = character(0), comment.char = "")
b <- rd("dev/fitcorpus/data/baseline-088.tsv")
r <- rd("dev/base3-out/r88on31/results.tsv")
i <- match(paste(r$id, r$k), paste(b$id, b$k))
b$outcome[i] <- r$outcome
k <- as.integer(b$k)
jd <- b$kind == "DEFECT" & k <= 4; jc <- b$kind == "CONTROL" & k == 0
o <- b$outcome[jd]
ok <- sum(o %in% c("CORRECT-QUIET", "CORRECT-WARNED"))
cat(sprintf("0.88.0 on RTMB 3.0 [JOIN]: right %d; at the maximum in value %d; silent %d; controls quiet %d of %d; REF-BEATEN %d\n",
            ok, ok + sum(o %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")),
            sum(o %in% c("SHORT-SILENT", "SE-WRONG-SILENT")),
            sum(b$outcome[jc] == "CORRECT-QUIET"), sum(jc), sum(b$outcome[jd | jc] == "REF-BEATEN")))
cat("JOIN88 DONE\n")
