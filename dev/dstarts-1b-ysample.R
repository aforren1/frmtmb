# Lane dstarts, phase 1b: the policy sample. Every DEFECT case draws 0 to
# 4, every NOREPRO case draw 0, and 40 CONTROL cases drawn with
# set.seed(20261210), draw 0. Writes <out-dir>/policy-plan.tsv with no
# header quoting, "id<TAB>draws" (draws comma-separated).
a <- commandArgs(TRUE); out <- a[1]
ids <- sub("[.]R$", "", list.files("dev/dstarts-corpus-out/fitcorpus/cases"))
ctl <- sort(ids[startsWith(ids, "c-")])
set.seed(20261210)
cs <- sort(sample(ctl, 40))
P <- rbind(data.frame(id = ids[startsWith(ids, "d-")], draws = "0,1,2,3,4"),
           data.frame(id = ids[startsWith(ids, "n-")], draws = "0"),
           data.frame(id = cs, draws = "0"))
write.table(P, file.path(out, "policy-plan.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
cat("policy plan:", nrow(P), "cases;", sum(startsWith(P$id, "d-")), "DEFECT,",
    sum(startsWith(P$id, "n-")), "NOREPRO,", length(cs), "CONTROL\n")
