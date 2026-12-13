# Lane dsynth: which draws arm S16_r makes SE-WRONG-SILENT (a check of a
# sentence in dev/design-certification.md, option B3). No fit.
source_lines <- readLines("dev/dsynth-join.R")
cut <- grep("^summ <- function", source_lines)[1] - 1
eval(parse(text = source_lines[seq_len(cut)]))
s <- arms$S16_r == "SE-WRONG-SILENT"
print(table(P16$id[s], tier[P16$id[s]]))
cat("DSYNTH CHECK B3 DONE\n")
