# Lane flat: cohorts of the draws the asymmetry bound moved to
# run = FALSE, per case (dev/flat-join2.R's join and cohort rules, read
# from that script up to its "Moved" section).
#   Rscript dev/flat-moved.R > dev/flat-moved.log
setwd("C:/Users/adf44/source/r/frmtmb-wt-flat")
src <- readLines("dev/flat-join2.R")
end <- grep("== Moved to run", src, fixed = TRUE)[1]
eval(parse(text = src[1:(end - 1)]))
mv <- F$old_own_run == "TRUE" & F$own_run == "FALSE"
print(table(F$id[mv], coh[mv]))
cat("MOVED DONE\n")
