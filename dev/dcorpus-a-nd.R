# Scratch (lane dcorpus, helper a): numDeriv's default first step in genD.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
b <- deparse(numDeriv:::genD.default)
cat(grep("d *= *0|args <- list", b, value = TRUE), sep = "\n")
