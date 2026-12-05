# Lane ordinal, fix round 1: what RTMB's Tape object offers for
# counting operations.
.libPaths(c("C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
tp <- MakeTape(function(x) sum(exp(x) + log(x)), c(1, 2))
print(typeof(tp)); print(attributes(tp)[c("class")])
print(tryCatch(names(tp), error = function(e) e))
print(grep("Tape", ls(asNamespace("RTMB")), value = TRUE))
out <- capture.output(print(tp))
print(head(out, 20))
print(tryCatch(capture.output(tp$print()), error = function(e) conditionMessage(e)))
