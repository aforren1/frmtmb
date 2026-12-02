# Lane smallsilent: RTMB's ifelse method and max.advector, and whether a
# tape comparison is allowed under the default TapeConfig.
#   Rscript dev/smallsilent-rtmbapi.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(RTMB))
print(selectMethod("ifelse", "advector"))
print(getAnywhere("max.advector")$objs[[1]])
print(RTMB::TapeConfig)
r <- tryCatch(MakeTape(function(p) ifelse(p[1] < 1, p[1], 1), 2)(2),
              error = function(e) conditionMessage(e))
print(r)
