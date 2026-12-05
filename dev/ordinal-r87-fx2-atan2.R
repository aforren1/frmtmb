# Lane ordinal, fix round 2: does RTMB tape atan2(), and what does it
# offer near it.
.libPaths(c("C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
cat("RTMB", format(packageVersion("RTMB")), "\n")
ex <- getNamespaceExports("RTMB")
cat("exports matching atan|Cond|ifelse:",
    paste(grep("atan|Cond|ifelse|logspace", ex, value = TRUE), collapse = " "),
    "\n")
m <- methods::showMethods("atan2", printTo = FALSE)
cat("S4 methods for atan2:", paste(m, collapse = " | "), "\n")
r <- tryCatch({
  tp <- MakeTape(function(x) atan2(1, -x), 0.3)
  c(value = tp(0.3), grad = as.numeric(tp$jacobian(0.3)))
}, error = function(e) conditionMessage(e))
cat("atan2(1, -x) on the tape:", format(r), "\n")
r <- tryCatch({
  tp <- MakeTape(function(x) atan2(x[1], x[2]), c(0.3, -2))
  c(tp(c(0.3, -2)), as.numeric(tp$jacobian(c(0.3, -2))))
}, error = function(e) conditionMessage(e))
cat("atan2(y, x), both on the tape:", format(r), "\n")
print(get("Math2", envir = asNamespace("methods")))
cat(grep("atan2", ls(asNamespace("RTMB"), all.names = TRUE), value = TRUE), "\n")
