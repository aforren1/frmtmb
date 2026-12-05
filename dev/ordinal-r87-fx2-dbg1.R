# Lane ordinal, fix round 2: which atan2() call fails on the tape.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
L <- frmtmb:::frmtmb_links$cauchit
try1 <- function(lab, f, x) {
  r <- tryCatch({
    tp <- MakeTape(f, x)
    paste(format(tp(x)), format(as.numeric(tp$jacobian(x))))
  }, error = function(e) paste("ERROR", conditionMessage(e)))
  cat(lab, ":", r, "\n")
}
try1("atan2(1, -x) scalar", function(x) atan2(1, -x), 0.3)
try1("atan2(1, -x) vector", function(x) sum(atan2(1, -x)), c(0.3, 2))
try1("atan2(x, 1) vector", function(x) sum(atan2(x, 1)), c(0.3, 2))
try1("atan2(x, x) vector", function(x) sum(atan2(x, x + 1)), c(0.3, 2))
try1("atan2(rep(1,2), -x)", function(x) sum(atan2(c(1, 1), -x)), c(0.3, 2))
try1("ord_lF vector", function(x) sum(L$ord_lF(x)), c(0.3, 2))
try1("log(atan2(1, -x))", function(x) sum(log(atan2(1, -x))), c(0.3, 2))
try1("atan2 - 1", function(x) sum(atan2(1, -x) - 1), c(0.3, 2))
try1("log(atan2) scalar", function(x) log(atan2(1, -x)), 0.3)
try1("1 * atan2", function(x) sum(log(1 * atan2(1, -x))), c(0.3, 2))
try1("atan2 + 0*x", function(x) sum(log(atan2(1, -x) + 0 * x)), c(0.3, 2))
f <- function(x) { a <- atan2(1, -x); print(class(a)); print(length(a)); print(attributes(a)); a }
try1("inspect", function(x) sum(f(x)), c(0.3, 2))
