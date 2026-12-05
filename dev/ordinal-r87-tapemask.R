# Lane ordinal, round of 2026-12-03: how RTMB's tape treats a masked
# term that is non-finite, so the fix picks a mask that holds on the
# tape AND on doubles. The masked term is log(x - 1) at x = 1 (value
# -Inf, derivative Inf), next to a finite term x^2.
.libPaths(c("C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
x0 <- c(1, 2)
show <- function(lab, f) {
  tp <- MakeTape(f, x0)
  v <- tp(x0)
  g <- tp$jacobian(x0)
  dv <- tryCatch(f(x0), error = function(e) conditionMessage(e),
                 warning = function(w) suppressWarnings(f(x0)))
  cat(sprintf("%-28s doubles %-22s tape %-22s jac %s\n", lab,
              paste(format(dv), collapse = ","),
              paste(format(v), collapse = ","),
              paste(format(as.vector(g)), collapse = ",")))
}
m <- c(0, 1)
show("data-vector mask", function(x) m * log(x - 1) + x^2)
show("scalar-zero mask, row 1", function(x) {
  "c" <- ADoverload("c")
  c(0 * log(x[1] - 1), 1 * log(x[2] - 1)) + x^2
})
show("subset assignment", function(x) {
  "[<-" <- ADoverload("[<-")
  out <- x^2
  out[2] <- out[2] + log(x[2] - 1)
  out
})
show("overwrite a bad entry", function(x) {
  "[<-" <- ADoverload("[<-")
  out <- log(x - 1) + x^2
  out[1] <- x[1]^2
  out
})
