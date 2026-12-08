# Lane gpjoint: why the gaussian marginal gives no start on
# bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)) (rv bymix two 80 4).
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
m <- gpj_row("rv", "bymix", "two", 80L, 4L)
fit <- suppressWarnings(frm(m$fo, data = m$d, family = m$fam))
fr <- fit$frame
g <- ns$gp_marginal_gate(fr)
cat("gate", is.null(g), "\n")
s <- tryCatch(ns$gp_marginal_setup(fr), error = function(e) e)
print(class(s))
if (!inherits(s, "error") && !is.null(s)) {
  print(vapply(s$blocks, `[[`, "", "kind"))
  o <- tryCatch(ns$gp_marginal_opt(s, 3L, 6L), error = function(e) e)
  print(o)
}
