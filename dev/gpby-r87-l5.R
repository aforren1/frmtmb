# Lane gpby, fix round 1, L5: gp(x, by = g, scale = FALSE) with a level
# whose x has one value stops with "incorrect number of dimensions"
# (review of lane gpby, 2026-12-03, L5; found by dev/reviews/gpby-rv-edge.R).
# Runs the base build and prints what brms 2.24.0's standata() does.
#   Rscript dev/gpby-r87-l5.R
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), "\n")
set.seed(1)
d <- data.frame(x = c(runif(30, 0, 10), 5, 5, 5),
                g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
r <- tryCatch(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d),
              error = function(e) e)
cat("frm scale = FALSE:", if (inherits(r, "error")) {
  paste("ERROR", conditionMessage(r))
} else "fit", "\n")
if (inherits(r, "error")) print(conditionCall(r))
r2 <- tryCatch(frm(bf(y ~ g + gp(x, by = g)), data = d),
               error = function(e) e)
cat("frm scale = TRUE:", if (inherits(r2, "error")) {
  paste("ERROR", conditionMessage(r2))
} else "fit", "\n")
sd <- tryCatch(brms::standata(brms::bf(y ~ g + gp(x, by = g, scale = FALSE)),
                              data = d),
               error = function(e) e)
cat("brms standata scale = FALSE:", if (inherits(sd, "error")) {
  paste("ERROR", conditionMessage(sd))
} else paste("ok; Nsubgp_1 =", paste(sd$Nsubgp_1, collapse = " ")), "\n")
