# Reviewer probe (lane ppout): cost of the ordinal outputs, whose CDF is
# summed per row in an R loop (pp_output_cats()). 1000 rows, cumulative,
# seed 20261203; core predict() at drawn parameters.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb)})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "\n")
set.seed(20261203)
N <- 1000
d <- data.frame(x = rnorm(N))
d$y <- ordered(cut(d$x + rlogis(N), c(-Inf, -1, 0, 1, Inf),
                   labels = c("a", "b", "c", "d")))
fit <- frm(bf(y ~ x), family = cumulative(), data = d)
S <- 100
for (o in list(list(), list(output = "probability"), list(output = "pit"),
               list(output = "density"), list(output = "quantile", p = 0.5))) {
  t <- system.time(r <- do.call(predict, c(list(fit, summary = FALSE,
                                                ndraws = S), o)))
  cat(sprintf("TIMING cumulative %-12s %d x %d  %.2f s  %.1f ms/draw  (x40 = %.0f s at 4000 draws)\n",
              o$output %||% "random", nrow(r), ncol(r), t[["elapsed"]],
              1000 * t[["elapsed"]] / S, 40 * t[["elapsed"]]))
}
# the ordinal quantile at p equal to a cumulative probability: ties
P <- frm_linpred(fit, type = "response")
F1 <- P[, 1] + P[, 2]
q2 <- as.numeric(predict(fit, summary = FALSE, ndraws = 1,
                         propagate_error = FALSE, output = "quantile",
                         p = F1))
pr2 <- as.numeric(predict(fit, summary = FALSE, ndraws = 1,
                          propagate_error = FALSE, output = "probability",
                          q = 2))
q2b <- as.numeric(predict(fit, summary = FALSE, ndraws = 1,
                          propagate_error = FALSE, output = "quantile",
                          p = pr2))
cat(sprintf("ordinal quantile at p = P(Y<=2) from frm_linpred: != 2 on %d of %d rows\n",
            sum(q2 != 2), N))
cat(sprintf("ordinal quantile(probability(2)) != 2 on %d of %d rows\n",
            sum(q2b != 2), N))
cat("done\n")
