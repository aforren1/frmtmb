# Review of lane parity3, item 7075: the review's own grid
# (parity3-review-skew.R, functions only) at the lane's exact maximum.
src <- readLines(
  "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews/parity3-review-skew.R")
cut <- grep("^nat_of <- function", src)
src <- src[1:(cut - 1)]
src <- src[!grepl("library(frmtmb)", src, fixed = TRUE)]
eval(parse(text = src))
th <- c(0.93993968, 0.66077261, -4.24114043, 14.74845160, -0.24240113,
        0.49773390)
p <- list(b0 = th[1], b1 = th[2], sigma = exp(th[3]), alpha = th[4],
          sderr = exp(th[5]), ar = tanh(th[6]))
for (h in c(0.03, 0.02)) {
  cat(sprintf("grid h = %.2f at the lane's exact max: %.8f\n", h,
              exact_grid(p, d$s, FALSE, h = h)))
}
mc <- exact_prior_mc(p, d$s, FALSE)
cat(sprintf("prior MC there: %.4f (se %.4f)\n", mc[["ll"]], mc[["se"]]))
