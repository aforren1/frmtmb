# Review of lane parity3, item 3 (?huber): (a) the recipe the help page
# gives, run as written; (b) the coverage table replicated on fresh seeds
# (1001 to 1300; the lane used 1 to 500), Hessian and row sandwich, and
# frm_bootstrap() on 8 data sets of 100 refits.
#   Rscript dev/reviews/parity3-review-huber.R > \
#     dev/reviews/parity3-review-huber.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
gen <- function(dgp, seed, n = 200) {
  set.seed(seed)
  x <- rnorm(n)
  e <- switch(dgp, t3 = rt(n, 3),
              contam = ifelse(runif(n) < 0.9, rnorm(n), rnorm(n, 0, 10)),
              hetero = rt(n, 3) * exp(0.6 * x))
  data.frame(x = x, y = 1 + 0.5 * x + e)
}
quiet <- function(e) suppressWarnings(suppressMessages(e))

# (a) the recipe, word for word
dd <- gen("contam", 1)
dd$row <- seq_len(nrow(dd))
fit <- quiet(frm(bf(y ~ x), family = huber(), data = dd))
V <- tryCatch(vcov_cluster(fit, ~ row, "CR0", full = TRUE),
              error = function(e) e)
cat("vcov_cluster(full = TRUE):", if (inherits(V, "error"))
  conditionMessage(V) else paste(dim(V), collapse = " x "), "\n")
if (!inherits(V, "error")) {
  s <- tryCatch(summary(fit, vcov = V), error = function(e) e)
  ci <- tryCatch(confint(fit, vcov = V), error = function(e) e)
  V0 <- vcov_cluster(fit, ~ row, "CR0")
  cat("summary(vcov = V):", if (inherits(s, "error")) conditionMessage(s)
      else sprintf("x SE %.6f, sqrt(V0[x, x]) %.6f, Hessian %.6f",
                   s$fixed["x", "Est.Error"], sqrt(V0["x", "x"]),
                   fixef(fit)["x", "Est.Error"]), "\n")
  cat("confint(vcov = V):", if (inherits(ci, "error")) conditionMessage(ci)
      else paste(format(ci["x", ], digits = 6), collapse = " "), "\n")
}

# (b) replication
for (dgp in c("t3", "contam", "hetero")) {
  R <- 300
  res <- t(vapply(1000 + seq_len(R), function(s) {
    d <- gen(dgp, s)
    d$row <- seq_len(nrow(d))
    f <- quiet(frm(bf(y ~ x), family = huber(), data = d))
    c(fixef(f)["x", "Estimate"], fixef(f)["x", "Est.Error"],
      sqrt(quiet(vcov_cluster(f, ~ row, "CR0"))["x", "x"]))
  }, numeric(3)))
  mcsd <- sd(res[, 1])
  cv <- function(se) mean(abs(res[, 1] - 0.5) <= qnorm(0.975) * se)
  pb <- vapply(1000 + seq_len(8), function(s) {
    f <- quiet(frm(bf(y ~ x), family = huber(), data = gen(dgp, s)))
    sd(quiet(frm_bootstrap(f, nsim = 100, seed = s))$t[, "x"], na.rm = TRUE)
  }, 0)
  cat(sprintf(paste0("%-7s R %d  MC sd %.4f (lane %s)  Hessian %.3f cov %.3f",
                     "  CR0 %.3f cov %.3f  frm_bootstrap %.3f (range %.2f",
                     " to %.2f)\n"),
              dgp, R, mcsd, c(t3 = "0.0912", contam = "0.0918",
                              hetero = "0.1360")[[dgp]],
              mean(res[, 2]) / mcsd, cv(res[, 2]), mean(res[, 3]) / mcsd,
              cv(res[, 3]), mean(pb) / mcsd, min(pb) / mcsd,
              max(pb) / mcsd))
}
cat("done\n")
