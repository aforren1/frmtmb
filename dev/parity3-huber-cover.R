# Lane parity3, item 3 (?huber wording): what each standard error of a
# huber() slope gives when the data are not Huber-distributed.
#
# Three data-generating processes, all symmetric, so the location is the
# target of every method: t with 3 df (scale 1), and a contaminated
# normal (90% N(0, 1), 10% N(0, 10^2)), and t3 whose scale grows with x
# ("hetero", exp(0.6 x)), which a family with one scale cannot describe.
# PARITY3_DGP picks them (default all three). y = 1 + 0.5 x + e, x ~ N(0, 1),
# n = 200. For each of R data sets (seeds 1..R): the Hessian SE of the
# slope (fixef()), the row sandwich (vcov_cluster(fit, ~ row, "CR0")),
# and 95% Wald coverage of the true slope 0.5 for each. On the first B
# data sets also frm_bootstrap(nsim = NB), the parametric bootstrap, and
# a row (case) bootstrap with the same number of refits.
#   Rscript dev/parity3-huber-cover.R [R] [B] [NB] > dev/parity3-out/huber-cover.txt
args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 300L
B <- if (length(args) >= 2) as.integer(args[2]) else 10L
NB <- if (length(args) >= 3) as.integer(args[3]) else 200L
lib <- Sys.getenv("PARITY3_LIB", "C:/Users/adf44/source/r/wt-parity3-lib")
.libPaths(c(if (nzchar(lib)) lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "from",
    dirname(system.file(package = "frmtmb")), "\n")
cat("R =", R, " B =", B, " NB =", NB, "\n")

gen <- function(dgp, seed, n = 200) {
  set.seed(seed)
  x <- rnorm(n)
  e <- switch(dgp,
    t3 = rt(n, 3),
    contam = ifelse(runif(n) < 0.9, rnorm(n), rnorm(n, 0, 10)),
    hetero = rt(n, 3) * exp(0.6 * x))
  data.frame(x = x, y = 1 + 0.5 * x + e, row = seq_len(n))
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

t_start <- proc.time()[[3]]
dgps <- strsplit(Sys.getenv("PARITY3_DGP", "t3,contam,hetero"), ",")[[1]]
for (dgp in dgps) {
  res <- matrix(NA_real_, R, 3, dimnames = list(NULL,
                c("est", "se_hess", "se_cr0")))
  for (s in seq_len(R)) {
    dd <- gen(dgp, s)
    fit <- quiet(frm(bf(y ~ x), family = huber(), data = dd))
    fe <- quiet(fixef(fit))
    V <- quiet(vcov_cluster(fit, ~ row, "CR0"))
    res[s, ] <- c(fe["x", "Estimate"], fe["x", "Est.Error"],
                  sqrt(V["x", "x"]))
  }
  mc_sd <- sd(res[, "est"])
  cov_of <- function(se) {
    mean(abs(res[, "est"] - 0.5) <= qnorm(0.975) * se, na.rm = TRUE)
  }
  cat(sprintf(paste0("\n%s: R = %d, mean slope %.4f, MC sd %.4f\n",
                     "  Hessian: mean se / MC sd %.3f, coverage %.3f\n",
                     "  CR0 row sandwich: mean se / MC sd %.3f, ",
                     "coverage %.3f\n"),
              dgp, R, mean(res[, "est"]), mc_sd,
              mean(res[, "se_hess"]) / mc_sd, cov_of(res[, "se_hess"]),
              mean(res[, "se_cr0"]) / mc_sd, cov_of(res[, "se_cr0"])))
  bs <- matrix(NA_real_, B, 2, dimnames = list(NULL, c("param", "rows")))
  for (s in seq_len(B)) {
    dd <- gen(dgp, s)
    fit <- quiet(frm(bf(y ~ x), family = huber(), data = dd))
    pb <- quiet(frm_bootstrap(fit, nsim = NB, seed = s))
    bs[s, "param"] <- sd(pb$t[, "x"], na.rm = TRUE)
    set.seed(1000 + s)
    rb <- vapply(seq_len(NB), function(k) {
      d2 <- dd[sample.int(nrow(dd), replace = TRUE), ]
      f2 <- quiet(frm(bf(y ~ x), family = huber(), data = d2))
      fixef(f2, flatten = TRUE)[["x"]]
    }, 0)
    bs[s, "rows"] <- sd(rb)
  }
  cat(sprintf(paste0("  bootstrap on %d data sets of %d refits: ",
                     "parametric se / MC sd %.3f (range %.3f to %.3f), ",
                     "rows se / MC sd %.3f (range %.3f to %.3f)\n"),
              B, NB, mean(bs[, "param"]) / mc_sd,
              min(bs[, "param"]) / mc_sd, max(bs[, "param"]) / mc_sd,
              mean(bs[, "rows"]) / mc_sd, min(bs[, "rows"]) / mc_sd,
              max(bs[, "rows"]) / mc_sd))
}
cat("\nelapsed", round(proc.time()[[3]] - t_start), "s\n")
