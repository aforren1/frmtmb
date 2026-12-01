# Short check 2 of 0.85.0: does test-ranef-centered.R catch a return of
# the code before the fix round's (b) and L1? In this R session only (no
# build changes), one function of the installed namespace is replaced by
# a mutant, then the test file runs.
#   Rscript dev/reviews/rel085-short2-mutate.R <none|preb|prel1>
# none:  the installed code
# preb:  re_cov_ctx() reads joint_precision() on a centered fit too (the
#        code before (b), which ran joint_reader_check() in ranef())
# prel1: joint_lossy_warn() always names ranef() and coef() (before L1)
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
Sys.setenv(NOT_CRAN = "true")
ns <- asNamespace("frmtmb")
mutate <- function(name, from, to) {
  f <- get(name, envir = ns)
  src <- deparse(f, control = "useSource")
  hit <- grepl(from, src, fixed = TRUE)
  stopifnot(sum(hit) == 1L)
  src[hit] <- sub(from, to, src[hit], fixed = TRUE)
  g <- eval(parse(text = src), envir = ns)
  environment(g) <- ns
  utils::assignInNamespace(name, g, ns = "frmtmb")
  cat("mutated", name, ":", from, "->", to, "\n")
}
if (arm == "preb") {
  mutate("re_cov_ctx", "Q <- if (centered) ",
         "Q <- if (FALSE) ")
}
if (arm == "prel1") {
  mutate("joint_lossy_warn", "readers <- if (re_centered_exact(fit, sdr)) {",
         "readers <- if (FALSE) {")
}
res <- testthat::test_file(
  "C:/Users/adf44/source/r/frmtmb-wt-rel085/tests/testthat/test-ranef-centered.R",
  package = "frmtmb", env = testthat::test_env("frmtmb"), reporter = "silent")
df <- as.data.frame(res)
for (i in seq_len(nrow(df))) {
  cat(sprintf("%-60s nb %3d failed %3d error %s\n", substr(df$test[i], 1, 60),
              df$nb[i], df$failed[i], df$error[i]))
}
cat(sprintf("TOTAL arm %s: expectations %d, failed %d, errors %d\n", arm,
            sum(df$nb), sum(df$failed), sum(df$error)))
cat("MUTATE END\n")
