# Reviewer of lane aldglobal2: frm_bootstrap() cost of a quantile ~ z
# asym_laplace() fit (design E: y = 1 + x / 2 + N(0, 1), seed 5000 + s).
# Run base and lane at the same time (two processes) so both read the
# same machine load.
#   Rscript dev/reviews/aldglobal2-rv-boot.R <base|lane> <n> <nsim> <seed>
a <- commandArgs(TRUE)
lib_arg <- a[1]
n <- as.integer(a[2]); nsim <- as.integer(a[3]); s <- as.integer(a[4])
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel088")
source("dev/rel088-kt/cost2/aldglobal2-aldglobal2-common.R")
set.seed(5000 + s)
d <- data.frame(x = rnorm(n), z = rnorm(n))
d$y <- 1 + 0.5 * d$x + rnorm(n)
t0 <- proc.time()
f <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))$v
t1 <- proc.time() - t0
t0 <- proc.time()
r <- cap(frm_bootstrap(f$v %||% f, FUN = function(g) {
  c(fixef(g, flatten = TRUE), global = isTRUE(g$opt$ald_cert$global),
    code = g$opt$convergence, ll = as.numeric(logLik(g)))
}, nsim = nsim, seed = 1))
t2 <- proc.time() - t0
b <- r$v
M <- if (is.matrix(b)) b else if (!is.null(b$t)) b$t else as.matrix(b)
cat(sprintf("BOOT %s n %d nsim %d seed %d | fit %.2f s | bootstrap elapsed %.1f s cpu %.1f s | per replicate %.2f s\n",
            lib_arg, n, nsim, s, t1[["elapsed"]], t2[["elapsed"]],
            t2[["user.self"]] + t2[["sys.self"]], t2[["elapsed"]] / nsim))
cat("class:", class(b), "\n")
gl <- tryCatch(M[, "global"], error = function(e) NA)
cd <- tryCatch(M[, "code"], error = function(e) NA)
cat(sprintf("  replicates global %s of %d | code 0 %s | warnings %s\n",
            sum(gl == 1, na.rm = TRUE), nsim, sum(cd == 0, na.rm = TRUE),
            paste(names(table(sub("^frmtmb_", "", r$wc))), table(r$wc), collapse = ",")))
cat("DONE\n")
