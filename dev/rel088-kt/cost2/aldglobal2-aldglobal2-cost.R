# Lane aldglobal2, items 1 and 2: the time of the asym_laplace() searches
# (design D: bf(y ~ x, sigma ~ z), estimated quantile, sd exp(0.4 z),
# seed 4000 + s; design E: bf(y ~ x, quantile ~ z), seed 5000 + s) at n
# rows, the minimum of `reps` fits after a warm-up in one process, with
# the fit's estimates printed in full so that two builds can be compared
# bit for bit.
#   Rscript dev/aldglobal2-cost.R <base|lane> <D|E> <n> <seeds> [reps]
a <- commandArgs(TRUE)
lib_arg <- a[1]
des <- a[2]
n <- as.integer(a[3])
seeds <- eval(parse(text = a[4]))
reps <- if (length(a) >= 5) as.integer(a[5]) else 2L
source("dev/rel088-kt/cost2/aldglobal2-aldglobal2-common.R")
make <- function(s) {
  set.seed((if (des == "D") 4000 else 5000) + s)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x + if (des == "D") exp(0.4 * d$z) * rnorm(n) else
    rnorm(n)
  d
}
fo <- if (des == "D") bf(y ~ x, sigma ~ z) else bf(y ~ x, quantile ~ z)
invisible(cap(frm(fo, family = asym_laplace(), data = make(seeds[1])[1:200, ])))
for (s in seeds) {
  d <- make(s)
  el <- cpu <- numeric(0)
  for (k in seq_len(reps)) {
    t0 <- proc.time()
    r <- cap(frm(fo, family = asym_laplace(), data = d))
    tt <- proc.time() - t0
    el <- c(el, tt[["elapsed"]])
    cpu <- c(cpu, tt[["user.self"]] + tt[["sys.self"]])
  }
  f <- r$v
  cat(sprintf("%s n %d seed %d: elapsed min %.2f cpu min %.2f evals %s global %s ll %.17g | %s\n",
              des, n, s, min(el), min(cpu),
              f$opt$ald_cert$search$evals %||% NA,
              isTRUE(f$opt$ald_cert$global), as.numeric(logLik(f)),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  cat("  par:", sprintf("%.17g", f$opt$par), "\n")
}
cat("DONE\n")
