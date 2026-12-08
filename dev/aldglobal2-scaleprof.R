# Lane aldglobal2, item 2 (backlog 5912): where the time of the scale
# model's search goes, design D (bf(y ~ x, sigma ~ z), estimated
# quantile, sd exp(0.4 z)), seed 4001, at n rows; and the same for a
# quantile model (design E) when asked.
#   Rscript dev/aldglobal2-scaleprof.R <base|lane> <n> [D|E]
a <- commandArgs(TRUE)
lib_arg <- a[1]
n <- as.integer(a[2])
des <- if (length(a) >= 3) a[3] else "D"
source("dev/aldglobal2-common.R")
set.seed(if (des == "D") 4001 else 5001)
d <- data.frame(x = rnorm(n), z = rnorm(n))
d$y <- 1 + 0.5 * d$x + if (des == "D") exp(0.4 * d$z) * rnorm(n) else rnorm(n)
fo <- if (des == "D") bf(y ~ x, sigma ~ z) else bf(y ~ x, quantile ~ z)
invisible(cap(frm(fo, family = asym_laplace(), data = d[1:200, ])))
pf <- sprintf("dev/aldglobal2-out/scaleprof-%s-%s-%d.out", lib_arg, des, n)
Rprof(pf, interval = 0.002)
t0 <- proc.time()
r <- cap(frm(fo, family = asym_laplace(), data = d))
tt <- proc.time() - t0
Rprof(NULL)
f <- r$v
cat(sprintf("%s n %d: elapsed %.2f cpu %.2f evals %s global %s | %s\n", des, n,
            tt[["elapsed"]], tt[["user.self"]] + tt[["sys.self"]],
            f$opt$ald_cert$search$evals %||% NA,
            isTRUE(f$opt$ald_cert$global),
            paste(unique(r$wc), collapse = ",")))
sp <- summaryRprof(pf)
print(head(sp$by.self, 20))
print(head(sp$by.total, 30))
