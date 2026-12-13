# Lane nestq: is the half-normal limit of dev/nestq-ref2.R right? For one
# data seed: the same Nelder-Mead over the five other parameters with
# alpha held at 1e6, from the point the base build's alpha = 0 fit
# escaped to (deterministic, so the same end as the reference run); then
# the integral at that end with alpha 1e4, 1e5, 1e6, 1e7, and at alpha
# 1e6 with rel.tol 1e-11 instead of 1e-9.
# Run: NESTQ_SEEDS=<seed> Rscript dev/nestq-limcheck.R  (base build)
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^cat\\(\"\\\\n== 5 data", src) - 1)]))
source("dev/nestq-truev.R")
f10 <- function(x) formatC(x, digits = 10, format = "f")
seed <- as.integer(Sys.getenv("NESTQ_SEEDS", "20261212"))
d <- sim(seed)
fe <- suppressWarnings(suppressMessages(
  frm(fo, data = d, family = skew_normal(), quadrature = TRUE, start = start0(d))))
pe <- fe$opt$par
sv <- function(p) tryCatch(true_v(p, d), error = function(e) 1e10)
lim_fn <- function(p5) {
  p <- pe; p[-4] <- p5; p[[4]] <- 1e6
  sv(p)
}
lm <- optim(pe[-4], lim_fn, method = "Nelder-Mead",
            control = list(reltol = 1e-12, maxit = 100,
                           parscale = c(0.1, 0.1, 0.05, 0.1, 0.1)))
p <- pe; p[-4] <- lm$par; p[[4]] <- 1e6
cat("seed", seed, "limit value", f10(lm$value), "code", lm$convergence, "\n")
cat("point:", paste(format(p, digits = 8), collapse = " "), "\n")
for (a in c(1e4, 1e5, 1e6, 1e7)) {
  q <- p; q[[4]] <- a
  cat("  alpha", format(a), "integral", f10(sv(q)), "\n")
}
cat("  alpha 1e6 rel.tol 1e-11:", f10(tryCatch(true_v(p, d, tol = 1e-11),
                                                error = function(e) NA)), "\n")
cat("done\n")
