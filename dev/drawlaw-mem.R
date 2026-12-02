# Lane drawlaw, backlog 5457: the peak memory of draw_check_dirs() on a
# gaussian y ~ 0 + f with K levels (p = K + 1), read as the process's
# peak working set (ps::ps_memory_full_info()$peak_wset) before and
# after the call, in a fresh process per arm. gc()'s "max used" counts
# garbage not yet collected, so it is not used.
# Usage: Rscript dev/drawlaw-mem.R <lib or "base"> <K>
args <- commandArgs(TRUE)
lib <- args[1]
K <- as.integer(args[2])
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
peak <- function() ps::ps_memory_full_info()[["peak_wset"]] / 2^20
set.seed(K)
d <- data.frame(f = factor(sprintf("L%05d", rep(seq_len(K), each = 3))))
d$y <- stats::rnorm(nrow(d), stats::rnorm(K)[d$f], 1)
fit <- suppressMessages(suppressWarnings(frm(bf(y ~ 0 + f), data = d)))
ds <- ns$fit_draw_space(fit)
v0 <- ns$fit_outer_vector(fit, ds$map)
dw <- list(L = chol(ds$V), law = NULL, v0 = v0, held = integer(0),
           off = length(v0) - length(fit$opt$par),
           labels = rownames(ds$V), comps = ds$map$comp)
invisible(gc())
p0 <- peak()
t0 <- proc.time()[["elapsed"]]
r <- ns$draw_check_dirs(fit, dw)
t1 <- proc.time()[["elapsed"]] - t0
p1 <- peak()
cat(sprintf("K %d p %d dirs %.2f s | peak working set before %.0f MB after %.0f MB, rise %.0f MB | stat %.10g n %d\n",
            K, length(v0), t1, p0, p1, p1 - p0, r$stat, r$n))
