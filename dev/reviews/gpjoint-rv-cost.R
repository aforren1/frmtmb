# Reviewer of lane gpjoint: cost of the third start on 2 and 3 exact gp()
# terms. Lane build; arm "off" injects 259949fc's gp_marginal_cov(),
# gp_marginal_joint() and gp_marginal_joint_max() (from git show, as the
# lane's dev/gpjoint-fgrid.R does), arm "lane" is the build. Both arms in
# one process, order alternating by rep, so they share the machine's load.
# Prints wall time, logLik, and the process's peak working set so far.
#   Rscript gpjoint-rv-cost.R <n> <terms 2|3> <reps> [arms]
args <- commandArgs(TRUE)
n <- as.integer(args[1]); nt <- as.integer(args[2]); reps <- as.integer(args[3])
arms0 <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else c("off", "lane")
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM cost | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| n", n, "terms", nt, "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
nms <- c("gp_marginal_cov", "gp_marginal_joint", "gp_marginal_joint_max")
lane_f <- mget(nms, envir = ns)
e <- new.env()
sys.source("dev/gpjoint-out/gp-start-base.R", envir = e, keep.source = FALSE)
off_f <- lapply(stats::setNames(nms, nms), function(nm) {
  f <- e[[nm]]; environment(f) <- ns; f
})
set_arm <- function(a) {
  fs <- if (a == "off") off_f else lane_f
  for (nm in nms) put(nm, fs[[nm]])
}
peak <- function() ps::ps_memory_info()[["peak_wset"]] / 2^20
set.seed(81000 + n + nt)
x <- round(runif(n, 0, 10), 4); x2 <- round(runif(n, 0, 10), 4)
x3 <- round(runif(n, 0, 10), 4)
d <- data.frame(x = x, x2 = x2, x3 = x3,
                y = sin(3 * x) + 0.5 * cos(x2) + 0.3 * sin(0.7 * x3) +
                  0.1 * rnorm(n))
fo <- if (nt == 2) bf(y ~ gp(x) + gp(x2)) else bf(y ~ gp(x) + gp(x2) + gp(x3))
cat(sprintf("START peak %.0f MB\n", peak()))
for (r in seq_len(reps)) {
  arms <- if (r %% 2) arms0 else rev(arms0)
  for (a in arms) {
    set_arm(a)
    t0 <- proc.time()[[3]]
    f <- suppressWarnings(suppressMessages(frm(fo, data = d)))
    el <- proc.time()[[3]] - t0
    set_arm("lane")
    cat(sprintf("COST n %d terms %d rep %d %s | ll %.6f c%d | wall %.2f | peak %.0f MB\n",
                n, nt, r, a, as.numeric(logLik(f)), f$opt$convergence, el,
                peak()))
    rm(f); invisible(gc())
    flush.console()
  }
}
cat("COST DONE\n")
