# Lane nestq: cost of one evaluation of each reference route at a point
# (seed 20261209, the Laplace fit's point), and the vectorized integral
# true_v() against the dstarts true_nll() there and at alpha 1e6.
# Run: Rscript dev/nestq-reftime.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^cat\\(\"\\\\n== 5 data", src) - 1)]))
source("dev/nestq-truev.R")
ns <- asNamespace("frmtmb")
d <- sim(20261209)
lf <- suppressWarnings(suppressMessages(frm(fo, data = d, family = skew_normal())))
p <- lf$opt$par
fr <- lf$frame
lap <- RTMB::MakeADFun(ns$build_objective(fr), fr$par_template,
                       random = "b", map = fr$map, silent = TRUE)
plan <- ns$quad_check_blocks(fr)
rule31 <- function(p) {
  pl <- ns$imp_par_list(fr$par_template, p, fr$map)
  qo <- ns$quad_nest_objective(fr, plan, ns$quad_nest_anchor(lap, plan, p),
                               c(31L, 31L), pl)
  qo$prime(pl)
  as.numeric(qo$fn(pl))
}
tm <- function(f) { t0 <- proc.time()[[3]]; v <- f(); c(v, proc.time()[[3]] - t0) }
print(rbind(rule31 = tm(function() rule31(p)),
            true_nll = tm(function() true_nll(p, d)),
            true_v = tm(function() true_v(p, d))), digits = 12)
q <- p; q[[4]] <- 1e6
print(rbind(true_nll = tm(function() true_nll(q, d)),
            true_v = tm(function() true_v(q, d))), digits = 12)
cat("done\n")
