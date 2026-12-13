# Lane dcorpus, punch round 1: the c-ext-spat-car-pois tape at the point
# the review's multi-start found (dev/dcorpus-rev-beat3.tsv: 383.95,
# 149.538, -82.768, 2.4943e+13), beside the reference point. A poisson
# log-likelihood is at most the saturated one, sum(y log y - y -
# lgamma(y + 1)), so a negative log-likelihood below minus that bound is
# not a likelihood.
#   Rscript dev/dcorpus-carpois.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
suppressPackageStartupMessages(library(frmtmb.spatial))
cs <- fc_load_case("dev/fitcorpus/cases/c-ext-spat-car-pois.R")
d <- cs$data(cs$seed)
f <- suppressWarnings(suppressMessages(cs$fit(d)))
tab <- fc_read_tsv("dev/fitcorpus/data/refs/c-ext-spat-car-pois.tsv")
pr <- as.numeric(tab$p_ref[tab$outer %in% c(TRUE, "TRUE")])
pb <- c(383.95, 149.538, -82.768, 2.4943e+13)
y <- d[[all.vars(f$bform$formula)[1]]]
sat <- sum(ifelse(y > 0, y * log(y), 0) - y - lgamma(y + 1))
cat("keys", paste(fc_outer_keys(f), collapse = ", "), "\n")
cat(sprintf("tape at the reference %.10g; at the review's point %.6g\n",
            f$obj$fn(pr), f$obj$fn(pb)))
cat(sprintf("saturated poisson log-likelihood %.6g: no negative ",
            sat), "log-likelihood can be below", -sat, "\n")
cat("CARPOIS DONE\n")
