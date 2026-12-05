# Reviewer short check (lane ppout, fix round 1): does comparing a count
# quantile in the tail p is given in (rather than switching to the
# survivor above p = 1/2) close the remaining round-trip failures of
# ppout-rv-short2.R? Patches pp_quantile_out() in this session only.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- deparse(ns$pp_quantile_out)
hit <- grep("use_s <- lpl > log(0.5)", src, fixed = TRUE)
cat("patch line found:", length(hit), "\n")
src[hit] <- sub("use_s <- lpl > log(0.5)",
                "use_s <- if (disc) !spec$lower.tail else lpl > log(0.5)",
                src[hit], fixed = TRUE)
f2 <- eval(parse(text = src))
environment(f2) <- ns
utils::assignInNamespace("pp_quantile_out", f2, ns = "frmtmb")
source("C:/Users/adf44/source/r/frmtmb-wt-ppout/dev/reviews/ppout-rv-short2.R")
