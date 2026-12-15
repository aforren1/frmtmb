# Lane startchk probe 8: is the start check's map from the user's point to
# the centered tape the tape's own (ct$pc at the fit)? two_slopes seed 2.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat/test-slope-center.R")
i0 <- grep("^slopecenter_data <- ", src); i1 <- i0 + 33
eval(parse(text = src[i0:i1]))
ns <- asNamespace("frmtmb")
d <- slopecenter_data("two_slopes", 2)
f <- suppressWarnings(frm(y ~ 1 + (1 + x1 + x2 | g), data = d,
                          control = frmtmb_control(starts = 0)))
pf <- f$opt$par
ct <- ns$centered_tape(f)
tpl <- ns$outer_into_template(f$estimates, pf, f$frame)
pc_mine <- ns$outer_from_template(ns$autoscale_map(tpl, ct$plan, "scaled"), ct$obj, f$frame)
cat("names user:", names(pf), "\n")
cat("ct$pc     :", signif(ct$pc, 8), "\n")
cat("mine      :", signif(as.numeric(pc_mine), 8), "\n")
cat("fn user   :", f$obj$fn(pf), " fit objective:", f$opt$objective, "\n")
cat("fn ct(pc) :", ct$obj$fn(ct$pc), "\n")
cat("fn ct(mine):", ct$obj$fn(as.numeric(pc_mine)), "\n")
# raw_tpl round trip: the tape's own inverse at ct$pc
back <- ns$outer_from_template(ct$raw_tpl(ct$pc), f$obj, f$frame)
cat("raw(ct$pc):", signif(as.numeric(back), 8), "\n")
cat("pf        :", signif(as.numeric(pf), 8), "\n")
# the template's random effects: f$estimates vs ct$est
cat("est names:", names(f$estimates), "\n")
cat("PROBE8 DONE\n")
