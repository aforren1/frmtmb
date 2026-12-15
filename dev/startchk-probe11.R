# Lane startchk probe 11: two_slopes seed 2 on the centered tape. Where do
# the starts end, and does a plain nlminb from the centered cold start
# (the pre-fit's) reach the fit?
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat/test-slope-center.R")
i0 <- grep("^slopecenter_data <- ", src); i1 <- i0 + 33
eval(parse(text = src[i0:i1]))
ns <- asNamespace("frmtmb")
d <- slopecenter_data("two_slopes", 2)
f <- suppressWarnings(frm(y ~ 1 + (1 + x1 + x2 | g), data = d, control = frmtmb_control(starts = 0)))
suppressMessages(trace("cert_start_check", where = ns, print = FALSE,
  exit = quote(assign("DBG", list(st = st, ends = ends, v_end = v_end, v_fit = v_fit,
                                  p_run = p_run, p0 = p0), globalenv()))))
sc <- ns$cert_start_check(f, 16L)
cat("p_run (centered fit):", signif(DBG$p_run, 5), "\n")
cat("p0 (cold, mapped)   :", signif(DBG$p0, 5), "\n")
for (j in 1:4) {
  cat("start", j, ":", signif(DBG$st[j, ], 4), "\n")
  cat("  end :", signif(DBG$ends[[j]]$run, 4), " value", DBG$v_end[j] - DBG$v_fit, "\n")
}
ct <- ns$centered_tape(f)
fa <- ns$autoscale_frame(f$frame, ct$plan)
tpl <- ns$make_start(fa, NULL, NULL)
pc0 <- as.numeric(ns$outer_from_template(tpl, ct$obj, fa))
cat("centered cold (pre-fit's):", signif(pc0, 5), "\n")
o <- stats::nlminb(pc0, ct$obj$fn, ct$obj$gr)
cat("plain nlminb from it:", o$objective - DBG$v_fit, o$convergence, o$message, "\n")
o2 <- stats::nlminb(DBG$p0, ct$obj$fn, ct$obj$gr)
cat("plain nlminb from p0:", o2$objective - DBG$v_fit, o2$convergence, o2$message, "\n")
o3 <- stats::nlminb(DBG$st[2, ], ct$obj$fn, ct$obj$gr)
cat("plain nlminb from start 2:", o3$objective - DBG$v_fit, o3$convergence, o3$message, "\n")
cat("PROBE11 DONE\n")
