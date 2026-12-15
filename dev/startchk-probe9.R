# Lane startchk probe 9: the start check's values of the ends, on the
# centered tape and on the user's, two_slopes seed 2.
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
suppressMessages(trace("cert_start_check", where = ns, print = FALSE,
  exit = quote(assign("DBG", list(v_fit = v_fit, v_end = v_end, ends = ends,
                                  fnv = vapply(ends, fn, 0), vu = v_user), globalenv()))))
sc <- ns$cert_start_check(f, 16L)
cat("reach", sc$reach, "tape", sc$tape, "\n")
cat("v_fit centered", DBG$v_fit, " v_user", DBG$vu, "\n")
print(round(cbind(centered = DBG$v_end, user = DBG$fnv, diff = DBG$v_end - DBG$fnv), 6))
pf <- f$opt$par
cat("pf  :", signif(pf, 6), "\n")
for (j in 1:3) cat("end", j, ":", signif(DBG$ends[[j]], 6), "\n")
cat("PROBE9 DONE\n")
