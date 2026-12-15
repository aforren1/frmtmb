# Lane startchk probe 12 (cause E): on test-quadrature-nested.R's skew
# normal over (1 | ga/gb), quadrature = TRUE, the start check reads an end
# 1.17 higher than the fit, and the refit from it does not end above. Read
# each end's value on the frozen tape (what the check reads) and with the
# rule anchored at the end (what the fit's own loop reads).
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-startchk/tests/testthat/test-quadrature-nested.R")
grab <- function(name) {
  i0 <- grep(paste0("^", name, " <- function"), src)
  i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
  eval(parse(text = src[i0:i1]), envir = globalenv())
}
for (nm in c("quad_nest_sn_data", "quad_nest_at")) grab(nm)
environment(quad_nest_at) <- ns
d0 <- quad_nest_sn_data()
fo <- bf(y ~ x + (1 | ga / gb))
st <- unclass(par_template(fo, data = d0, family = skew_normal()))
for (cp in names(st)) {
  nm <- names(st[[cp]])
  if (!is.null(nm)) st[[cp]][grepl("alpha", nm)] <- 0
}
f <- suppressWarnings(frm(fo, data = d0, family = skew_normal(), quadrature = TRUE,
                          start = st, control = frmtmb_control(starts = 0)))
cat("fit -logLik", f$opt$objective, " obj$fn(pf)", f$obj$fn(f$opt$par), "\n")
suppressMessages(trace("cert_start_check", where = ns, print = FALSE,
  exit = quote(assign("DBG", list(ends = ends, v_end = v_end, v_fit = v_fit), globalenv()))))
sc <- ns$cert_start_check(f, 16L)
cat("moved", sc$moved, "gain", sc$gain, "reach", sc$reach, "tape", sc$tape, "\n")
o <- order(DBG$v_end)[1:4]
for (j in o) {
  p <- DBG$ends[[j]]$user
  at <- quad_nest_at(f, p, c(11, 15))
  cat(sprintf("end %2d frozen %.5f  anchored-at-end %.5f  laplace %.5f  | par %s\n", j,
              DBG$v_end[j] - DBG$v_fit, -at[["nested"]] - DBG$v_fit, -at[["laplace"]] - DBG$v_fit,
              paste(signif(p, 4), collapse = " ")))
}
at0 <- quad_nest_at(f, f$opt$par, c(11, 15))
cat("at fit: anchored", -at0[["nested"]], " laplace", -at0[["laplace"]], "\n")
cat("PROBE12 DONE\n")
