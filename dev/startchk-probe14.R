# Lane startchk probe 14 (cause E, after the anchored reading): on
# test-quadrature-nested.R's skew normal over (1 | ga/gb), the check reads
# an end 12.73 higher with the rule anchored at the end, and the refit
# from it ends at the fit. Read the highest ends with the rule anchored at
# the end on more nodes, with Laplace, and with the test's own integral
# (stats::integrate, no package code).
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
for (nm in c("quad_nest_sn_data", "quad_nest_at", "quad_nest_sn_nll")) grab(nm)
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
cat("fit -logLik", f$opt$objective, " par", signif(f$opt$par, 4), "\n")
suppressMessages(trace("cert_start_check", where = ns, print = FALSE,
  exit = quote(assign("DBG", list(ends = ends, v_end = v_end, v_fit = v_fit), globalenv()))))
sc <- ns$cert_start_check(f, 16L)
cat("moved", sc$moved, "gain", sc$gain, "reach", sc$reach, "tape", sc$tape, "\n")
cat("v_fit", DBG$v_fit, " ends - v_fit:", round(sort(DBG$v_end - DBG$v_fit), 3), "\n")
o <- order(DBG$v_end)[1:4]
for (j in o) {
  p <- DBG$ends[[j]]$user
  a1 <- quad_nest_at(f, p, c(11, 15))
  a2 <- quad_nest_at(f, p, c(31, 41))
  ex <- tryCatch(quad_nest_sn_nll(d0, p), error = function(e) NA)
  cat(sprintf("end %2d anchored %.4f | nodes11,15 %.4f nodes31,41 %.4f laplace %.4f integrate %.4f | par %s\n",
              j, DBG$v_end[j] - DBG$v_fit, a1[["nested"]] - DBG$v_fit,
              a2[["nested"]] - DBG$v_fit, a1[["laplace"]] - DBG$v_fit, ex - DBG$v_fit,
              paste(signif(p, 4), collapse = " ")))
}
cat("at fit: integrate", quad_nest_sn_nll(d0, f$opt$par), "\n")
cat("PROBE14 DONE\n")
