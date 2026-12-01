# Lane quadanchor: where a run-off quadrature fit's time goes. Rprof over
# one fit of dev/quadanchor-probe.R's case; the top functions by total
# time, and the count and time of quad_fit()'s score, quad_settle()'s
# rounds and every MakeADFun with integrate =.
#   Rscript dev/quadanchor-prof.R <lib|base> <case> <k>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(a[2])
d <- m$d
d$y <- d$y * (1 + 2e-15 * as.integer(a[3]))
n_tape <- 0L
t_tape <- 0
tr <- function() {
  n_tape <<- n_tape + 1L
}
trace(RTMB::MakeADFun, tracer = quote(if (!is.null(integrate)) {
  assign("n_tape", get("n_tape", globalenv()) + 1L, globalenv())
}), print = FALSE)
pf <- tempfile()
Rprof(pf, interval = 0.02)
t0 <- proc.time()[["elapsed"]]
f <- suppressWarnings(suppressMessages(
  frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
      start = list(betad = m$start))))
el <- proc.time()[["elapsed"]] - t0
Rprof(NULL)
cat("lib:", dirname(find.package("frmtmb")), "\n")
cat(sprintf("fit %.1f s, rule tapes (MakeADFun with integrate =) %d\n", el,
            n_tape))
s <- summaryRprof(pf)$by.total
keep <- c("quad_fit", "quad_settle", "escape_stationary", "escape_pullback",
          "hold", "out$hold", "quad_sd_up_escape", "se_check", "sdr_of",
          "tape_at", "optimize_obj", "RTMB::MakeADFun", "MakeADFun",
          "se_check_at_fit", "check_convergence", "newton_polish",
          "quad_sd_up_escape", "sdreport", "TMB::sdreport")
print(s[rownames(s) %in% paste0("\"", keep, "\""), c("total.time",
                                                      "total.pct")])
