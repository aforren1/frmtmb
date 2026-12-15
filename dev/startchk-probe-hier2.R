# Lane startchk: can the habit vignette reach a certified fit_20 at the
# higher point by its own means (a start, optCtrl, restarts)? Runs the
# vignette up to fit_20, keeps the start check's refit, then refits from
# it in several ways, first without the start check, then the best one
# as the vignette would run it.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe-hier2.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
src <- tempfile(fileext = ".R")
knitr::purl("vignettes/habit.Rmd", output = src, quiet = TRUE, documentation = 0)
code <- readLines(src)
code <- code[seq_len(grep("^fit_20 <-", code)[1] - 1L)]
owd <- setwd("vignettes")
eval(parse(text = code), envir = globalenv())
setwd(owd)
d20 <- droplevels(subset(dat, group == "20day"))

show <- function(lab, f, s) {
  cc <- f$cache$conv_classes
  cat(sprintf("%-28s obj %.5f | %s | code %s %s | classes %s | level %s | reasons %s | %.1f s\n",
              lab, f$opt$objective, if (is.null(f$opt$message)) "" else "",
              f$opt$convergence, f$opt$message,
              paste(cc, collapse = ","), f$cert$level,
              paste(names(f$cert$reasons), collapse = ","), s))
}
run <- function(lab, ...) {
  t0 <- proc.time()[["elapsed"]]
  f <- tryCatch(withCallingHandlers(frm(habit_hier, data = d20, ...),
                  warning = function(w) invokeRestart("muffleWarning")),
                error = function(e) { cat(lab, "ERROR", conditionMessage(e), "\n"); NULL })
  if (!is.null(f)) show(lab, f, proc.time()[["elapsed"]] - t0)
  f
}

suppressMessages(trace("cert_starts_irregular", where = ns, print = FALSE,
  exit = quote(assign("HIER_FB", fb, globalenv()))))
f0 <- run("vignette (default)", start = start_habit)
suppressMessages(untrace("cert_starts_irregular", where = ns))
fb <- HIER_FB
show("its refit", fb, NA)
saveRDS(list(estimates = fb$estimates, opt = fb$opt),
        "dev/startchk-out/probe-hier2-refit.rds")
cat("refit beta:\n"); print(fb$estimates$beta, digits = 8)

off <- function(...) frmtmb_control(starts = 0, ...)
big <- list(iter.max = 5000, eval.max = 5000)
a1 <- run("A1 refit est, starts 0", start = fb$estimates, control = off())
a2 <- run("A2 A1 + optCtrl, restarts 5", start = fb$estimates,
          control = off(optCtrl = big, restarts = 5))
a3 <- run("A3 refit beta only", start = list(beta = fb$estimates$beta), control = off())
a4 <- run("A4 refit beta 2 dp", start = list(beta = round(fb$estimates$beta, 2)),
          control = off())
a5 <- run("A5 start_habit + optCtrl, r5", start = start_habit,
          control = off(optCtrl = big, restarts = 5))
a6 <- if (!is.null(a1)) run("A6 restart A1 est", start = a1$estimates, control = off())

cand <- list(A3 = a3, A4 = a4, A5 = a5)
ok <- vapply(cand, function(f) !is.null(f) && f$opt$objective <= 2566.84 &&
               !length(f$cache$conv_classes), NA)
cat("candidates at or above the higher point, converged:", names(cand)[ok], "\n")
if (any(ok)) {
  nm <- names(cand)[ok][1]
  st <- switch(nm, A3 = list(beta = fb$estimates$beta),
               A4 = list(beta = round(fb$estimates$beta, 2)), A5 = start_habit)
  ctl <- if (nm == "A5") frmtmb_control(optCtrl = big, restarts = 5) else frmtmb_control()
  fv <- run(paste(nm, "as the vignette, default starts"), start = st, control = ctl)
  print(fv$cert$reasons)
  ev <- fv$cert$evidence$starts
  print(ev[c("moved", "gain", "reach", "agree", "refit")])
}
cat("PROBE HIER2 DONE\n")
