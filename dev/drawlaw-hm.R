# Lane drawlaw, backlog 6474, after building: on a built library, which
# fits predict() (1000 draws, seed 1, the summary) warns of class
# frmtmb_draw_heavy_mean, with its rows and largest k, and the first
# predict()'s time.
# Usage: Rscript dev/drawlaw-hm.R <lib or "base"> <group> [...]
#   groups as dev/drawlaw-yk.R
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/drawdir-cases.R")
q <- function(expr) suppressMessages(suppressWarnings(expr))
ids_of <- function(g) {
  switch(g,
    p28 = c("mix40:mixture_poisson:boundary:1",
            "mix40:mixture_poisson:boundary:28"),
    mix40g = paste0("mix40:mixture_gaussian:boundary:", 1:40),
    mix40p = paste0("mix40:mixture_poisson:boundary:", 1:40),
    mix40c = paste0("mix40:mixture_cumulative:interior:", 1:40),
    dc_ids(g))
}
for (g in args[-1]) {
  for (id in ids_of(g)) {
    fit <- tryCatch(q(dc_fit(id))$fit, error = function(e) NULL)
    if (is.null(fit)) {
      cat(sprintf("%-44s no fit\n", id))
      next
    }
    said <- character(0)
    t0 <- proc.time()[[3]]
    set.seed(1)
    ok <- tryCatch({
      withCallingHandlers(predict(fit, ndraws = 1000),
        frmtmb_draw_heavy_mean = function(w) {
          said <<- c(said, conditionMessage(w))
          invokeRestart("muffleWarning")
        }, warning = function(w) invokeRestart("muffleWarning"),
        message = function(m) invokeRestart("muffleMessage"))
      TRUE
    }, error = function(e) FALSE)
    t1 <- proc.time()[[3]] - t0
    hm <- if (!length(said)) "none" else {
      sub("^predict[(][)]: at ([0-9]+) of ([0-9]+) rows.*Pareto k up to ([-0-9.e]+),.*$",
          "rows \\1 of \\2 k \\3", said[1])
    }
    cat(sprintf("%-44s %s heavy %s | %.1f s\n", id,
                if (ok) "ok" else "ERROR", hm, t1))
  }
}
cat("DONE\n")
