# Short review (copy of smoothsd-review-prof.R): what dominates the time inside
# smooth_sd_refit() (Rprof over the call only), and how many optimizer
# iterations and evaluations each run takes against the fit's own.
# Lane build. Usage: Rscript <this> design seed  (designs of
# smoothsd-review-cost.R: add8, t2by, ...)
source("dev/reviews/smoothsd-review-common.R")
ns <- asNamespace("frmtmb")
on_fn <- ns$smooth_sd_refit
oo <- ns$optimize_obj
runs <- list()
utils::assignInNamespace("optimize_obj", function(...) {
  t0 <- proc.time()[["elapsed"]]
  r <- oo(...)
  runs[[length(runs) + 1L]] <<- c(t = proc.time()[["elapsed"]] - t0,
                                  iter = r$iterations %||% NA,
                                  evals = r$evaluations[["function"]] %||% NA,
                                  obj = r$objective)
  r
}, "frmtmb")
pf <- "dev/reviews/smoothsd-short-prof.out"
utils::assignInNamespace("smooth_sd_refit", function(...) {
  cat("runs before the refit:\n")
  print(do.call(rbind, runs))
  runs <<- list()
  Rprof(pf, interval = 0.01)
  on.exit({
    Rprof(NULL)
    cat("runs inside the refit:\n")
    print(do.call(rbind, runs))
  })
  on_fn(...)
}, "frmtmb")
src <- readLines("dev/reviews/smoothsd-review-cost.R")
i0 <- grep("^mk <- function", src)
i1 <- grep("^for \\(seed in seq_len", src) - 1L
eval(parse(text = src[i0:i1]))
a <- commandArgs(TRUE)
ds <- mk(a[1], as.integer(a[2]))
t0 <- proc.time()[["elapsed"]]
f <- frm(ds$fo, data = ds$d)
cat("fit total", proc.time()[["elapsed"]] - t0, "s\n")
s <- summaryRprof(pf)
cat("sampling time in the refit", s$sampling.time, "s\n")
print(utils::head(s$by.total[, c("total.time", "total.pct")], 30))
print(utils::head(s$by.self[, c("self.time", "self.pct")], 12))
