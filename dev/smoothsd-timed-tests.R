# Lane smoothsd: one test file in one R process, as dev/release/run-tests.R
# runs it, with every outermost fit_assembled() call timed. A line
#   FIT <file> <i> smooth=<0/1> t=<s> ssr_t=<s> moved=<gain or -> ll=<ll>
# per fit; ssr_t is the time inside smooth_sd_refit() and the Newton
# steps after a refit it kept are not in it. SMOOTHSD_ARM=before reads
# rellib-r23 only.
# Usage: Rscript dev/smoothsd-timed-tests.R <package> <test file>
local({
arm <- Sys.getenv("SMOOTHSD_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-smoothsd-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressMessages(library(testthat))
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]
f <- a[2]
suppressMessages(library(p, character.only = TRUE))
cat("lib: ", p, " ", dirname(find.package(p)), "; frmtmb ",
    dirname(find.package("frmtmb")), " arm ", arm, "\n", sep = "")
ns <- asNamespace("frmtmb")
st <- new.env()
st$depth <- 0L
st$i <- 0L
st$ssr <- 0
fa <- ns$fit_assembled
wrap_fa <- function(...) {
  st$depth <- st$depth + 1L
  on.exit(st$depth <- st$depth - 1L)
  if (st$depth > 1L) return(fa(...))
  st$ssr <- 0
  st$moved <- NULL
  t0 <- proc.time()[["elapsed"]]
  r <- fa(...)
  t <- proc.time()[["elapsed"]] - t0
  sm <- any(vapply(r$frame$re_blocks %||% list(), function(bk) {
    identical(bk$covstruct, "smooth")
  }, NA))
  if (inherits(r, "frmtmb_fit")) {
    st$i <- st$i + 1L
    ll <- tryCatch(suppressWarnings(as.numeric(logLik(r))),
                   error = function(e) NA_real_)
    cat(sprintf("FIT %s %d smooth=%d t=%.3f ssr_t=%.3f moved=%s ll=%.8f\n",
                basename(f), st$i, sm, t, st$ssr,
                if (is.null(st$moved)) "-" else format(st$moved, digits = 6),
                ll))
  }
  r
}
`%||%` <- function(x, y) if (is.null(x)) y else x
utils::assignInNamespace("fit_assembled", wrap_fa, "frmtmb")
if (exists("smooth_sd_refit", envir = ns, inherits = FALSE)) {
  ssr <- ns$smooth_sd_refit
  utils::assignInNamespace("smooth_sd_refit", function(...) {
    t0 <- proc.time()[["elapsed"]]
    r <- ssr(...)
    st$ssr <- st$ssr + proc.time()[["elapsed"]] - t0
    if (!is.null(r)) st$moved <- c(st$moved, r$smooth_sd_refit$gain)
    r
  }, "frmtmb")
}
res <- test_file(f, package = p, env = testthat::test_env(p),
                 reporter = "silent")
r <- as.data.frame(res)
cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=",
    sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped),
    " warn=", sum(r$warning), "\n", sep = "")
})
