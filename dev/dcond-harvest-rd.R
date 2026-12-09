# Lane dcond (design round d089), phase 1a, item 3: calibration harvest.
#
# Runs ONE source of fits and measures every frmtmb_fit that frm()
# returns there with dcond_measure() (dev/dcond-measure-lib.R), at the
# moment frm() returns it, with the objective's state restored after.
# frm() is traced in the frmtmb namespace (exit hook), so the fits are
# the test suite's and the examples' own, not retyped constructions.
#
# This copy also traces the exported binding on the search path, which
# example code reaches (dev/dcond-harvest.R traces the namespace only,
# which is what testthat code reaches).
# Usage (from the worktree root):
#   Rscript dev/dcond-harvest.R test <tests/testthat/test-x.R> <out.rds>
#   Rscript dev/dcond-harvest.R rd   <man/x.Rd>                <out.rds>
#
# Every fit frm() returns is counted (`captured`); at most `max_fits`
# per source are measured (`measured`), and both counts are saved, so
# the cap is visible in the summary.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
mode <- args[1L]
src <- args[2L]
out <- args[3L]
suppressPackageStartupMessages({
  library(frmtmb)
  library(testthat)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("source", mode, src, "\n")
source("dev/dcond-measure-lib.R")

max_fits <- 60L
.dcond <- new.env()
.dcond$captured <- 0L
.dcond$measured <- 0L
.dcond$rows <- list()
.dcond$ctx <- list()
.dcond$detail <- list()
.dcond$label <- sub("[.](R|Rd)$", "", basename(src))

.dcond_hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .dcond$captured <- .dcond$captured + 1L
  if (.dcond$measured >= max_fits) return(invisible(NULL))
  id <- paste0(.dcond$label, "#", .dcond$captured)
  # the measurement must not reach the test's own expectations: no
  # condition escapes, and the RNG stream is put back
  seed <- if (exists(".Random.seed", globalenv())) {
    get(".Random.seed", globalenv())
  }
  res <- tryCatch(suppressWarnings(suppressMessages({
    t0 <- proc.time()[["elapsed"]]
    m <- dcond_measure(fit, id, budget_s = 120)
    m$t_measure <- proc.time()[["elapsed"]] - t0
    list(m = m, ctx = dcond_context(fit, id))
  })), error = function(e) {
    list(m = data.frame(id = id, note = paste("error:",
                                                conditionMessage(e))),
         ctx = NULL)
  })
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  .dcond$measured <- .dcond$measured + 1L
  .dcond$rows[[id]] <- res$m
  .dcond$ctx[[id]] <- res$ctx
  .dcond$detail[[id]] <- attr(res$m, "detail")
  invisible(NULL)
}

suppressMessages(trace("frm", exit = quote(.dcond_hook(returnValue())),
                       where = as.environment("package:frmtmb"),
                       print = FALSE))
suppressMessages(trace("frm", exit = quote(.dcond_hook(returnValue())),
                       where = asNamespace("frmtmb"), print = FALSE))
cat("traced in namespace:",
    inherits(get("frm", envir = asNamespace("frmtmb")), "functionWithTrace"),
    " on search path:",
    inherits(get("frm", envir = as.environment("package:frmtmb")),
             "functionWithTrace"), "\n")

t0 <- proc.time()[["elapsed"]]
run <- if (identical(mode, "test")) {
  tryCatch({
    r <- testthat::test_file(src, reporter = "silent", package = "frmtmb",
                             load_package = "none", stop_on_failure = FALSE)
    df <- as.data.frame(r)
    c(tests = nrow(df), failed = sum(df$failed), error = sum(df$error),
      skipped = sum(df$skipped))
  }, error = function(e) c(run_error = conditionMessage(e)))
} else {
  ex <- tempfile(fileext = ".R")
  tools::Rd2ex(src, ex, commentDontrun = TRUE, commentDonttest = FALSE)
  if (!file.exists(ex)) c(examples = "none") else {
    set.seed(1)
    tryCatch({
      suppressWarnings(suppressMessages(
        source(ex, local = new.env(parent = globalenv()), echo = FALSE)))
      c(examples = "ok")
    }, error = function(e) c(examples_error = conditionMessage(e)))
  }
}
el <- proc.time()[["elapsed"]] - t0
cat("run:", paste(names(run), run, sep = "=", collapse = " "), "\n")
cat("captured", .dcond$captured, "measured", .dcond$measured,
    "seconds", round(el, 1), "\n")
saveRDS(list(source = src, mode = mode, run = run,
             captured = .dcond$captured, measured = .dcond$measured,
             rows = .dcond$rows, ctx = .dcond$ctx, detail = .dcond$detail,
             seconds = el), out)
cat("DONE", src, "\n")
