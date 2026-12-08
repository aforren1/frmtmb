# Lane port224: brms 2.24.0's registry rows of tests.posterior_predict.R
# (posterior_predict:671, :679, :687, :695; brms's helper-posterior-
# predict.R contract checks over its family registry), judged ENTRY BY
# ENTRY. The ported row loops over every entry and holds only if all do,
# so its record says nothing about which entry fails; this probe runs
# each contract check on each entry alone, through the same adapter and
# the same brms helpers the generated file loads
# (brms_adapt_pp_helpers()), and prints one line per entry and check.
#
#   Rscript dev/port224-probe-registry.R > dev/port224-log/probe-registry.txt
#
# Seeds: brms's own (the checks set them: 42, 99, 7, 11).
source("dev/brmsport-suite.R")
brms_suite_set_libs()
brms_suite_header()
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(utils::packageVersion("frmtmb")), "\n")
env <- new.env(parent = globalenv())
sys.source("dev/brmsport-bin2-adapters.R", envir = env)
env$brms_adapt_pp_helpers(env)

checks <- c(matches = "expect_pp_output_matches_dist",
            pit = "expect_pp_pit_contract",
            trunc = "expect_pp_truncation",
            flags = "expect_pp_log_tail_flags")
args <- list(matches = list(i = 1L), pit = list(i = 1L, seed = 99),
             trunc = list(i = 1L), flags = list(i = 1L))
run_one <- function(f, entry, a) {
  msgs <- character()
  res <- tryCatch(
    withCallingHandlers(
      {
        do.call(f, c(list(entry), a))
        "holds"
      },
      expectation_success = function(e) invokeRestart("muffle_expectation"),
      expectation_failure = function(e) {
        msgs <<- c(msgs, conditionMessage(e))
        invokeRestart("muffle_expectation")
      },
      warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  if (identical(res, "holds") && length(msgs)) res <- "fails"
  list(res = res, msg = gsub("[\r\n]+", " ", paste(msgs, collapse = " || ")))
}
for (k in names(checks)) {
  entries <- if (k == "trunc") env$pp_test_entries(truncation = TRUE) else
    env$pp_test_entries()
  cat(sprintf("\n== %s (%s): %d entries\n", k, checks[[k]],
              length(entries)))
  n_ok <- 0L
  for (e in entries) {
    r <- run_one(get(checks[[k]], envir = env), e, args[[k]])
    if (identical(r$res, "holds")) n_ok <- n_ok + 1L
    cat(sprintf("%-6s %-32s %s %s\n", k, e$name, r$res,
                substr(r$msg, 1, 400)))
  }
  cat(sprintf("SUMMARY %s holds %d of %d\n", k, n_ok, length(entries)))
}

# Control: the same checks with the adapter's non-random outputs scaled
# by 1.001, which every value comparison must see. A check that still
# holds on the scaled adapter compares nothing.
orig <- env$brms_adapt_pp_output
env$brms_adapt_pp_output <- function(...) 1.001 * orig(...)
for (k in c("matches", "pit", "trunc", "flags")) {
  entries <- if (k == "trunc") env$pp_test_entries(truncation = TRUE) else
    env$pp_test_entries()
  n_ok <- 0L
  for (e in entries) {
    r <- run_one(get(checks[[k]], envir = env), e, args[[k]])
    if (identical(r$res, "holds")) {
      n_ok <- n_ok + 1L
      cat(sprintf("CONTROL %-6s %-32s still holds\n", k, e$name))
    }
  }
  cat(sprintf("CONTROL SUMMARY %s holds %d of %d on the scaled adapter\n",
              k, n_ok, length(entries)))
}
