# Lane cumse, fix round 2: an R profile (R_PROFILE_USER) that, once
# frmtmb loads, prints one line "CUMSE-AXIS ..." for every call of
# se_axis_remeasure() that changed a Hessian (to stderr, not as a
# message), so that a run of the suites or of the equivalence survey says
# whether the new rule reached a fit, and which rows. A build without the
# function prints nothing.
local({
  setHook(packageEvent("frmtmb", "onLoad"), function(...) {
    ns <- asNamespace("frmtmb")
    if (!exists("se_axis_remeasure", envir = ns, inherits = FALSE)) return()
    suppressMessages(trace("se_axis_remeasure", where = ns, print = FALSE,
      tracer = quote(.cumse_d0 <- diag(H)),
      exit = quote({
        rv <- returnValue()
        if (!is.null(rv)) {
          rows <- attr(rv$H, "remeasured")
          # to stderr and not as a condition, which a test's
          # expect_silent() or expect_no_message() would catch
          cat("CUMSE-AXIS rows ", paste(rows, collapse = ","),
              " diag before ",
              paste(format(.cumse_d0[rows], digits = 4), collapse = " "),
              " after ",
              paste(format(diag(rv$H)[rows], digits = 4), collapse = " "),
              "\n", sep = "", file = stderr())
        }
      })))
  })
})
