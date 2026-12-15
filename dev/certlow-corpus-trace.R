# Lane certlow (item 6 count): print one line per fit whose
# standard-error check loses a standard error with reason "flat" (read
# at se_report()'s exit), into the case's run log. Sourced by fc_setup()
# of this copy only; it changes no result.
suppressMessages(trace("se_report", where = asNamespace("frmtmb"),
  print = FALSE, exit = quote({
    if (exists("quiet", inherits = FALSE)) {
      fl <- lost[!bnd & !quiet & lost == "flat"]
      if (length(fl)) {
        cat("SELOST_FLAT", paste(names(fl), collapse = ","),
            "| all lost:", paste0(names(lost), "=", lost, collapse = ","),
            "\n")
      }
    }
  })))
