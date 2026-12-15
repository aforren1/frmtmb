# Lane certlow (item 6 count): every fit whose standard-error check
# reports a loss with reason "flat" is logged, one line per fit, to
# dev/certlow-selost/<arm>--<R build>--<package>--<file>.txt. The tracer
# runs at se_report()'s exit and reads its final `lost`; it prints and
# changes nothing.
local({
  arm <- if (nzchar(Sys.getenv("FRMTMB_RELLIB"))) "after" else "before"
  dir <- "C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-selost"
  dir.create(dir, showWarnings = FALSE)
  out <- file.path(dir, paste0(arm, "--", basename(R.home()), "--", p, "--",
                               basename(f), ".txt"))
  unlink(out)
  Sys.setenv(CERTLOW_SELOST_FILE = out)
  suppressMessages(trace("se_report", where = asNamespace("frmtmb"),
    print = FALSE, exit = quote({
      if (exists("quiet", inherits = FALSE)) {
        fl <- lost[!bnd & !quiet & lost == "flat"]
        if (length(fl)) {
          cat("SELOST_FLAT", paste(names(fl), collapse = ","),
              "| all lost:", paste0(names(lost), "=", lost, collapse = ","),
              "\n", file = Sys.getenv("CERTLOW_SELOST_FILE"), append = TRUE)
        }
      }
    })))
})
