# ciharden-run1.R with a trace on fit_end_deferred_checks(): one line per
# deferred run with the level before (what the old code gave) and after.
# The level is read from the records alone: fit_cert() calls sdr_of(),
# which runs a pending deferred check itself
setHook(packageEvent("frmtmb", "onLoad"), function(...) {
  ns <- asNamespace("frmtmb")
  log <- Sys.getenv("DEFER_LOG")
  tf <- basename(commandArgs(trailingOnly = TRUE)[3])
  lev <- function(fit) {
    rs <- c(fit$cert$reasons, fit$cache$cert_late)
    if (is.null(fit$cert)) return("NOCERT")
    ns$cert_level_of(lapply(rs, function(r) list(level = r$level)))
  }
  trace("fit_end_deferred_checks", where = ns, print = FALSE,
    tracer = bquote({
      .n <- length(fit$cache$fit_end_deferred)
      .lv0 <- if (.n) .(lev)(fit)
      .k0 <- length(fit$cache$cert_late)
    }),
    exit = bquote({
      if (.n) {
        .add <- vapply(fit$cache$cert_late[seq_along(fit$cache$cert_late) > .k0],
                       `[[`, "", "reason")
        cat(.(tf), " DEFERRED n=", .n, " before=", .lv0, " after=", .(lev)(fit),
            " added=", paste(.add, collapse = ","), "\n", sep = "",
            file = .(log), append = TRUE)
      }
    }))
})
# and one line per ord_degenerate record: the plain warning it replaces
# left no record, so the level of such a fit can rise
setHook(packageEvent("frmtmb", "onLoad"), function(...) {
  ns <- asNamespace("frmtmb")
  log <- Sys.getenv("DEFER_LOG")
  tf <- basename(commandArgs(trailingOnly = TRUE)[3])
  trace("cert_signal", where = ns, print = FALSE, tracer = bquote({
    if (identical(reason, "ord_degenerate")) {
      cat(.(tf), " ORD_DEGENERATE pars=", paste(pars, collapse = ","),
          "\n", sep = "", file = .(log), append = TRUE)
    }
  }))
})
source("C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/ciharden-run1.R")
