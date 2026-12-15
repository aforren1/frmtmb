# Lane startchk probe 16: the [JOIN] draws that join-m3's check moved to
# the maximum and join-m4's no-maximum rule skipped. For each, the first
# fit's records (reason, level, text head) as the start check's route
# sees them, and what cert_starts_nomax() returns.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe16.R
source("dev/startchk-corpus/lib.R")
fc_setup("C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote({
    nm <- cert_starts_nomax(fit, recs)
    cat(sprintf("  first fit: -logLik %.6f code %s; nomax: %s\n", fit$opt$objective,
                fit$opt$convergence, paste(nm, collapse = ",")))
    for (r in recs) {
      cat(sprintf("    record %s | %s | %s\n", r[["reason"]] %||% "?",
                  r[["level"]] %||% r[["cls"]] %||% "?",
                  substr(gsub("\\s+", " ", r[["text"]] %||% r[["message"]] %||% ""), 1, 240)))
    }
  })))
todo <- list(list("d-gp-hbypois", 0:1), list("d-nl-pole-reslope", c(0L, 2L, 4L)))
for (t in todo) {
  cs <- fc_load_case(file.path(fc_root(), "cases", paste0(t[[1]], ".R")))
  for (k in t[[2]]) {
    cat(sprintf("== %s k %d\n", t[[1]], k))
    d <- fc_draw_data(cs, k)
    fit <- withCallingHandlers(cs$fit(d),
      warning = function(w) { cat("  warning:", substr(conditionMessage(w), 1, 200), "\n");
                              invokeRestart("muffleWarning") },
      message = function(m) { cat("  message:", substr(conditionMessage(m), 1, 200), "\n");
                              invokeRestart("muffleMessage") })
    cat(sprintf("  reported -logLik %.6f\n", fit$opt$objective))
  }
}
cat("PROBE16 DONE\n")
