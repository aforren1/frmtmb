# Replays on frmtmb 0.88.0 the frm() calls that dev/runoff-ordeg.R (arm A)
# saved for the fits with an ord_degenerate record, from the same
# arguments, RNG state and frmtmb options, then reads summary() so that a
# check left to the first standard-error use runs. 0.88.0 has no
# certificate: the line lists the conditions each fit raised.
#
# Usage: Rscript dev/runoff-ordeg088.R <rds> ...
local({
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib/old088",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("RTMB ", as.character(utils::packageVersion("RTMB")), "; frmtmb ",
    as.character(utils::packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; brms ",
    as.character(utils::packageVersion("brms")), "\n", sep = "")
fm <- names(formals(frmtmb::frm))
for (p in commandArgs(trailingOnly = TRUE)) {
  for (e in readRDS(p)) {
    conds <- character(0)
    grab <- function(stage) function(c) {
      cl <- setdiff(class(c), c("warning", "message", "condition",
                                "simpleWarning", "simpleMessage"))
      conds <<- c(conds, paste0(stage, ":",
        if (inherits(c, "warning")) "W" else "M", "[",
        paste(cl, collapse = "/"), "] ",
        substr(gsub("[\r\n\t]+", " ", conditionMessage(c)), 1, 90)))
      invokeRestart(if (inherits(c, "warning")) "muffleWarning" else
        "muffleMessage")
    }
    if (!is.null(e$seed)) assign(".Random.seed", e$seed, envir = globalenv())
    old <- options(e$opts)
    drop <- setdiff(names(e$args), fm)
    fit <- withCallingHandlers(
      tryCatch(do.call(frmtmb::frm, e$args[setdiff(names(e$args), drop)]),
               error = function(x) {
                 conds <<- c(conds, paste0("fit:ERROR ", conditionMessage(x)))
                 NULL
               }),
      warning = grab("fit"), message = grab("fit"))
    if (!is.null(fit)) {
      withCallingHandlers(
        tryCatch(summary(fit), error = function(x) {
          conds <<- c(conds, paste0("summary:ERROR ", conditionMessage(x)))
        }),
        warning = grab("summary"), message = grab("summary"))
    }
    options(old)
    cat("FIT088\t", e$file, "\t", e$k, "\t", paste(e$tag, collapse = ","), "\t",
        if (is.null(fit)) NA else fit$opt$convergence, "\t",
        paste(drop, collapse = ","), "\t",
        if (length(conds)) paste(conds, collapse = " || ") else "none",
        "\n", sep = "")
  }
}
})
