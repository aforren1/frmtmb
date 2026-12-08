# Lane gpjoint: rows fit on the base build and with the prototype
# (dev/gpjoint-proto.R) in one process, beside the reference that
# dev/gpjoint-grid.R recorded on the base (dev/gpjoint-out/grid-base-*.log).
#   Rscript dev/gpjoint-try.R <rows set:cl:cn:n:seed,...|file> <arms>
#   arms: comma list of base, cov (hsgp covariance only), joint, proto
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM try | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
source("dev/gpjoint-proto.R")
rows <- if (file.exists(args[1])) readLines(args[1]) else
  strsplit(args[1], ",")[[1]]
rows <- strsplit(rows, ":")
arms <- strsplit(args[2], ",")[[1]]
refs <- list()
for (f in Sys.glob("dev/gpjoint-out/grid-base-*.log")) {
  for (l in grep("^REF ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " +")[[1]]
    refs[[paste(p[2:6], collapse = ":")]] <- as.numeric(p[9])
  }
}
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
for (r in rows) {
  key <- paste(r, collapse = ":")
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  txt <- character(0)
  for (a in arms) {
    proto_off()
    if (a == "cov") proto_on(joint = FALSE)
    if (a == "joint") proto_on(cov = FALSE)
    if (a == "proto") proto_on()
    if (a == "src") proto_src_on()
    res <- fitq(m$fo, data = m$d, family = m$fam)
    proto_off()
    txt <- c(txt, if (inherits(res$fit, "error")) {
      sprintf("%s ERROR %s", a, substr(conditionMessage(res$fit), 1, 60))
    } else {
      sprintf("%s %.6f c%d [%s] %.2f", a, as.numeric(logLik(res$fit)),
              res$fit$opt$convergence, paste(res$warn, collapse = ","),
              res$el)
    })
  }
  cat(sprintf("TRY %s | %s | ref %.6f\n", gsub(":", " ", key),
              paste(txt, collapse = " | "), refs[[key]] %||% NA_real_))
  flush.console()
}
cat("TRY DONE\n")
