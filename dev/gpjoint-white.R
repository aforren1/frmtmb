# Lane gpjoint: is a short row's reference a regular maximum? For each row
# the reference's theta (REF line of dev/gpjoint-out/grid-base-*.log) is
# fit again as a start on the base build, and each exact gp() block's
# length scales are read against the floor gp_relin_regular() holds a
# relinearized descent to (gp_relin_ls_min times the median distance from
# a position to its nearest neighbor). WHITE where a block is below it.
#   Rscript dev/gpjoint-white.R <rows file or set:cl:cn:n:seed,...>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM base | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
rows <- if (file.exists(args[1])) readLines(args[1]) else
  strsplit(args[1], ",")[[1]]
refs <- list()
for (f in Sys.glob("dev/gpjoint-out/grid-base-*.log")) {
  for (l in grep("^REF ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- gsub(" ", ":", sub("^REF ", "", p[1]))
    th <- as.numeric(strsplit(sub("^theta ", "", p[3]), " ")[[1]])
    refs[[key]] <- list(ll = as.numeric(strsplit(p[2], " ")[[1]][2]),
                        theta = th)
  }
}
for (key in rows) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  rf <- refs[[key]]
  w <- character(0)
  fit <- withCallingHandlers(
    frm(m$fo, data = m$d, family = m$fam, start = list(theta = rf$theta)),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  th <- fit$estimates$theta
  ratio <- vapply(fit$frame$re_blocks, function(bk) {
    if (!identical(bk$covstruct, "gp")) return(NA_real_)
    D <- sqrt(Reduce(`+`, bk$aux_D2))
    D[D <= 0] <- Inf
    nn <- stats::median(apply(D, 1L, min))
    min(exp(th[bk$theta_idx[-1L]])) / nn
  }, 0)
  white <- any(ratio < ns$gp_relin_ls_min, na.rm = TRUE)
  cat(sprintf("WHITE %s | ref %.6f refit %.6f c%d [%s] | ls/gap %s | %s\n",
              gsub(":", " ", key), rf$ll, as.numeric(logLik(fit)),
              fit$opt$convergence, paste(unique(w), collapse = ","),
              paste(sprintf("%.3f", ratio[!is.na(ratio)]), collapse = " "),
              if (white) "WHITE" else "REGULAR"))
  flush.console()
}
cat("WHITE DONE\n")
