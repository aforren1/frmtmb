# Lane gpjoint: a row's fit under the off and lane arms (as
# dev/gpjoint-fgrid.R), with each warning's message, theta, and the
# gradient's largest entry.
#   Rscript dev/gpjoint-look.R <set:cl:cn:n:seed,...>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM look | frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
nms <- c("gp_marginal_cov", "gp_marginal_joint", "gp_marginal_joint_max")
lane_f <- mget(nms, envir = ns)
e <- new.env()
sys.source("dev/gpjoint-out/gp-start-base.R", envir = e, keep.source = FALSE)
off_f <- lapply(stats::setNames(nms, nms), function(nm) {
  f <- e[[nm]]
  environment(f) <- ns
  f
})
for (key in strsplit(args[1], ",")[[1]]) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  for (a in c("off", "lane")) {
    fs <- if (a == "off") off_f else lane_f
    for (nm in nms) put(nm, fs[[nm]])
    w <- character(0)
    fit <- withCallingHandlers(frm(m$fo, data = m$d, family = m$fam),
      warning = function(c) {
        w <<- c(w, paste0(class(c)[1], ": ", substr(conditionMessage(c), 1, 160)))
        invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    for (nm in nms) put(nm, lane_f[[nm]])
    cat(sprintf("LOOK %s %s | ll %.8f c%d | maxgrad %.2e | theta %s | betad %s\n",
                gsub(":", " ", key), a, as.numeric(logLik(fit)),
                fit$opt$convergence, max(abs(fit$obj$gr(fit$opt$par))),
                paste(sprintf("%.4f", fit$estimates$theta), collapse = " "),
                paste(sprintf("%.4f", fit$estimates$betad), collapse = " ")))
    for (x in w) cat("   W", x, "\n")
  }
}
cat("LOOK DONE\n")
