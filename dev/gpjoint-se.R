# Lane gpjoint: the standard errors of a gaussian fit with an exact and an
# approximate gp(), which the marginal now holds (gp_marginal_cov()), so the
# outer Hessian can read the marginal's gradient (gp_marginal_outer_gr()).
# Per row, arms off (259949fc's start functions, as dev/gpjoint-fgrid.R)
# and lane, in one process; where both reach one optimum (logLik within
# 1e-8 relative), the largest relative difference of the standard errors
# of every outer parameter, and whether the lane fit took the marginal's
# gradient.
#   Rscript dev/gpjoint-se.R <rows file>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM se | frmtmb", format(packageVersion("frmtmb")), "at",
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
set_arm <- function(a) {
  fs <- if (a == "off") off_f else lane_f
  for (nm in nms) put(nm, fs[[nm]])
}
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w))
}
for (key in readLines(args[1])) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  set_arm("off")
  a <- fitq(m$fo, data = m$d, family = m$fam)
  sa <- tryCatch(sqrt(diag(ns$sdr_of(a$fit)$cov.fixed)),
                 error = function(e) conditionMessage(e))
  set_arm("lane")
  b <- fitq(m$fo, data = m$d, family = m$fam)
  sb <- tryCatch(sqrt(diag(ns$sdr_of(b$fit)$cov.fixed)),
                 error = function(e) conditionMessage(e))
  if (inherits(a$fit, "error") || inherits(b$fit, "error")) {
    cat("FITERR", gsub(":", " ", key), "| off:",
        if (inherits(a$fit, "error")) conditionMessage(a$fit), "| lane:",
        if (inherits(b$fit, "error")) conditionMessage(b$fit), "
")
    next
  }
  la <- as.numeric(logLik(a$fit))
  lb <- as.numeric(logLik(b$fit))
  mg <- !is.null(ns$gp_marginal_outer_gr(b$fit, b$fit$opt$par))
  same <- abs(la - lb) <= 1e-8 * abs(la)
  if (is.character(sa) || is.character(sb)) {
    cat("SEERR", gsub(":", " ", key), "| off:", if (is.character(sa)) sa,
        "| lane:", if (is.character(sb)) sb, "
")
    next
  }
  rd <- if (same && length(sa) == length(sb)) max(abs(sb / sa - 1)) else NA
  cat(sprintf(paste("SE %s | off %.8f [%s] lane %.8f [%s] | same %d |",
                    "marginal gradient %d | max rel se diff %.3e\n"),
              gsub(":", " ", key), la, paste(a$warn, collapse = ","), lb,
              paste(b$warn, collapse = ","), same, mg, rd))
  flush.console()
}
cat("SE DONE\n")
