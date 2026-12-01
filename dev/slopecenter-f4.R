# Lane slopecenter, fix round 1, review finding F4: the review's nested
# design (dev/reviews/slopecenter-review-oos.R), seed 506, under
# autoscale = FALSE. 0.84.0 warned (theta flat), the first lane build
# was silent, 0.389 short. Prints the fit, its warnings, the SE check's
# lost reasons, the centered blocks and edge verdicts, with the lane's
# Hessian route on and, in the same session, off (outer_re_basis() ->
# NULL), to tell whether the lane's change is the cause.
# Usage: Rscript dev/slopecenter-f4.R <before|after>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
ex <- parse("dev/reviews/slopecenter-review-oos.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% c("mk", "forms", "std")) eval(e)
}
d <- mk("nested", 506)
run <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(f = f, w = w)
}
ref <- as.numeric(logLik(frm(forms$nested, data = std(d, "nested"))))
show <- function(lab) {
  r <- run(frm(forms$nested, data = d,
               control = frmtmb_control(autoscale = FALSE)))
  f <- r$f
  p <- f$opt$par
  cat(sprintf("%s: ll - twin %.4g conv %s (%s)\n", lab,
              as.numeric(logLik(f)) - ref, f$opt$convergence,
              f$opt$message))
  print(signif(p, 6))
  for (w in r$w) cat("  WARN:", substr(gsub("\n", " ", w), 1, 200), "\n")
  cat("  lost:", paste(names(ns$sdr_of(f)$se_lost), ns$sdr_of(f)$se_lost,
                      collapse = "; "), "\n")
  if (exists("outer_re_basis", ns)) {
    U <- ns$outer_re_basis(f)
    cat("  centered blocks:", length(attr(U, "blocks")),
        " inner cor positions:",
        paste(ns$se_cor_inner_centered(f, f$estimates$theta),
              collapse = " "), "\n")
  }
  cat("  edge cor:", which(ns$se_edge_cor(f, length(p))), "\n")
}
show(arm)
if (arm == "after") {
  old <- get("outer_re_basis", ns)
  unlockBinding("outer_re_basis", ns)
  assign("outer_re_basis", function(...) NULL, envir = ns)
  show("after, outer_re_basis off")
  assign("outer_re_basis", old, envir = ns)
  lockBinding("outer_re_basis", ns)
}
