# Review of lane gpby: on rows of gpby-rv-grid.R the lane build leaves short,
# would descending from more cells of the joint sweep reach the maximum?
# Variant of dev/gpby-r87-jointk.R (best cell of each of the top m
# length-scale steps); m = 1 is the build's rule. Also prints the start's
# marginal value and the reference fit's theta.
#   Rscript dev/reviews/gpby-rv-jointk.R <rows class:curve:n:seed,...> <m,...>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb at", find.package("frmtmb"), "\n")
# the grid's data builders, without running its loop
ex <- parse("dev/reviews/gpby-rv-grid.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("curves", "mk")) eval(e, globalenv())
}
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real <- ns$gp_marginal_joint
lsrc <- readLines("dev/gpby-r87-jointk.R")
# the lane's variant() definition, verbatim
a <- grep("^variant <- function", lsrc)
b <- grep("^curves <- list", lsrc) - 1L
eval(parse(text = lsrc[a:b]), globalenv())
rows <- strsplit(strsplit(args[1], ",")[[1]], ":")
ms <- as.integer(strsplit(args[2], ",")[[1]])
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
for (r in rows) {
  cl <- r[1]; cn <- r[2]; n <- as.integer(r[3]); seed <- as.integer(r[4])
  set.seed(91000 + seed * 37 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  m <- mk(cl, x, curves[[cn]], n)
  out <- character(0)
  for (mm in ms) {
    put("gp_marginal_joint", variant(mm))
    t0 <- proc.time()[[3]]
    f <- q(m$fo, data = m$d, family = m$fam)
    el <- proc.time()[[3]] - t0
    put("gp_marginal_joint", real)
    out <- c(out, sprintf("m %d %.6f conv %d %.2fs", mm,
                          as.numeric(logLik(f)), f$opt$convergence, el))
  }
  cat("JOINTK", cl, cn, n, seed, "|", paste(out, collapse = " | "), "\n")
  f0 <- q(m$fo, data = m$d, family = m$fam)
  best <- NULL
  for (rho0 in c(0.1, 0.3, 1, 3, 8)) {
    th <- f0$estimates$theta
    for (bk in f0$frame$re_blocks) {
      if (bk$covstruct %in% c("gp", "hsgp")) {
        th[bk$theta_idx[1]] <- 0
        th[bk$theta_idx[-1]] <- log(rho0)
      }
    }
    f2 <- tryCatch(q(m$fo, data = m$d, family = m$fam,
                     start = list(theta = th)), error = function(e) NULL)
    if (!is.null(f2) && (is.null(best) || logLik(f2) > logLik(best))) best <- f2
  }
  cat("  build theta", sprintf("%.4f", f0$estimates$theta), "\n")
  cat("  ref   theta", sprintf("%.4f", best$estimates$theta),
      sprintf("| ref ll %.6f", as.numeric(logLik(best))), "\n")
  mx <- ns$gp_marginal_max(f0$frame)
  if (!is.null(mx)) {
    cat(sprintf("  start marginal value %.6f theta %s\n", mx$value,
                paste(sprintf("%.4f", mx$theta), collapse = " ")))
  } else cat("  start marginal NULL\n")
  flush.console()
}
cat("JOINTK DONE\n")
