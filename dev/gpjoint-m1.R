# Lane gpjoint, review M1: why an approximate gp() in the gaussian marginal
# ends some fits below 0.87.1's (rows of dev/reviews/gpjoint-rv-hs.R).
# Arms on the lane build, one process:
#   lane     the build
#   noridge  gp_hsgp_ridge_back() the identity
#   off      259949fc's gp_marginal_cov() (the marginal fails beside an
#            approximate block, as on 0.87.1), joint functions as built
# Per arm: logLik, code, warnings, the start's theta (obj$par at the
# descent's start via gp_start_scan()), the end's theta.
#   Rscript dev/gpjoint-m1.R <cl:cn:n:seed,...>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM m1 | frmtmb at", find.package("frmtmb"), "\n")
src <- readLines("dev/reviews/gpjoint-rv-hs.R")
i0 <- grep("^curves <- list", src)
i1 <- grep("^fitq <- function", src) - 1L
eval(parse(text = src[i0:i1]))
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real <- mget(c("gp_hsgp_ridge_back", "gp_marginal_cov", "gp_start_scan"),
             envir = ns)
e <- new.env()
sys.source("dev/gpjoint-out/gp-start-base.R", envir = e, keep.source = FALSE)
off_cov <- e$gp_marginal_cov
environment(off_cov) <- ns
starts <- list()
spy <- function(...) {
  o <- real$gp_start_scan(...)
  starts[[length(starts) + 1L]] <<- list(par = o$par,
                                         alt = o$env$.frmtmb_gp_alt)
  o
}
environment(spy) <- globalenv()
for (key in strsplit(args[1], ",")[[1]]) {
  r <- strsplit(key, ":")[[1]]
  m <- mk(r[1], r[2], as.integer(r[3]), as.integer(r[4]))
  for (a in c("lane", "noridge", "off")) {
    if (a == "noridge") put("gp_hsgp_ridge_back", function(frame, theta) theta)
    if (a == "off") put("gp_marginal_cov", off_cov)
    put("gp_start_scan", spy)
    starts <- list()
    w <- character(0)
    fit <- withCallingHandlers(frm(m$fo, data = m$d, family = m$fam),
      warning = function(c) {
        w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
      }, message = function(c) invokeRestart("muffleMessage"))
    for (nm in names(real)) put(nm, real[[nm]])
    st <- starts[[1L]]
    cat(sprintf("M1 %s %s | ll %.6f c%d [%s] | theta %s\n", gsub(":", " ", key),
                a, as.numeric(logLik(fit)), fit$opt$convergence,
                paste(unique(w), collapse = ","),
                paste(sprintf("%.3f", fit$estimates$theta), collapse = " ")))
    pl <- fit$obj$env$parList(st$par)
    cat(sprintf("   start theta %s | value %.6f | alts %d\n",
                paste(sprintf("%.3f", pl$theta), collapse = " "),
                -fit$obj$fn(st$par), length(st$alt)))
    for (p in st$alt) {
      cat(sprintf("   alt theta %s | value %.6f\n",
                  paste(sprintf("%.3f", fit$obj$env$parList(p)$theta),
                        collapse = " "), -fit$obj$fn(p)))
    }
  }
}
cat("M1 DONE\n")
