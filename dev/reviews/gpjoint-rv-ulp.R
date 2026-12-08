# Reviewer of lane gpjoint: grid rows on roundings of the response
# (y * (1 + 2e-15 k), k 0..K), arms "off" (259949fc's three start
# functions injected, as dev/gpjoint-fgrid.R) and "lane", alternating, in
# one process. Counts per row where the lane ends lower than off.
#   Rscript gpjoint-rv-ulp.R <rows comma set:cl:cn:n:seed> <K>
args <- commandArgs(TRUE)
keys <- strsplit(args[1], ",")[[1]]
K <- as.integer(args[2])
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM ulp | frmtmb", format(packageVersion("frmtmb")), "at",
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
  f <- e[[nm]]; environment(f) <- ns; f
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
    }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w))
}
for (key in keys) {
  r <- strsplit(key, ":")[[1]]
  m <- gpj_row(r[1], r[2], r[3], as.integer(r[4]), as.integer(r[5]))
  y0 <- m$d$y
  dd <- numeric(0)
  for (k in 0:K) {
    m$d$y <- y0 * (1 + 2e-15 * k)
    arms <- if (k %% 2) c("off", "lane") else c("lane", "off")
    res <- list()
    for (a in arms) {
      set_arm(a)
      res[[a]] <- fitq(m$fo, data = m$d, family = m$fam)
      set_arm("lane")
    }
    ll <- vapply(c("off", "lane"), function(a) {
      f <- res[[a]]$fit
      if (inherits(f, "error")) NA_real_ else as.numeric(logLik(f))
    }, 0)
    cc <- vapply(c("off", "lane"), function(a) {
      f <- res[[a]]$fit
      if (inherits(f, "error")) "E" else
        sprintf("c%d[%s]", f$opt$convergence, paste(res[[a]]$warn, collapse = ","))
    }, "")
    dd <- c(dd, ll[2] - ll[1])
    cat(sprintf("ULP %s k %d | off %.6f %s | lane %.6f %s | d %.4f\n",
                gsub(":", " ", key), k, ll[1], cc[1], ll[2], cc[2],
                ll[2] - ll[1]))
    flush.console()
  }
  cat(sprintf("ULPSUM %s | lane higher %d lower %d (min %.4f) of %d\n",
              gsub(":", " ", key), sum(dd > 1e-3, na.rm = TRUE),
              sum(dd < -1e-3, na.rm = TRUE), min(dd, na.rm = TRUE),
              length(dd)))
}
cat("ULP DONE\n")
