# rel085 key-table copy (lane slopecenter) of dev/slopecenter-oos.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - after arm .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib); before arm: c(rellib-r23, user lib) (unchanged)
#   - source(): dev/slopecenter-designs.R -> dev/rel085-kt/slopecenter-slopecenter-designs.R
# ----- original script follows -----
# Lane slopecenter: the out-of-sample designs of
# dev/slopecenter-designs.R, four arms per design and seed in one
# process: ref (the affine twin, default control; NA where no exact twin
# exists), F (autoscale = FALSE), T (autoscale = TRUE), D (the default).
# One tsv row per case; short is read later against the best arm of both
# libraries (dev/slopecenter-oos-sum.R).
# Usage: Rscript dev/slopecenter-oos.R <before|after> <out.tsv> [designs] [seeds]
#   designs: comma-separated names, or "all"
a <- commandArgs(TRUE)
arm <- a[1]
out <- a[2]
which_d <- if (length(a) > 2) a[3] else "all"
seeds <- if (length(a) > 3) eval(parse(text = a[4])) else 1:10
stopifnot(arm %in% c("before", "after"))
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
              "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
source("dev/rel085-kt/slopecenter-slopecenter-designs.R")
nms <- if (identical(which_d, "all")) names(designs) else
  strsplit(which_d, ",")[[1]]
run1 <- function(expr) {
  nw <- 0L
  wt <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      nw <<- nw + 1L
      wt <<- c(wt, substr(conditionMessage(w), 1, 60))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) {
    return(list(ll = NA_real_, nw = nw, conv = NA_integer_, t = el,
                as = NA, wt = paste("ERROR",
                                    substr(conditionMessage(f), 1, 80))))
  }
  list(ll = as.numeric(logLik(f)), nw = nw,
       conv = as.integer(f$opt$convergence), t = el,
       as = isTRUE(f$autoscaled),
       wt = paste(gsub("[\t\n]", " ", wt), collapse = " || "))
}
hdr <- !file.exists(out)
for (nm in nms) for (seed in seeds) {
  ds <- designs[[nm]]
  d <- ds$data(seed)
  fam <- ds$family
  rr <- if (!is.null(ds$ref)) {
    run1(frm(ds$form, data = ds$ref(d), family = fam))
  } else {
    list(ll = NA_real_, nw = NA_integer_)
  }
  rF <- run1(frm(ds$form, data = d, family = fam,
                 control = frmtmb_control(autoscale = FALSE)))
  rT <- run1(frm(ds$form, data = d, family = fam,
                 control = frmtmb_control(autoscale = TRUE)))
  rD <- run1(frm(ds$form, data = d, family = fam))
  row <- data.frame(design = nm, seed = seed,
    ll_ref = rr$ll, ll_F = rF$ll, ll_T = rT$ll, ll_D = rD$ll,
    w_ref = rr$nw, w_F = rF$nw, w_T = rT$nw, w_D = rD$nw,
    c_F = rF$conv, c_T = rT$conv, c_D = rD$conv, as_D = rD$as,
    t_F = rF$t, t_T = rT$t, t_D = rD$t,
    wt_D = rD$wt, wt_T = rT$wt, wt_F = rF$wt)
  utils::write.table(row, out, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = hdr, append = !hdr)
  hdr <- FALSE
  cat(nm, seed, "done\n")
}
cat("DONE\n")
