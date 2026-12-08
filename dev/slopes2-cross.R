# Lane slopes2, item 5785: which cases of the calibration grids and of
# the out-of-sample designs the default engages on, and their largest
# random-slope ratio, without fitting (frm(dry_run = "frame") and
# autoscale_decide()). Run once per library; the two outputs are compared
# by dev/slopes2-crosscmp.R, so that only the cases whose decision or
# whose ratio's side of autoscale_slope_ratio moved are refitted.
# Usage: Rscript dev/slopes2-cross.R <lib|base> <out.tsv>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
rows <- list()
look <- function(key, form, data, family) {
  fr <- suppressMessages(frm(form, data = data, family = family,
                             dry_run = "frame"))
  pl <- ns$autoscale_plan(fr, base = FALSE)
  ratio <- max(c(-Inf, unlist(lapply(pl, function(p) {
    vapply(p$z, function(zz) zz$ratio %||% NA_real_, 0)
  }))), na.rm = TRUE)
  eng <- !is.null(ns$autoscale_decide(fr, frmtmb_control(), FALSE))
  rows[[length(rows) + 1L]] <<- data.frame(key = key, eng = eng,
                                           ratio = ratio)
}
# the grids of dev/slopecenter-calib.R and -calib2.R at c5198119, read
# from history (git show, read-only)
src1 <- system2("git", c("show", "c5198119:dev/slopecenter-calib.R"), stdout = TRUE)
src2 <- system2("git", c("show", "c5198119:dev/slopecenter-calib2.R"), stdout = TRUE)
grab <- function(src) {
  i <- grep("^cells <- list", src)
  j <- grep("^run1 <- function", src) - 1L
  src[i:j]
}
for (g in c("calib", "calib2")) {
  src <- if (g == "calib") src1 else src2
  for (fam in c("gau", "pois")) {
    env <- new.env()
    env$fam <- fam
    eval(parse(text = grab(src)), envir = env)
    fams <- if (fam == "gau") gaussian() else poisson()
    fl <- list(y ~ 1 + (1 + x | g), y ~ x + (1 + x | g))
    for (ci in seq_along(env$cells)) for (seed in if (g == "calib") 1:5 else 1:10) for (k in 1:2) {
      cell <- env$cells[[ci]]
      d <- env$mk(cell, seed)
      look(paste(g, fam, cell$design, cell$c0, cell$r, k, seed), fl[[k]], d,
           fams)
    }
  }
}
source("dev/slopes2-designs.R")
for (nm in names(designs)) for (seed in 1:10) {
  ds <- designs[[nm]]
  look(paste("oos", nm, seed), ds$form, ds$data(seed), ds$family)
}
out <- do.call(rbind, rows)
utils::write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("cases", nrow(out), "engaged", sum(out$eng), "\nEND\n")
