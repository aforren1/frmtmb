# Second re-review of lane slopecenter: the grid cost, re-measured with
# this one R process of mine running (other lanes' processes may run on
# the machine; they are listed in the log by the caller). Runs the
# lane's own grid scripts, dev/slopecenter-calib.R and -calib2.R, on the
# lane library, in turn, as dev/slopecenter-grids.sh does, writing only
# dev/reviews/slopecenter-rr2-cost-*.tsv, then prints the default's time
# over autoscale = FALSE where it engaged, beside the lane's fix2f and
# rb1 logs.
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
t00 <- proc.time()[["elapsed"]]
for (g in c("calib", "calib2")) for (fam in c("gau", "pois")) {
  out <- sprintf("dev/reviews/slopecenter-rr2-cost-%s-%s.tsv", g, fam)
  if (file.exists(out)) file.remove(out)
  args <- c(fam, "after", out)
  local({
    commandArgs <- function(trailingOnly = FALSE) args
    env <- new.env(parent = globalenv())
    assign("commandArgs", commandArgs, envir = env)
    t0 <- proc.time()[["elapsed"]]
    sys.source(sprintf("dev/slopecenter-%s.R", g), envir = env)
    cat(g, fam, "done in", round(proc.time()[["elapsed"]] - t0), "s\n")
  })
}
cat("all grids", round(proc.time()[["elapsed"]] - t00), "s\n")
q <- function(x) sprintf("median %.3g, 90th %.3g (n %d)", median(x),
                         unname(quantile(x, 0.9)), length(x))
rd <- function(f) read.delim(f, stringsAsFactors = FALSE)
summ <- function(files, label) {
  g <- do.call(rbind, lapply(files, function(f) rd(f)[, c("as_D", "t_D", "t_F")]))
  e <- as.logical(g$as_D) %in% TRUE
  cat(sprintf("%-24s %s\n", label, q(g$t_D[e] / g$t_F[e])))
  for (f in files) {
    x <- rd(f); e <- as.logical(x$as_D) %in% TRUE
    cat(sprintf("   %-40s %s\n", basename(f), q(x$t_D[e] / x$t_F[e])))
  }
}
gr <- c("calib-gau", "calib-pois", "calib2-gau", "calib2-pois")
summ(sprintf("dev/reviews/slopecenter-rr2-cost-%s.tsv", gr), "this run (fix2j build)")
summ(sprintf("dev/slopecenter-log/%s-fix2f.tsv", gr), "lane fix2f")
summ(sprintf("dev/slopecenter-log/%s-rb1.tsv", gr), "lane rb1")
summ(sprintf("dev/slopecenter-log/%s-fix3.tsv", gr), "lane fix3")
