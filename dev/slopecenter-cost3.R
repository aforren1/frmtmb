# Lane slopecenter, fix round 3, F8: the grids' cost by build: the
# default's time over autoscale = FALSE where it engaged (medians and
# 90th percentiles), and the default's and F's own times there.
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
rd <- function(f) utils::read.delim(file.path("dev/slopecenter-log", f),
                                    quote = "", stringsAsFactors = FALSE)
for (tag in c("fix3", "rb1", "fix2f", "r3")) {
  g <- c("calib-gau", "calib-pois", "calib2-gau", "calib2-pois")
  have <- file.exists(file.path("dev/slopecenter-log", paste0(g, "-", tag, ".tsv")))
  x <- do.call(rbind, lapply(g[have], function(s) {
    rd(paste0(s, "-", tag, ".tsv"))[, c("as_D", "t_D", "t_F")]
  }))
  e <- as.logical(x$as_D) %in% TRUE
  r <- x$t_D[e] / pmax(x$t_F[e], 0.01)
  cat(sprintf("%-6s grids %s | D/F median %.2f, 90th %.2f | t_D median %.3f s, t_F median %.3f s (n %d)\n",
              tag, paste(sub("calib", "c", g[have]), collapse = ","),
              median(r), quantile(r, 0.9), median(x$t_D[e]), median(x$t_F[e]),
              sum(e)))
}
