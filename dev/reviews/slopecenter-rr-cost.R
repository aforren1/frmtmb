# Re-review of lane slopecenter: recompute the cost table (default time
# over autoscale = FALSE where the default engaged) from the lane's own
# logs, fix-round build (fix3) against the route-(b) build (rb1).
lg <- "dev/slopecenter-log"
rd <- function(f) read.delim(file.path(lg, f), stringsAsFactors = FALSE)
q <- function(x) sprintf("median %.3g, 90th %.3g (n %d)", median(x),
                         unname(quantile(x, 0.9)), length(x))
for (tag in c("fix3", "rb1")) {
  o <- rd(paste0("oos-", tag, ".tsv"))
  e <- as.logical(o$as_D) %in% TRUE
  cat(sprintf("oos  %-4s engaged: %s\n", tag, q(o$t_D[e] / o$t_F[e])))
  g <- do.call(rbind, lapply(c("calib-gau", "calib-pois", "calib2-gau",
                               "calib2-pois"), function(n) {
    x <- rd(paste0(n, "-", tag, ".tsv"))
    x[, c("as_D", "t_D", "t_F")]
  }))
  e <- as.logical(g$as_D) %in% TRUE
  cat(sprintf("grid %-4s engaged: %s\n", tag, q(g$t_D[e] / g$t_F[e])))
}
