# Lane compoisk: the base build's worst log Z errors per region, and
# the lane build's, from the accuracy table's rds files.
wt <- "C:/Users/adf44/source/r/frmtmb-wt-compoisk"
for (arm in c("before", "after")) {
  A <- readRDS(file.path(wt, sprintf("dev/compoisk-out/acc-%s.rds", arm)))
  reg <- ifelse(A$lap, "TMB Laplace", ifelse(A$wide, "beyond 1e4", "series"))
  cat("##", arm, "\n")
  for (r in unique(reg)) {
    a <- A[reg == r, ]
    o <- order(-a$logZ)[1:4]
    cat(r, ":", paste(sprintf("(%g, %g) logZ %.3e rel %.2e", a$mu[o], a$nu[o],
                              a$logZ[o], a$logZ_rel[o]), collapse = "; "), "\n")
  }
}
