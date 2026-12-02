# Reviewer of lane smallsilent: where the lane's GEV log survivor at
# xi = -1e-4 differs from base on [590, 710], in w = h, and by how many
# ulps. Reads the two rds files of smallsilent-rv-ls600.R.
#   Rscript smallsilent-rv-ls600b.R
D <- "C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews"
a <- readRDS(file.path(D, "smallsilent-rv-ls600-lane.rds"))
b <- readRDS(file.path(D, "smallsilent-rv-ls600-base.rds"))
xs <- seq(590, 710, by = 1)
xi <- -1e-4
h <- log1p(xi * xs) / xi
d <- which(a[["gev-1e-04"]] != b[["gev-1e-04"]])
ulp <- abs(a[["gev-1e-04"]][d] - b[["gev-1e-04"]][d]) /
  (.Machine$double.eps * abs(b[["gev-1e-04"]][d]))
cat(sprintf("DIFF %d points; h from %.3f to %.3f; max diff %.2f eps relative\n",
            length(d), min(h[d]), max(h[d]), max(ulp)))
cat(sprintf("SAME h range of identical points: max h %.3f\n",
            max(h[-d][h[-d] < min(h[d])])))
cat("done\n")
