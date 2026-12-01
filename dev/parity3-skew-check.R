# Lane parity3, item 7075: the grid quadrature (dev/parity3-skew-grid.R)
# against the importance sampler and the Laplace value at frmtmb's fit,
# at a step h halved twice, so the quadrature's own error is read off.
#   Rscript dev/parity3-skew-check.R > dev/parity3-out/skew-check.txt 2>&1
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
src <- readLines(file.path(here, "parity3-skew-exact.R"))
cut <- grep("^dr_opt <- draws", src)
eval(parse(text = src[1:(cut - 1)]))
source(file.path(here, "parity3-skew-grid.R"))
pts <- list(frmtmb_fit = th_f,
            alpha_2 = replace(th_f, 4, 2))
for (nm in names(pts)) {
  th <- pts[[nm]]
  cat("\n## point", nm, "\n")
  cat(sprintf("Laplace %.6f\n", laplace_ll(th)))
  for (N in c(4000, 100000)) {
    e <- exact_ll(th, draws(N, 2))
    cat(sprintf("IS, N = %d: %.6f (MC se %.3g)\n", N, e[["ll"]], e[["se"]]))
  }
  for (h in c(0.02, 0.01, 0.005)) {
    t0 <- proc.time()[[3]]
    v <- grid_ll(th, h = h)
    cat(sprintf("grid, h = %.3f: %.8f (%.0f s)\n", h, v,
                proc.time()[[3]] - t0))
  }
}
