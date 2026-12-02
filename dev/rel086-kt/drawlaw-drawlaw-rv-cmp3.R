# Review of lane drawlaw, fix round 2: the unfired fits of drawlaw-rv-route.R,
# lane library (fix round 2) against the base build, bitwise.
a <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-log/kt/drawlaw-out/route-r25.rds")
b <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-log/kt/drawlaw-out/route-r24.rds")
for (nm in names(a)) {
  x <- a[[nm]]; y <- b[[nm]]
  rel <- function(u, v) max(abs(u - v) / pmax(abs(v), 1e-300))
  cat(sprintf("%-12s draws identical %s (max rel %.2e) | summary identical %s | stream after identical %s %s\n",
              nm, identical(x$a, y$a), rel(x$a, y$a), identical(x$s, y$s),
              identical(x$ra, y$ra), identical(x$rs, y$rs)))
}
cat("DONE\n")
