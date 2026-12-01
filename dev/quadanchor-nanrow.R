# Lane quadanchor, item 5285: one row's skew-normal log density on the
# tape, as a function of (mu, log sigma, alpha), at a node u far from the
# row (mu + u), alpha 3e7: where are value or gradient non-finite, and
# is the gradient non-finite where the value is -Inf (a node of weight 0
# then gives 0 * Inf = NaN)?
#   Rscript dev/quadanchor-nanrow.R <lib|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
fam <- frmtmb::skew_normal()
lp <- fam$lpdf
cat("lpdf:", deparse(body(lp))[2], "\n")
us <- c(-10^seq(-1, 300, by = 0.5), 10^seq(-1, 300, by = 0.5))
for (al in c(3e7, 1e4, 2)) {
  bad_v <- bad_g <- character()
  for (u in us) {
    tp <- MakeTape(function(p) {
      lp(0.3, list(mu = p[1] + u, sigma = exp(p[2]), alpha = p[3]), NULL)
    }, c(0, 0, al))
    v <- tp(c(0, 0, al))
    g <- tp$jacobian(c(0, 0, al))
    if (!is.finite(v)) bad_v <- c(bad_v, sprintf("%.1e(%s)", u, format(v)))
    if (!all(is.finite(g))) {
      bad_g <- c(bad_g, sprintf("%.1e[v=%s]", u, format(v, digits = 3)))
    }
  }
  cat(sprintf("alpha %.0e: value non-finite at %d nodes, first %s\n", al,
              length(bad_v), paste(head(bad_v, 4), collapse = " ")))
  cat(sprintf("           gradient non-finite at %d nodes: %s\n",
              length(bad_g), paste(head(bad_g, 8), collapse = " ")))
}
