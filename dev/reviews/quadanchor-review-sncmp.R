# Review of lane quadanchor: compare quadanchor-review-snfits.R's saved
# fits, base against base (process noise) and lane against base.
#   Rscript quadanchor-review-sncmp.R <base1.rds> <lib.rds> <base2.rds>
a <- commandArgs(TRUE)
b1 <- readRDS(a[1]); l <- readRDS(a[2]); b2 <- readRDS(a[3])
rel <- function(x, y) {
  if (is.null(x) || is.null(y) || length(x) != length(y)) return(NA_real_)
  m <- max(abs(x - y) / pmax(abs(y), 1e-300), na.rm = TRUE)
  if (is.finite(m)) m else NA_real_
}
for (nm in names(b1)) {
  cat(sprintf(paste0("%-10s base~base ll %s par %s se %s | lane~base ll %s",
                     " (%.2e) par %.2e se %.2e loglik-rows %.2e\n"),
              nm, identical(b1[[nm]]$ll, b2[[nm]]$ll),
              identical(b1[[nm]]$par, b2[[nm]]$par),
              identical(b1[[nm]]$se, b2[[nm]]$se),
              identical(l[[nm]]$ll, b1[[nm]]$ll),
              abs(l[[nm]]$ll - b1[[nm]]$ll),
              rel(l[[nm]]$par, b1[[nm]]$par), rel(l[[nm]]$se, b1[[nm]]$se),
              rel(as.vector(l[[nm]]$lp), as.vector(b1[[nm]]$lp))))
}
