# Reviewer: compare epred-base.rds and epred-lane.rds.
b <- readRDS("dev/reviews/ordinal-rv-out/epred-base.rds")
l <- readRDS("dev/reviews/ordinal-rv-out/epred-lane.rds")
rel <- function(x, y) {
  if (is.character(x) || is.character(y)) return(NA)
  max(abs(x - y) / pmax(abs(x), 1e-300))
}
for (nm in names(b)) {
  bb <- b[[nm]]
  ll <- l[[nm]]
  cat(sprintf("%-18s ll %.2e par %.2e fitted %.2e osa %s\n", nm,
              rel(bb$ll, ll$ll), rel(bb$par, ll$par),
              rel(bb$fitted, ll$fitted),
              if (is.null(bb$osa)) "-" else
                format(rel(bb$osa, ll$osa), digits = 3)))
}
