# Review of lane quadanchor: is a silent code-0 ending stationary in the
# exact likelihood? At the reported alpha, maximize the exact marginal
# log-likelihood over the other four parameters from the reported point;
# a gain far above the rule's resolution says the ending is not a
# stationary point. Exact by quadanchor-review-exact.R's method B.
#   Rscript quadanchor-review-cond.R <rds> <k...>
a <- commandArgs(TRUE)
src <- readLines("quadanchor-review-exact.R")
# the helpers only (lsn, group_ll, exact), not the command-line part
eval(parse(text = src[seq_len(grep("^if \\(mode == \"fits\"\\)", src) - 1L)]
           [-(1:grep("^mode <- ", src))]))
x <- readRDS(a[1])
ks <- as.integer(a[-1])
for (r in x$res) {
  if (!(r$k %in% ks)) next
  d <- x$data
  d$y <- d$y * (1 + 2e-15 * r$k)
  p0 <- r$par
  ia <- length(p0) - 1L
  free <- setdiff(seq_along(p0), ia)
  f <- function(q) {
    p <- p0
    p[free] <- q
    -exact(p, d, "B")
  }
  e0 <- -f(p0[free])
  o <- stats::optim(p0[free], f, method = "Nelder-Mead",
                    control = list(reltol = 1e-13, maxit = 3000))
  cat(sprintf(paste0("COND %s k %d alpha %.6g reported %.8f exact %.8f ",
                     "conditional max %.8f gain %.2e code %d nwarn %d ",
                     "moved %s\n"),
              x$case, r$k, p0[[ia]], r$ll, e0, -o$value, -o$value - e0,
              r$code, length(r$warn),
              paste(format(o$par - p0[free], digits = 3), collapse = ",")))
}
cat("END\n")
