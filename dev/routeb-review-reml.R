# Review of lane routeb: how far the user's tape reads from the centered
# tape (plus the constant log |det A| of beta's map under REML) at the
# point of the default fit and of the fit with autoscale = FALSE, under
# REML and ML. autoscale_starts() compares those two on the user's tape
# under REML where the default is a boundary-route fit.
# Usage: Rscript dev/routeb-review-reml.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
q <- function(expr) suppressMessages(suppressWarnings(expr))
bnd <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  data.frame(g = g, x = 2000 + 3 * z,
             y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
}
neg <- function(seed) {
  set.seed(seed)
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  data.frame(g = g, x = 1990 + 5 * z,
             y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n))
}
cv <- function(v) {
  ct <- ns$centered_tape(v)
  if (is.null(ct)) return(c(NA, NA))
  c(as.numeric(ct$obj$fn(ct$pc)),
    if (is.null(ct$A)) 0 else log(abs(det(ct$A))))
}
cases <- list(list("bnd", 1, bnd), list("bnd", 3, bnd), list("bnd", 4, bnd),
              list("bnd", 5, bnd), list("neg", 1, neg), list("neg", 2, neg),
              list("neg", 3, neg))
for (reml in c(TRUE, FALSE)) for (cs in cases) {
  d <- cs[[3]](cs[[2]])
  fo <- if (cs[[1]] == "bnd") y ~ 1 + (1 + x | g) else y ~ x + (1 + x | g)
  f <- q(frm(fo, data = d, REML = reml))
  r <- q(frm(fo, data = d, REML = reml,
             control = frmtmb_control(autoscale = FALSE)))
  route <- if (is.null(f$opt$prefit_point)) "none" else
    if (isTRUE(f$opt$prefit_point$boundary)) "BND" else "int"
  cf <- cv(f)
  cr <- cv(r)
  cat(sprintf(paste("REML %-5s %s seed %d route %-4s | default: user %.9f",
                    "centered %.9f ldA %.6f | raw: user %.9f centered %.9f",
                    "| raw-default on user tape %.3e, on centered %.3e\n"),
              reml, cs[[1]], cs[[2]], route, f$opt$objective, cf[1], cf[2],
              r$opt$objective, cr[1],
              r$opt$objective - f$opt$objective, cr[1] - cf[1]))
}
cat("END\n")
