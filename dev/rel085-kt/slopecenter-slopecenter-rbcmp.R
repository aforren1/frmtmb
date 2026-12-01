# rel085 key-table copy (lane slopecenter) of dev/slopecenter-rbcmp.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - lg (the before and present-route TSVs, tags before/fix3/fix2f) is READ from the lane tree frmtmb-wt-slopecenter/dev/slopecenter-log (gitignored, lane-local); new lk = dev/rel085-log/kt/slopecenter-log holds the route-b tag's TSVs; rd() takes the directory (default lg); the two route-b reads use lk
# ----- original script follows -----
# Lane slopecenter, fix round 1, route (b): the default (D) arm against
# the present route (tag `fix3`) and 0.84.0 (`before`), on the
# out-of-sample designs and the calibration grids. Per set: fits at the
# maximum that warn (short = more than 1e-3 below the best arm of every
# library), short fits, and how far route (b) moves a fit below the
# present route's log-likelihood. Cost: D time over F time where D
# engaged.
# Usage: Rscript dev/slopecenter-rbcmp.R <route-b tag> [present tag]
#   present tag: default fix3; calib-gau-fix3.tsv was overwritten in fix
#   round 3, so a set without its file takes fix2f (fix round 2) instead
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
tag <- commandArgs(TRUE)[1]
ptag <- if (length(commandArgs(TRUE)) > 1) commandArgs(TRUE)[2] else "fix3"
pres <- function(g) {
  f <- paste0(g, "-", ptag, ".tsv")
  if (!file.exists(file.path(lg, f))) f <- paste0(g, "-fix2f.tsv")
  cat("present for", g, ":", f, "\n")
  rd(f)
}
lg <- "C:/Users/adf44/source/r/frmtmb-wt-slopecenter/dev/slopecenter-log"
lk <- "dev/rel085-log/kt/slopecenter-log"
rd <- function(f, dir = lg) utils::read.delim(file.path(dir, f), quote = "",
                                    comment.char = "",
                                    stringsAsFactors = FALSE)
one <- function(label, B, P, R) {
  best <- pmax(B$ll_ref, B$ll_F, B$ll_T, B$ll_D, P$ll_ref, P$ll_F, P$ll_T,
               P$ll_D, R$ll_ref, R$ll_F, R$ll_T, R$ll_D, na.rm = TRUE)
  st <- function(x) {
    sh <- is.na(x$ll_D) | best - x$ll_D > 1e-3
    c(short = sum(sh), silent = sum(sh & x$w_D == 0),
      warn_at_max = sum(!sh & x$w_D > 0))
  }
  d <- R$ll_D - P$ll_D
  eng <- R$as_D %in% TRUE
  cat(sprintf("%-12s n %4d | before %s | present %s | route b %s\n", label,
              nrow(B), paste(names(st(B)), st(B), sep = "=", collapse = " "),
              paste(names(st(P)), st(P), sep = "=", collapse = " "),
              paste(names(st(R)), st(R), sep = "=", collapse = " ")))
  cat(sprintf(paste0("             route b - present log-likelihood: min %.3g,",
                     " below by > 1e-6: %d, > 1e-4: %d, > 1e-3: %d ;",
                     " above by > 1e-6: %d\n"),
              min(d, na.rm = TRUE), sum(d < -1e-6, na.rm = TRUE),
              sum(d < -1e-4, na.rm = TRUE), sum(d < -1e-3, na.rm = TRUE),
              sum(d > 1e-6, na.rm = TRUE)))
  for (x in list(P, R)) {
    r <- x$t_D[eng] / pmax(x$t_F[eng], 0.01)
    cat(sprintf("             time D / F where engaged: median %.3g, 90th %.3g\n",
                stats::median(r), stats::quantile(r, 0.9)))
  }
  invisible(best)
}
B <- rd("oos-before.tsv"); P <- pres("oos"); R <- rd(paste0("oos-", tag, ".tsv"), lk)
best <- one("oos", B, P, R)
sh <- function(x) is.na(x$ll_D) | best - x$ll_D > 1e-3
cat("out of sample, D warned at the maximum, per design (present / route b):\n")
for (dn in unique(B$design)) {
  i <- B$design == dn
  a <- sum(!sh(P)[i] & P$w_D[i] > 0)
  b <- sum(!sh(R)[i] & R$w_D[i] > 0)
  if (a || b) cat(sprintf("  %-12s %d / %d of %d\n", dn, a, b, sum(i)))
}
cat("route b fits still warning at the maximum:\n")
i <- which(!sh(R) & R$w_D > 0)
print(data.frame(design = R$design[i], seed = R$seed[i],
                 wt = substr(R$wt_D[i], 1, 110)), row.names = FALSE)
for (g in c("calib-gau", "calib-pois", "calib2-gau", "calib2-pois")) {
  one(g, rd(paste0(g, "-before.tsv")), pres(g),
      rd(paste0(g, "-", tag, ".tsv"), lk))
}
