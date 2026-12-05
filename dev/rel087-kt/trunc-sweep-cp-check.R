# Reads dev/rel087-kt/out/trunc/sweep-cp-lane.rds (trunc-sweep-cp.R):
# the taped value against the doubles value, finite gradients, and each
# row against a direct sum of brms 2.24.0's dcom_poisson() (mode form,
# mu 5, shape 1.3) over the counts 0 to 400, renormalized, by the row's
# own window (the case's av list), in frmtmb's bound convention:
# inclusive trunc_lb and trunc_ub, P(Y > y) for right censoring (1),
# P(Y <= y) for left (-1), P(y < Y <= y2) for an interval (2).
#   Rscript dev/rel087-kt/trunc-sweep-cp-check.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-rel087"
cat("brms", format(packageVersion("brms")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
s <- readRDS(file.path(wt, "dev/rel087-kt/out/trunc/sweep-cp-lane.rds"))$res
source(file.path(wt, "dev/rel087-kt/trunc-trunc-common.R"))
source(file.path(wt, "dev/rel087-kt/trunc-rv-cases-shape.R"))
cs <- mk_cases(fams[["com_poisson"]]$q, TRUE)
k <- 0:400
lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
lp <- brms:::dcom_poisson(k, mu = 5, shape = 1.3, log = TRUE)
lp <- lp - lse(lp)
mass <- function(lo, hi) {  # log P(lo <= Y <= hi)
  i <- k >= lo & k <= hi
  if (!any(i)) -Inf else lse(lp[i])
}
g <- function(a, nm, d) if (is.null(a[[nm]])) d else a[[nm]]
out <- data.frame()
for (cc in cs) {
  y <- cc[[2]]; a <- cc[[3]]
  lb <- g(a, "trunc_lb", -Inf); ub <- g(a, "trunc_ub", Inf)
  cen <- g(a, "cens", 0); y2 <- g(a, "cens_y2", NA)
  lo <- if (is.finite(lb)) lb else 0
  hi <- if (is.finite(ub)) ub else max(k)
  num <- switch(as.character(cen),
                "0" = if (y >= lo && y <= hi) lp[k == y] else -Inf,
                "1" = mass(max(y + 1, lo), hi),
                "-1" = mass(lo, min(y, hi)),
                "2" = mass(max(y + 1, lo), min(y2, hi)))
  ref <- num - mass(lo, hi)
  r <- s[s$case == cc[[1]], ]
  out <- rbind(out, data.frame(case = cc[[1]], val = r$val, tape = r$tape,
                               ref = ref,
                               gfin = all(is.finite(as.numeric(
                                 strsplit(r$grad, ";")[[1]])))))
}
out$tape_rel <- abs(out$tape - out$val) / pmax(1, abs(out$val))
out$ref_rel <- abs(out$val - out$ref) / pmax(1, abs(out$ref))
print(out, digits = 12, row.names = FALSE)
cat(sprintf("rows %d | tape vs doubles max %.2e | vs direct sum max %.2e | finite gradients %d of %d\n",
            nrow(out), max(out$tape_rel), max(out$ref_rel, na.rm = TRUE),
            sum(out$gfin), nrow(out)))
