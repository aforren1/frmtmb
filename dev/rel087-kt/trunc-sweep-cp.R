# trunc's #1956 sweep (dev/reviews/trunc-rv-sweep.R) for com_poisson
# alone on the merged build, whose brms com_poisson takes shape (brms
# 2.24.0's mode form), not nu: the queue's run errored on every case
# (dev/rel087-log/kt-compare.md, note 1). Lane arm only: the base arm's
# com_poisson is the mean form, another model.
#   TRUNC_ARM=lane Rscript dev/rel087-kt/trunc-sweep-cp.R
# Reviewer of lane trunc (2026-12-03): ordinary windows for every core
# family with a CDF, on one arm. Value on doubles, value of the tape at
# the point, taped gradient in the natural dpars, and the same rows in
# one vectorized call. Saves an RDS for trunc-rv-compare.R.
#   TRUNC_ARM=<lane|base> Rscript dev/reviews/trunc-rv-sweep.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
source(file.path(wt, "dev/rel087-kt/trunc-rv-cases-shape.R"))
fams <- fams["com_poisson"]
out_dir <- "C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/out/trunc"
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
rows <- list()
vecdiff <- list()
for (nm in names(fams)) {
  r <- fams[[nm]]
  fam <- tryCatch(fam_of(r$f()), error = function(e) {
    cat(nm, "FAMILY ERROR", conditionMessage(e), "\n")
    NULL
  })
  if (is.null(fam)) next
  disc <- isTRUE(r$disc)
  cs <- mk_cases(r$q, disc)
  p0 <- r$p
  dpl <- as.list(p0)
  one <- function(y, av, dd) {
    if (!is.null(r$trials)) av$trials <- r$trials
    frmtmb:::row_lpdf(fam, y, y, dd, av, NULL)
  }
  vals <- numeric(length(cs))
  for (i in seq_along(cs)) {
    k <- cs[[i]]
    v <- tryCatch(as.numeric(suppressWarnings(one(k[[2]], k[[3]], dpl))),
                  error = function(e) NA_real_)
    tv <- NA_real_
    g <- rep(NA_real_, length(p0))
    tryCatch({
      tp <- RTMB::MakeTape(function(th) {
        dd <- dpl
        for (j in seq_along(p0)) dd[[names(p0)[j]]] <- th[j]
        sum(one(k[[2]], k[[3]], dd))
      }, unname(p0))
      tv <- as.numeric(tp(unname(p0)))
      g <- as.numeric(tp$jacobian(unname(p0)))
    }, error = function(e) cat(nm, k[[1]], "TAPE ERROR",
                               conditionMessage(e), "\n"))
    vals[i] <- v
    rows[[length(rows) + 1L]] <- data.frame(
      fam = nm, case = k[[1]], val = v, tape = tv,
      grad = paste(sprintf("%.17g", g), collapse = ";"))
  }
  # every case in one call, absent edges as -Inf / Inf, no censoring as 0
  n <- length(cs)
  y <- vapply(cs, `[[`, 0, 2)
  getv <- function(k, nmv, dflt) {
    v <- k[[3]][[nmv]]
    if (is.null(v)) dflt else v
  }
  av <- list(cens = vapply(cs, getv, 0, "cens", 0),
             cens_y2 = vapply(cs, getv, 0, "cens_y2", r$q[5]),
             trunc_lb = vapply(cs, getv, 0, "trunc_lb", -Inf),
             trunc_ub = vapply(cs, getv, 0, "trunc_ub", Inf))
  vv <- tryCatch(as.numeric(suppressWarnings(one(y, av, dpl))),
                 error = function(e) {
                   cat(nm, "VECTOR ERROR", conditionMessage(e), "\n")
                   rep(NA_real_, n)
                 })
  d <- abs(vv - vals) / pmax(1, abs(vals))
  vecdiff[[nm]] <- d
  cat(sprintf("%-28s cases %d | nonfinite val %d | vector-vs-row max %.2e\n",
              nm, n, sum(!is.finite(vals)), max(d, na.rm = TRUE)))
}
res <- do.call(rbind, rows)
saveRDS(list(res = res, vec = vecdiff),
        file.path(out_dir, paste0("sweep-cp-", arm, ".rds")))
cat("DONE trunc-rv-sweep", arm, nrow(res), "rows\n")
