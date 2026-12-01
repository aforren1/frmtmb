# Lane parity3, fix round 1 (review R1): ranef() and coef() before and
# after the change of route for Est.Error (dense joint covariance ->
# sdreport()'s variances of the modes plus sparse solves). Arm "old" runs
# on the build installed before the fix and saves the arrays; arm "new"
# runs on the fixed build and reports, per model and method, the largest
# |new / old - 1| of Est.Error and whether the Estimate is identical.
#   PARITY3_FIXARM=old Rscript dev/parity3-fix-values.R > dev/parity3-out/fix-values-old.txt
#   PARITY3_FIXARM=new Rscript dev/parity3-fix-values.R > dev/parity3-out/fix-values-new.txt
arm <- Sys.getenv("PARITY3_FIXARM", "new")
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb from", dirname(system.file(package = "frmtmb")),
    "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-data.R"))
dd <- parity3_data()
dd$t <- rep(1:10, 20)
data("sleepstudy", package = "lme4", envir = environment())
set.seed(3)
dr <- data.frame(g = factor(rep(1:30, each = 8)), x1 = rnorm(240),
                 x2 = rnorm(240), x3 = rnorm(240))
f <- rnorm(30)
dr$y <- 1 + f[dr$g] * (0.8 * dr$x1 - 0.5 * dr$x2 + 0.3 * dr$x3) +
  rnorm(240)
set.seed(5)
dp <- data.frame(x = sort(runif(40, 0, 4)))
dp$y <- sin(dp$x) + rnorm(40, 0, 0.3)
dp$g <- factor(rep(1:8, 5))
dp$y <- dp$y + rnorm(8, 0, 0.5)[dp$g]
dd$f <- factor(ifelse(as.integer(dd$g) %% 2 == 0, "even", "odd"))
dd$cnt <- rpois(nrow(dd), exp(0.3 + 0.2 * dd$x))
models <- list(
  sleep = list(f = bf(Reaction ~ Days + (Days | Subject)),
               fam = gaussian(), data = sleepstudy),
  sleep_reml = list(f = bf(Reaction ~ Days + (Days | Subject)),
                    fam = gaussian(), data = sleepstudy, REML = TRUE),
  dist = list(f = bf(y ~ x + (1 | g), sigma ~ z + (1 | g)),
              fam = gaussian(), data = dd),
  ord = list(f = bf(ord ~ x + (1 | g)), fam = cumulative(), data = dd),
  inter = list(f = bf(y ~ x + (1 | g:h)), fam = gaussian(), data = dd),
  grby = list(f = bf(y ~ x + (1 + x | gr(g, by = f))), fam = gaussian(),
              data = dd),
  rr = list(f = bf(y ~ x1 + rr(x1 + x2 + x3 | g, d = 1)),
            fam = gaussian(), data = dr),
  gp = list(f = bf(y ~ gp(x) + (1 | g)), fam = gaussian(), data = dp),
  latres = list(f = bf(cnt ~ x + (1 | h) + ar(t, g)), fam = poisson(),
                data = dd)
)
res <- list()
for (nm in names(models)) {
  m <- models[[nm]]
  args <- list(m$f, family = m$fam, data = m$data)
  if (isTRUE(m$REML)) args$REML <- TRUE
  fit <- suppressWarnings(suppressMessages(do.call(frm, args)))
  w <- character()
  grab <- function(expr) {
    withCallingHandlers(expr, warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
  }
  re <- grab(lapply(unclass(ranef(fit)), unclass))
  cf <- grab(lapply(coef(fit), unclass))
  res[[nm]] <- list(ranef = re, coef = cf)
  cat(sprintf("%-10s fitted; %d warnings from ranef()/coef()%s\n", nm,
              length(w), if (length(w)) paste0(": ", substr(w[1], 1, 90))
              else ""))
}
out <- file.path(here, "parity3-out", paste0("fix-values-", arm, ".rds"))
saveRDS(res, out)
if (arm == "new") {
  old <- readRDS(file.path(here, "parity3-out", "fix-values-old.rds"))
  cat("\nmodel      method  identical Estimate  max |new/old - 1| Est.Error",
      " (NA cells: old new)\n", sep = "")
  for (nm in names(res)) {
    for (what in c("ranef", "coef")) {
      a <- res[[nm]][[what]]
      b <- old[[nm]][[what]]
      est <- all(mapply(function(x, y) {
        identical(unname(x[, "Estimate", ]), unname(y[, "Estimate", ]))
      }, a, b))
      ee <- unlist(lapply(a, function(x) x[, "Est.Error", ]))
      eo <- unlist(lapply(b, function(x) x[, "Est.Error", ]))
      ok <- is.finite(ee) & is.finite(eo) & eo > 0
      rel <- if (any(ok)) max(abs(ee[ok] / eo[ok] - 1)) else NA
      cat(sprintf("%-10s %-6s  %-18s  %-9.3g  (%d %d)\n", nm, what, est,
                  rel, sum(!is.finite(eo)), sum(!is.finite(ee))))
    }
  }
}
