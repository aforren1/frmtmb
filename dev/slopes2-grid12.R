# Lane slopes2, item 5785: the calibration-grid cases whose default
# decision the bulk ratio moved (dev/slopes2-crosscmp.R): calib2's unc
# cell at rho = 2 (r = 1 / sqrt(3)), seed 6, c0 in 1, 10, 1000, gaussian
# and poisson, both forms. Arms ref (the standardized twin), F, T, D, as
# dev/slopecenter-calib2.R of c5198119 runs them (read by git show).
# Usage: Rscript dev/slopes2-grid12.R <lib|base> <out.tsv>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
src <- system2("git", c("show", "c5198119:dev/slopecenter-calib2.R"), stdout = TRUE)
i <- grep("^mk <- function", src)
j <- grep("^run1 <- function", src) - 1L
run1 <- function(expr) {
  wt <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      wt <<- c(wt, substr(conditionMessage(w), 1, 50))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  el <- proc.time()[["elapsed"]] - t0
  if (inherits(f, "error")) return(list(ll = NA, nw = NA, t = el, as = NA))
  list(ll = as.numeric(logLik(f)), nw = length(wt), t = el,
       as = isTRUE(f$autoscaled))
}
rows <- list()
for (fam in c("gau", "pois")) {
  eval(parse(text = src[i:j]))
  fm <- if (fam == "gau") gaussian() else poisson()
  for (c0 in c(1, 10, 1000)) for (k in 1:2) {
    cell <- list(design = "unc", c0 = c0, r = 1 / sqrt(3))
    d <- mk(cell, 6)
    fo <- list(y ~ 1 + (1 + x | g), y ~ x + (1 + x | g))[[k]]
    dz <- d
    dz$x <- (d$x - mean(d$x)) / stats::sd(d$x)
    rr <- run1(frm(fo, data = dz, family = fm))
    rF <- run1(frm(fo, data = d, family = fm,
                   control = frmtmb_control(autoscale = FALSE)))
    rT <- run1(frm(fo, data = d, family = fm,
                   control = frmtmb_control(autoscale = TRUE)))
    rD <- run1(frm(fo, data = d, family = fm))
    rows[[length(rows) + 1L]] <- data.frame(fam = fam, c0 = c0, form = k,
      ll_ref = rr$ll, ll_F = rF$ll, ll_T = rT$ll, ll_D = rD$ll,
      w_ref = rr$nw, w_F = rF$nw, w_T = rT$nw, w_D = rD$nw, as_D = rD$as,
      t_F = rF$t, t_D = rD$t)
  }
}
out <- do.call(rbind, rows)
utils::write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(out)
cat("END\n")
