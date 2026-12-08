# Lane routeb: the default's time on the fits the lane moves to the
# boundary route (bnd seeds 1, 3, 5 and the 7 out-of-sample fits), least
# of 3, and on the lane the time spent reading the other starts on the
# centered tape (autoscale_centered_value(), traced). Run both libraries
# at once and pair the rows (dev/routeb-bndcostsum.R).
# Usage: Rscript dev/routeb-bndcost.R <lib|r28> <out.tsv>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
acc <- new.env()
acc$t <- 0
if (a[1] == "lib") {
  trace("autoscale_centered_value", where = ns, print = FALSE,
        tracer = quote(t_in <- proc.time()[["elapsed"]]),
        exit = quote(acc$t <- acc$t + proc.time()[["elapsed"]] - t_in))
}
cases <- list(list("bnd", "bnd", c(1, 3, 5)),
              list("oos", "nested_year", c(1, 10)),
              list("oos", "grby_year", c(3, 5)),
              list("oos", "subset_year", 5),
              list("oos", "grby3", c(4, 6)))
rows <- list()
for (cs in cases) {
  ds <- case_set(cs[[1]])[[cs[[2]]]]
  for (seed in cs[[3]]) {
    d <- ds$data(seed)
    el <- numeric(3)
    tc <- numeric(3)
    for (r in 1:3) {
      acc$t <- 0
      t0 <- proc.time()[["elapsed"]]
      f <- suppressWarnings(suppressMessages(
        frm(ds$form, data = d, family = ds$family)))
      el[r] <- proc.time()[["elapsed"]] - t0
      tc[r] <- acc$t
    }
    rows[[length(rows) + 1L]] <- data.frame(
      case = paste(cs[[2]], seed), t = min(el), t_centered = tc[which.min(el)],
      boundary = isTRUE(f$opt$prefit_point$boundary))
  }
}
x <- do.call(rbind, rows)
utils::write.table(x, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(x)
cat("END\n")
