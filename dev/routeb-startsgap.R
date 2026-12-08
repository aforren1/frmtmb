# Lane routeb: on every fit the default reports at a pre-fit's boundary
# stop, each other start's own objective (the user's tape) against its
# point's value on the centered tape, as autoscale_starts() now reads it,
# and against the default's own value: whether a start's tape noise could
# have passed grad_tol. Cases: dev/routeb-designs.R "bnd" seeds 1 to 5 and
# the "oos" fits that take the boundary route.
# Usage: Rscript dev/routeb-startsgap.R
.libPaths(c("C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
got <- new.env()
trace("autoscale_centered_value", where = ns, print = FALSE,
      exit = quote(got$rows <- c(got$rows, sprintf(
        "start: own objective %.9f centered %.9f (own - centered %.2e)",
        fit$opt$objective, returnValue(), fit$opt$objective - returnValue()))))
cases <- c(list(list("bnd", "bnd", 1:5)),
           list(list("oos", "nested_year", c(1, 10)),
                list("oos", "grby_year", c(3, 5)),
                list("oos", "subset_year", 5),
                list("oos", "grby3", c(4, 6))))
for (cs in cases) {
  ds <- case_set(cs[[1]])[[cs[[2]]]]
  for (seed in cs[[3]]) {
    got$rows <- character(0)
    f <- suppressWarnings(suppressMessages(
      frm(ds$form, data = ds$data(seed), family = ds$family)))
    cat(sprintf("%s %d | boundary %s | default objective %.9f\n", cs[[2]], seed,
                isTRUE(f$opt$prefit_point$boundary), f$opt$objective))
    if (length(got$rows)) cat(paste0("   ", got$rows, "\n"), sep = "")
  }
}
cat("END\n")
