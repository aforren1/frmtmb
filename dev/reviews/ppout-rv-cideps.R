# Reviewer short check: which packages frmtmb.sample's CI job installs
# (.github/workflows/check-frmtmb-sample.yaml): setup-r-dependencies on
# the ROOT DESCRIPTION (all direct dependency types, hard ones
# recursively) plus rcmdcheck and brms, then the extension's own Imports
# and Suggests with their hard dependencies. Read against the installed
# package database.
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
direct <- function(f) {
  d <- read.dcf(f)
  p <- unlist(strsplit(paste(d[, intersect(c("Depends", "Imports", "LinkingTo", "Suggests"),
                                         colnames(d))], collapse = ","), ","))
  p <- trimws(sub("[(].*", "", p)); setdiff(p[nzchar(p)], "R")
}
db <- installed.packages()
roots <- unique(c(direct(file.path(wt, "DESCRIPTION")), "rcmdcheck", "brms",
                  direct(file.path(wt, "extensions/frmtmb.sample/DESCRIPTION"))))
hard <- unique(unlist(tools::package_dependencies(intersect(roots, rownames(db)), db = db,
                                                   which = c("Depends", "Imports", "LinkingTo"),
                                                   recursive = TRUE)))
inst <- unique(c(roots, hard))
for (p in c("extraDistr", "betareg")) {
  cat(sprintf("%s: in core DESCRIPTION %s; in frmtmb.sample DESCRIPTION %s; installed by the CI job %s\n",
              p, p %in% direct(file.path(wt, "DESCRIPTION")),
              p %in% direct(file.path(wt, "extensions/frmtmb.sample/DESCRIPTION")),
              p %in% inst))
}
