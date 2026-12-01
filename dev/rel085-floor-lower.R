# Lower the frmtmb floor of an installed extension's Meta/package.rds to
# 0.61.0, for dev/rel085-floor.sh (the DESCRIPTION is edited by sed).
#   Rscript dev/rel085-floor-lower.R <installed package dir>
d <- commandArgs(trailingOnly = TRUE)[1]
f <- file.path(d, "Meta", "package.rds")
m <- readRDS(f)
for (k in c("Depends", "Imports")) {
  m[[k]] <- lapply(m[[k]], function(x) {
    if (identical(x$name, "frmtmb") && !is.null(x$version)) {
      x$version <- package_version("0.61.0")
    }
    x
  })
}
saveRDS(m, f)
cat("  floor in Meta/package.rds:",
    paste(vapply(c(m$Depends, m$Imports), function(x)
      paste(x$name, format(x$version)), ""), collapse = ", "), "\n")
