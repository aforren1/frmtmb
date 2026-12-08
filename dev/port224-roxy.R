# Roxygenise the lane's core tree against the lane's library stack, and
# report every man/ file it moved (by md5 before and after).
.libPaths(c("C:/Users/adf44/source/r/wt-port224-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
root <- "C:/Users/adf44/source/r/frmtmb-wt-port224"
pkgs <- c(root, file.path(root, "extensions",
                          commandArgs(trailingOnly = TRUE)))
for (p in pkgs) {
  man <- list.files(file.path(p, "man"), full.names = TRUE)
  before <- tools::md5sum(c(man, file.path(p, "NAMESPACE")))
  suppressMessages(roxygen2::roxygenise(p))
  man2 <- list.files(file.path(p, "man"), full.names = TRUE)
  after <- tools::md5sum(c(man2, file.path(p, "NAMESPACE")))
  moved <- union(setdiff(names(after), names(before)),
                 names(before)[!names(before) %in% names(after) |
                                 before != after[names(before)]])
  cat(p, ": moved", length(moved), "\n")
  if (length(moved)) cat(" ", moved, sep = "\n  ")
}
