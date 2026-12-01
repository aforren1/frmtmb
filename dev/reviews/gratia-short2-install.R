# Install gratia 0.11.2 from the archive tarball into a new scratch library.
W <- "C:/Users/adf44/source/r/frmtmb-wt-gratia"
lib <- file.path(W, "dev/gratia-rev-lib")
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
install.packages(file.path(W, "dev/gratia-src/gratia_0.11.2.tar.gz"),
                 lib = lib, repos = NULL, type = "source")
cat("testthat expect_lt formals:", names(formals(testthat::expect_lt)), as.character(packageVersion("testthat")), "
"); cat("installed:", as.character(packageVersion("gratia", lib.loc = lib)), "\n")
