.libPaths(c("C:/Users/adf44/AppData/Local/R/win-library/4.6"))
print(packageVersion("numDeriv"))
print(getS3method("jacobian", "default", envir = asNamespace("numDeriv")))
