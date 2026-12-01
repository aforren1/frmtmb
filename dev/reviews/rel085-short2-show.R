# Short check 2: print the deparsed lines the mutant script edits.
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
for (nm in c("re_cov_ctx", "joint_lossy_warn")) {
  src <- deparse(get(nm, envir = ns), control = "useSource")
  print(grep("centered|readers <-", src, value = TRUE))
}
