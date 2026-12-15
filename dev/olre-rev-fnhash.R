# Reviewer: a hash of every function of frmtmb's namespace in one library,
# to tell whether the lane's library holds the reviewed tree.
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[1], "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
ns <- asNamespace("frmtmb")
cat("frmtmb at", dirname(find.package("frmtmb")), "\n")
nm <- sort(ls(ns, all.names = TRUE))
txt <- vapply(nm, function(n) {
  f <- get(n, envir = ns)
  if (is.function(f)) paste(deparse(f, control = "useSource"), collapse = "\n") else ""
}, "")
tf <- tempfile()
writeLines(paste(nm, txt), tf)
cat("functions", sum(nzchar(txt)), "md5", unname(tools::md5sum(tf)), "\n")
for (n in c("olre_confounded", "nlev1_body_partner", "check_re_structure",
            "se_explained_pars")) {
  cat(n, if (exists(n, ns)) unname(tools::md5sum({
    t2 <- tempfile(); writeLines(txt[[n]], t2); t2 })) else "absent", "\n")
}
