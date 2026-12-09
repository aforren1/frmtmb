# Reviewer (dcert review): every top-level function of core R/ whose body
# names an SE quantity, then 10 drawn at random (seed 20261209) and each
# looked up in the lane's dcert-se-functions.tsv.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
kw <- paste0("se_lost|cov\\.fixed|pdHess|sdreport|cov_from_hessian|",
             "fit_outer_hessian|fd_hessian|std\\.err|se_analysis|",
             "hessian_fixed|get_joint_cov|warned_nonfinite_cov|se_fit_analysis|",
             "\\bvcov\\(")
out <- list()
for (f in Sys.glob("R/*.R")) {
  ex <- parse(f, keep.source = TRUE)
  sr <- attr(ex, "srcref")
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && (identical(e[[1L]], as.name("<-")) ||
                       identical(e[[1L]], as.name("="))) &&
        is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function"))) {
      nm <- paste(deparse(e[[2L]]), collapse = "")
      body <- paste(as.character(sr[[i]]), collapse = "\n")
      if (grepl(kw, body, perl = TRUE)) {
        out[[length(out) + 1L]] <- data.frame(file = f, line = sr[[i]][1L], fn = nm)
      }
    }
  }
}
d <- do.call(rbind, out)
cat("SE-touching functions in core R/:", nrow(d), "\n")
lane <- read.delim("dev/design-d089/dcert-se-functions.tsv", stringsAsFactors = FALSE)
cat("lane columns:", paste(names(lane), collapse = ", "), "\n")
d$in_lane <- d$fn %in% lane$fn
cat("of them in lane table:", sum(d$in_lane), " missing:", sum(!d$in_lane), "\n")
set.seed(20261209)
s <- d[sample(nrow(d), 10), ]
s$route <- lane$route[match(s$fn, lane$fn)]
print(s, row.names = FALSE)
cat("\nmissing from the lane table, by file:\n")
print(table(d$file[!d$in_lane]))
write.table(d, "dev/dcert-rev-sefn.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
