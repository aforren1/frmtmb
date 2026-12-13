# Lane flat: the OpenBLAS runs (dev/flat-openblas.sh) against the
# reference-BLAS run (dev/flat-out/accept/), draw by draw, with each
# draw's margin to the threshold: for a flagged draw 1e-6 / ratio (above
# 0) or -1e-6 / ratio (below 0), for an unflagged one |ratio| / 1e-6 (Inf at -Inf).
#   Rscript dev/flat-ob-join.R > dev/flat-ob-join.log
setwd("C:/Users/adf44/source/r/frmtmb-wt-flat")
n <- function(x) suppressWarnings(as.numeric(x))
rd <- function(g) do.call(rbind, lapply(Sys.glob(g), read.delim,
                                        stringsAsFactors = FALSE,
                                        colClasses = "character", quote = ""))
ref <- rd("dev/flat-out/accept/*.tsv")[, c("id", "k", "own_flat", "own_ratio", "own_pars", "own_source")]
tol <- 1e-6
margin <- function(r, f) ifelse(f, ifelse(r >= 0, tol / r, -tol / r), abs(r) / tol)
for (ver in c("0.3.26", "0.3.32")) {
  hd <- Sys.glob(sprintf("dev/flat-out/ob%s-*.log", ver))
  hd <- hd[!grepl("test", hd)][1]
  cat("== OpenBLAS", ver, " (", if (!is.na(hd)) readLines(hd, 1) else "no log", ")\n")
  ob <- rd(sprintf("dev/flat-out/ob%s/*.tsv", ver))
  if (is.null(ob)) { cat("no rows\n"); next }
  M <- merge(ob[, c("id", "k", "status", "own_flat", "own_ratio", "own_pars")], ref,
             by = c("id", "k"), suffixes = c("_ob", "_ref"))
  M <- M[M$status == "fit", ]
  cat("draws", nrow(M), " verdict agree", sum(M$own_flat_ob == M$own_flat_ref),
      " pars agree", sum(M$own_pars_ob == M$own_pars_ref), "\n")
  ro <- n(M$own_ratio_ob); rr <- n(M$own_ratio_ref); fo <- M$own_flat_ob == "TRUE"
  for (cid in unique(M$id)) {
    m <- M$id == cid
    cat(sprintf("  %-22s draws %2d flat ob %2d ref %2d  ratio ob [%.4g, %.4g] ref [%.4g, %.4g]  smallest margin ob %.3g ref %.3g\n",
                cid, sum(m), sum(fo[m]), sum(M$own_flat_ref[m] == "TRUE"),
                min(ro[m]), max(ro[m]), min(rr[m]), max(rr[m]),
                min(margin(ro[m], fo[m])), min(margin(rr[m], M$own_flat_ref[m] == "TRUE"))))
  }
  cat(sprintf("  |ob/ref - 1| on finite ratios: max %.3g\n",
              max(abs(ro / rr - 1)[is.finite(ro) & is.finite(rr) & rr != 0])))
  tl <- sprintf("dev/flat-out/ob%s-test.log", ver)
  if (file.exists(tl)) cat("  test file:", grep("^BLAS|^file", readLines(tl), value = TRUE), sep = "\n  ")
  cat("\n")
}
cat("OB JOIN DONE\n")
