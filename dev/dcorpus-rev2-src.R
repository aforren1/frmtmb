# Reviewer re-check 1: per parameter, which pair of routes settled each SE
# (settle.R's rule rebuilt here by hand, independent of settle.R's code),
# for every reference; flags keys settled only through I, and compares the
# rebuilt se_use with the stored one. Reads data/refs only; no R package.
#   Rscript dev/dcorpus-rev2-src.R
rd <- function(p) utils::read.delim(p, sep = "\t", quote = "",
                                    stringsAsFactors = FALSE,
                                    na.strings = "NA", comment.char = "")
refdir <- "dev/fitcorpus/data/refs"
fs <- list.files(refdir, "[.]tsv$", full.names = TRUE)
fs <- fs[!grepl("meta|bnd", fs)]
num <- function(v) suppressWarnings(as.numeric(v))
eq <- function(x, y) {
  if (is.na(x) || is.na(y)) return(FALSE)
  if (is.infinite(x) || is.infinite(y)) return(is.infinite(x) && is.infinite(y))
  x > 0 && abs(y / x - 1) <= 1e-2
}
viaI <- list(); mism <- 0; ntot <- 0
for (f in fs) {
  t <- rd(f)
  id <- t$id[1]
  meta <- rd(file.path(refdir, paste0(id, ".meta.tsv")))
  if (isTRUE(meta$no_max) || is.null(t$se_use)) next
  bf <- file.path(refdir, paste0(id, ".bnd.tsv"))
  lim <- if (file.exists(bf)) { b <- rd(bf); b$key[b$at_limit %in% c(TRUE, "TRUE")] } else character(0)
  negA <- is.finite(num(meta$min_eig_rel)) && num(meta$min_eig_rel) < -1e-6
  for (i in seq_len(nrow(t))) {
    k <- t$key[i]
    A <- num(t$se_ref[i]); B <- num(t$se_fn[i]); I <- num(t$se_indep[i])
    if (k %in% lim) { A <- Inf; B <- Inf; if (!is.na(I)) I <- Inf }
    src <- if (!negA && eq(A, B)) "A" else if (!negA && eq(A, I)) "A-I" else
      if (eq(B, I)) "B-I" else "none"
    use <- switch(src, A = A, "A-I" = A, "B-I" = B, NA_real_)
    st <- num(t$se_use[i])
    ntot <- ntot + 1
    same <- (is.na(use) && is.na(st)) || (!is.na(use) && !is.na(st) &&
      (use == st || (is.infinite(use) && is.infinite(st)) ||
         abs(use / st - 1) < 1e-12))
    if (!same) { mism <- mism + 1; cat("MISMATCH", id, k, use, st, "\n") }
    if (src %in% c("A-I", "B-I")) viaI[[length(viaI) + 1]] <-
      sprintf("%s %s %s A=%.6g B=%.6g I=%.6g", id, k, src, A, B, I)
  }
}
cat("keys", ntot, "rebuilt se_use differing from stored:", mism, "\n")
cat("keys settled only through I:", length(viaI), "\n")
cat(unlist(viaI), sep = "\n")
