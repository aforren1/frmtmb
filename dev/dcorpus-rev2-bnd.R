# Reviewer re-check 1: where boundary.R reads a parameter at its limit
# (SE infinite), the other parameters' reference SEs stay route A's, taken
# with that parameter's finite curvature in the inverse. Declared
# unidentified, the flat direction is that parameter's own axis, so the
# others' SEs should be the inverse of the Hessian without its row and
# column. How far apart are the two? Also the package's SEs.
#   Rscript dev/dcorpus-rev2-bnd.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
for (id in c("c-ber-crossed-b", "c-ber-ri-a", "c-gau-nested-b",
             "c-ber-rs-b", "c-poi-rs-a", "d-slope-smooth-flat",
             "d-gau1e5-sdzero")) {
  cs <- fc_load_case(file.path(fc_root(), "cases", paste0(id, ".R")))
  for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
  tab <- fc_read_tsv(file.path(fc_root(), "data", "refs", paste0(id, ".tsv")))
  meta <- fc_read_tsv(file.path(fc_root(), "data", "refs", paste0(id, ".meta.tsv")))
  bt <- fc_read_tsv(file.path(fc_root(), "data", "refs", paste0(id, ".bnd.tsv")))
  d <- cs$data(cs$seed)
  f <- suppressWarnings(suppressMessages(cs$fit(d)))
  ro <- tab[tab$outer %in% c(TRUE, "TRUE"), ]
  if (identical(meta$tape, "centered")) { cat(id, "centered tape: skipped\n"); next }
  p <- as.numeric(ro$p_ref)
  H <- fc_hess_ad(f$obj, p)
  lim <- which(ro$key %in% bt$key[bt$at_limit %in% c(TRUE, "TRUE")])
  keep <- setdiff(seq_along(p), lim)
  full <- sqrt(pmax(diag(tryCatch(solve(H), error = function(e) MASS::ginv(H))), 0))
  cond <- rep(NA, length(p))
  cond[keep] <- sqrt(diag(solve(H[keep, keep, drop = FALSE])))
  use <- suppressWarnings(as.numeric(ro$se_use))
  pk <- suppressWarnings(suppressMessages(fc_pkg_se(f)))[ro$key]
  r <- max(abs(cond[keep] / use[keep] - 1), na.rm = TRUE)
  cat(sprintf("%-22s at limit %s | others: max |cond/se_use - 1| %.3g | max |full/se_use - 1| %.3g | max |pkg/cond - 1| %.3g\n",
              id, paste(ro$key[lim], collapse = ","), r,
              max(abs(full[keep] / use[keep] - 1), na.rm = TRUE),
              max(abs(pk[keep] / cond[keep] - 1), na.rm = TRUE)))
}
cat("BND DONE\n")
