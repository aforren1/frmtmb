# Reviewer, phase 1b: recount the policy claims from policy-all.tsv and
# the baseline, and isolate the centered-tape cases where 0.88.0 is
# scored on the centered tape and the policies on the user's tape.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
Y <- read.delim(file.path(root, "dev/dstarts-1b-out/policy-all.tsv"), stringsAsFactors = FALSE)
B <- read.delim(file.path(root, "dev/dstarts-corpus-out/fitcorpus/data/baseline-088.tsv"),
                stringsAsFactors = FALSE)
cat("policy rows", nrow(Y), " draws", length(unique(paste(Y$id, Y$k))), "\n")
B <- B[, c("id", "k", "gap", "warned", "outcome", "value_settled", "no_max", "short_floor")]
names(B)[3:8] <- paste0("b_", names(B)[3:8])
Y <- merge(Y, B, by = c("id", "k"), all.x = TRUE)
gs <- 1e-3  # fc_thr$gap_short, read below
src <- readLines(file.path(root, "dev/dstarts-corpus-out/fitcorpus/lib.R"))
cat("thresholds in lib.R:", grep("gap_short|ref_beaten", src, value = TRUE)[1:3], sep = "\n")
obj_class <- function(r) {
  if (!isTRUE(as.logical(r$b_value_settled)) && !isTRUE(as.logical(r$b_no_max))) return("UNSCORED")
  o <- r$b_outcome
  if (o %in% c("CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY", "ERROR")) return(o)
  w <- if (isTRUE(as.logical(r$b_warned))) "WARNED" else "SILENT"
  if (isTRUE(as.logical(r$b_no_max))) return(paste0("SHORT-", w))
  g <- suppressWarnings(as.numeric(r$b_gap)); fl <- suppressWarnings(as.numeric(r$b_short_floor))
  if (!is.finite(fl)) fl <- 0
  if (!is.finite(g)) return(if (o %in% c("SHORT-WARNED", "SHORT-SILENT")) o else "UNSCORED")
  if (g < -1e-3) return("REF-BEATEN")
  if (g > max(gs, fl)) return(paste0("SHORT-", w))
  if (g > gs || fl > 0) return("UNSCORED")
  if (w == "WARNED") "CORRECT-WARNED" else "CORRECT-QUIET"
}
Y$pkg_obj <- vapply(seq_len(nrow(Y)), function(i) obj_class(Y[i, ]), "")
reached <- function(o) grepl("^CORRECT-(QUIET|WARNED)$", o)
centered <- c("d-alias-slope-cor", "d-cum6-centered-se", "d-nl-pole-reslope",
              "d-slope-bnd-prop", "d-slope-facyear", "d-slope-grby3-noscale",
              "d-slope-smooth-flat", "n-ar-cov-yrslope", "n-slope-neg-reml",
              "c-real-orthodont")
Y$cent <- Y$id %in% centered
for (K in c(4, 8, 16)) {
  y <- Y[Y$K == K, ]
  dn <- y[y$kind %in% c("DEFECT", "NOREPRO"), ]
  cat(sprintf("\nK=%d  DEFECT+NOREPRO draws %d\n", K, nrow(dn)))
  for (cl in c("SHORT-SILENT", "SHORT-WARNED")) {
    s <- dn[dn$pkg_obj == cl, ]
    cat(sprintf("  pkg %s: %d; H reached %d, H short-warned %d, H short-silent %d; A reached %d | of them centered-tape draws %d\n",
                cl, nrow(s), sum(reached(s$H_outcome)), sum(s$H_outcome == "SHORT-WARNED"),
                sum(s$H_outcome == "SHORT-SILENT"), sum(reached(s$A_outcome)), sum(s$cent)))
  }
  pr <- dn[reached(dn$pkg_obj), ]
  cat(sprintf("  pkg reached %d: A reached %d, H reached %d; H NOT reached although pkg reached: %d (centered-tape cases: %s)\n",
              nrow(pr), sum(reached(pr$A_outcome)), sum(reached(pr$H_outcome)),
              sum(!reached(pr$H_outcome)),
              paste(unique(pr$id[!reached(pr$H_outcome)]), collapse = ",")))
  ct <- y[y$kind == "CONTROL", ]
  cat(sprintf("  controls %d: H reached %d, H warned %d; A reached %d, A warned %d\n", nrow(ct),
              sum(reached(ct$H_outcome)), sum(ct$H_outcome == "CORRECT-WARNED"),
              sum(reached(ct$A_outcome)), sum(ct$A_outcome == "CORRECT-WARNED")))
  # H against pkg on the same user tape: is H ever above pkg_gap?
  cat(sprintf("  H_gap > pkg_gap + 1e-9 (user tape): %d rows\n",
              sum(is.finite(y$H_gap) & is.finite(y$pkg_gap) & y$H_gap > y$pkg_gap + 1e-9)))
  # excluding the centered-tape cases
  dx <- dn[!dn$cent, ]
  s <- dx[dx$pkg_obj == "SHORT-SILENT", ]; w <- dx[dx$pkg_obj == "SHORT-WARNED", ]
  cat(sprintf("  without centered-tape cases: silent %d -> H reached %d; warned %d -> H reached %d\n",
              nrow(s), sum(reached(s$H_outcome)), nrow(w), sum(reached(w$H_outcome))))
}
# cases where H_16 reaches every sampled draw, among scored DEFECT cases
y <- Y[Y$K == 16 & Y$kind == "DEFECT", ]
sc <- tapply(!(y$H_outcome == "UNSCORED" | y$pkg_obj == "UNSCORED"), y$id, all)
ev <- tapply(reached(y$H_outcome), y$id, all)
evp <- tapply(reached(y$pkg_obj), y$id, all)
cat("\nscored DEFECT cases (no UNSCORED draw):", sum(sc), " H16 every draw:", sum(ev[sc]),
    " pkg every draw:", sum(evp[sc]), "\n")
cat("centered-tape DEFECT cases in the policy sample:", paste(intersect(unique(y$id), centered), collapse = ","), "\n")
for (id in intersect(unique(y$id), centered)) {
  z <- y[y$id == id, ]
  cat(sprintf("  %-22s pkg %s | H16 %s | pkg_gap(user tape) %s | b_gap %s\n", id,
              paste(z$pkg_obj, collapse = ","), paste(z$H_outcome, collapse = ","),
              paste(signif(z$pkg_gap, 3), collapse = ","), paste(signif(as.numeric(z$b_gap), 3), collapse = ",")))
}
# plateau cases: A_16 / H_16 reach counts and outcome
for (id in c("d-nb-cens-start30", "d-nb-plateau-start25", "d-nl-cumpow-s22", "d-nl-hill-step", "d-gp-zby-step")) {
  z <- Y[Y$K == 16 & Y$id == id, ]
  cat(sprintf("  %-22s H16 %s  H_reach %s  A_reach %s  H_gap %s\n", id, paste(unique(z$H_outcome), collapse = ","),
              paste(z$H_reach, collapse = ","), paste(z$A_reach, collapse = ","), paste(signif(z$H_gap, 3), collapse = ",")))
}
# cost: ratio distributions and the timing control
for (kind in c("CONTROL", "DEFECT")) {
  z <- Y[Y$kind == kind & Y$K == 16, ]
  r <- z$pkg_sec_ratio
  cat(sprintf("\n%s: pkg_sec median %.3f s (q1 %.3f); timing control f2/f1 median %.3f q1 %.3f; draws with ratio < 0.5: %d of %d\n",
              kind, median(z$pkg_sec), quantile(z$pkg_sec, 0.25), median(r), quantile(r, 0.25), sum(r < 0.5), length(r)))
}
z <- Y[Y$kind == "CONTROL" & Y$K == 16, ]
cat("controls with the smallest frm() seconds:\n")
print(head(z[order(z$pkg_sec), c("id", "pkg_sec", "pkg_sec_ratio", "tape_sec", "A_sec", "H_sec", "A_evals")], 12), row.names = FALSE)
cat("sum H_sec / sum pkg_sec on controls, K=4,8,16:",
    sapply(c(4, 8, 16), function(K) { z <- Y[Y$kind == "CONTROL" & Y$K == K, ]; round(sum(z$H_sec) / sum(z$pkg_sec), 2) }), "\n")
