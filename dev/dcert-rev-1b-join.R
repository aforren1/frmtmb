# Reviewer (dcert phase 1b review): per silent case and per draw, the
# probe's restart gains against the baseline's gap to the reference; the
# smallest scaled eigenvalue; the se_explained count rebuilt; the control
# sample's makeup. No fit.
base <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv",
                   stringsAsFactors = FALSE)
pf <- Sys.glob("dev/dcert-1b/probe/*.tsv")
P <- do.call(rbind, lapply(pf, function(f) {
  x <- read.delim(f, stringsAsFactors = FALSE, colClasses = "character")
  x
}))
num <- c("k", "ss3_gain", "ss3w_gain", "ss0_gain", "eig_min_rel", "nd", "g_opt", "fn_fit")
for (n in num) P[[n]] <- suppressWarnings(as.numeric(P[[n]]))
cat("probe rows:", nrow(P), "\n")
B <- base[, c("id", "kind", "k", "outcome", "gap", "gap_tape", "warned", "wcls", "mcls",
              "fn_fit", "fn_ref_k", "ref_beaten", "family_group", "extension")]
names(B)[names(B) == "fn_fit"] <- "fn_fit_base"
M <- merge(P, B, by = c("id", "kind", "k"), all.x = TRUE)
M$gap <- as.numeric(M$gap)
wrong <- grepl("^SHORT|^SE-WRONG", M$outcome)
right <- grepl("^CORRECT", M$outcome)
cat("outcome classes in probe rows:\n"); print(table(M$kind, sub("-.*", "", M$outcome)))
silent <- M$kind == "DEFECT" & wrong & !(M$warned %in% c("TRUE", "1", "yes"))
cat("silent wrong draws (baseline warned FALSE):", sum(silent), " cases:",
    length(unique(M$id[silent])), "\n")
S <- M[silent, ]
cat("\nper silent case: draws, gap (fit - ref) range, ss3 / ss3w hits (> 1e-3),\n",
    "hits whose gain is within 1e-3 of the gap (reached the reference), above it (beat it)\n")
for (id in unique(S$id)) {
  s <- S[S$id == id, ]
  f <- function(g) {
    hit <- is.finite(g) & g > 1e-3
    reach <- hit & abs(g - s$gap) <= pmax(1e-3, 1e-3 * abs(s$gap))
    beat <- hit & g > s$gap + pmax(1e-3, 1e-3 * abs(s$gap))
    sprintf("%2d hit, %2d reach, %2d beat, %2d short-of-ref", sum(hit), sum(reach), sum(beat),
            sum(hit & !reach & !beat))
  }
  cat(sprintf("%-26s n=%2d gap [%.4g, %.4g] eigmin %.2g nd %.2g\n   ss3: %s\n   ss3w: %s\n",
              id, nrow(s), min(s$gap), max(s$gap), min(s$eig_min_rel), max(s$nd, na.rm = TRUE),
              f(s$ss3_gain), f(s$ss3w_gain)))
}
cat("\nsilent draws: eig_min_rel quantiles\n"); print(quantile(S$eig_min_rel, c(0, .1, .5, .9, 1), na.rm = TRUE))
cat("silent draws with eig_min_rel < 1e-6:", sum(S$eig_min_rel < 1e-6, na.rm = TRUE), "\n")
print(tapply(S$eig_min_rel, S$id, min))

cat("\n== se_explained == convergence on wrong DEFECT draws\n")
DW <- M[M$kind == "DEFECT" & wrong, ]
cat("wrong DEFECT probe rows:", nrow(DW), "\n")
cat("se_explained convergence:", sum(DW$se_explained == "convergence", na.rm = TRUE),
    " of which SE-wrong:", sum(DW$se_explained == "convergence" & grepl("^SE-WRONG", DW$outcome), na.rm = TRUE), "\n")
cat("same among wrong draws whose baseline carried a conv class:",
    sum(DW$se_explained == "convergence" & grepl("frmtmb_conv_", DW$wcls)), "\n")
cat("se_explained convergence but no conv_ class in baseline wcls:",
    sum(DW$se_explained == "convergence" & !grepl("frmtmb_conv_", DW$wcls)), "\n")
x <- DW[DW$se_explained == "convergence" & !grepl("frmtmb_conv_", DW$wcls), c("id", "k", "wcls", "conv_classes")]
print(table(x$id, x$conv_classes))
cat("\nse_explained values on wrong DEFECT:\n"); print(table(DW$se_explained, useNA = "ifany"))

cat("\n== control sample\n")
C <- M[M$kind == "CONTROL", ]
cat("control rows:", nrow(C), " cases:", length(unique(C$id)), "\n")
cb <- base[base$kind == "CONTROL", ]
cat("baseline control cases:", length(unique(cb$id)), " draws:", nrow(cb), "\n")
cat("control sample by family_group (cases):\n")
print(table(B$family_group[match(unique(C$id), B$id)]))
cat("control sample by extension (cases):\n")
print(table(B$extension[match(unique(C$id), B$id)]))
cat("baseline: controls warned on draws 5..19 but not 0..4:\n")
w <- cb$warned %in% c("TRUE", "1", "yes")
agg <- tapply(seq_len(nrow(cb)), cb$id, function(i) c(lo = any(w[i][cb$k[i] <= 4]), hi = any(w[i][cb$k[i] > 4])))
print(Filter(function(v) v["hi"] && !v["lo"], agg))
cat("baseline: control cases with any differing outcome class across draws 0-4 vs 5-19:\n")
oc <- tapply(seq_len(nrow(cb)), cb$id, function(i) {
  a <- unique(cb$outcome[i][cb$k[i] <= 4]); b <- unique(cb$outcome[i][cb$k[i] > 4]); length(setdiff(b, a)) > 0 })
print(names(oc)[oc])
