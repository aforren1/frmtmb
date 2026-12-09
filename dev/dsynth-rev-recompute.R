# Reviewer of lane dsynth (design round d089): an independent recompute of
# the design's headline tables from the per-draw rows. No fit.
#   Rscript dev/dsynth-rev-recompute.R > dev/dsynth-rev-recompute.log
# Reads (read-only): the corpus baseline, the lane's policy rows
# (dev/dsynth-out/policy), the lane's SE rows (dev/dsynth-out/se), lane
# dcert's tiers v2 and probe rows, the corpus references' meta (tape).
# Writes nothing but stdout. The arm rules are coded here from the
# design document's text (sections 2.1 and 2.2), not from dsynth-join.R.
options(width = 200, stringsAsFactors = FALSE)
rd <- function(f) read.delim(f, na.strings = c("NA", ""), colClasses = "character")
rdir <- function(d) {
  fs <- list.files(d, "[.]tsv$", full.names = TRUE)
  x <- lapply(fs, rd)
  cn <- unique(unlist(lapply(x, names)))
  do.call(rbind, lapply(x, function(y) { for (c in setdiff(cn, names(y))) y[[c]] <- NA; y[cn] }))
}
num <- function(x) suppressWarnings(as.numeric(x))
lg <- function(x) !is.na(x) & toupper(x) %in% c("TRUE", "T")
cor <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
B <- rd(file.path(cor, "data/baseline-088.tsv"))
P <- rdir("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-out/policy")
S <- rdir("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-out/se")
Tr <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers-v2.tsv")
tier <- setNames(Tr$tier, Tr$id)
metaf <- list.files(file.path(cor, "data/refs"), "[.]meta[.]tsv$", full.names = TRUE)
tape <- vapply(metaf, function(f) { t <- rd(f)$tape; if (length(t)) t[1] else "" }, "")
names(tape) <- sub("[.]meta[.]tsv$", "", basename(metaf))
cent <- names(tape)[tape == "centered"]
cat("baseline rows", nrow(B), "| policy rows", nrow(P), "| se rows", nrow(S), "\n")
cat("centered-tape references:", paste(cent, collapse = ", "), "\n")

# ------------------------------------------------ section 1 from the baseline
cat("\n== section 1: DEFECT outcomes, all 805 draws\n")
Bd <- B[B$kind == "DEFECT", ]
print(table(Bd$outcome))
sil <- Bd$outcome %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
cat("DEFECT cases with a silent draw:", length(unique(Bd$id[sil])), "\n")
ss <- Bd$outcome == "SHORT-SILENT"
g <- num(Bd$gap[ss])
cat("SHORT-SILENT gap: n", sum(ss), "finite", sum(is.finite(g)), "median",
    signif(median(g, na.rm = TRUE), 4), "range", signif(range(g, na.rm = TRUE), 4), "\n")
cat("control outcomes:\n"); print(table(B$outcome[B$kind == "CONTROL"]))

# ------------------------------------------------------------- the sample
P16 <- P[P$K == "16", ]
P16$key <- paste(P16$id, P16$k)
B$key <- paste(B$id, B$k)
Bi <- B[match(P16$key, B$key), ]
stopifnot(!anyNA(Bi$id))
cat("\nsample: DEFECT", sum(P16$kind == "DEFECT"), "NOREPRO", sum(P16$kind == "NOREPRO"),
    "CONTROL", sum(P16$kind == "CONTROL"), "\n")

flat <- function(e) { e <- num(e); !is.na(e) & e >= -1e-6 & e < 1e-6 }
val_class <- function(gap, b) {
  # value outcome of a gap, with the draw's reference flags (lib.R fc_classify)
  no_max <- lg(b$no_max); vs <- lg(b$value_settled)
  fl <- num(b$short_floor); fl[!is.finite(fl)] <- 0
  ifelse(!no_max & !vs, "UNSCORED",
  ifelse(no_max, "SHORT",
  ifelse(!is.finite(gap), "SHORT",
  ifelse(gap < -1e-4, "REF-BEATEN",
  ifelse(gap > pmax(1e-3, fl), "SHORT",
  ifelse(gap > 1e-3 | fl > 0, "UNSCORED", "CORRECT"))))))
}
core <- function(o) sub("-(WARNED|SILENT|QUIET)$", "", o)
with_w <- function(cr, w) { cr <- rep_len(cr, length(w)); ifelse(cr %in% c("SHORT", "SE-WRONG"), paste0(cr, ifelse(w, "-WARNED", "-SILENT")),
                         ifelse(cr == "CORRECT", paste0("CORRECT-", ifelse(w, "WARNED", "QUIET")),
                         ifelse(cr == "CORRECT-SEU", paste0("CORRECT-SEU-", ifelse(w, "WARNED", "QUIET")), cr))) }
# arm C: the flat test at 0.88.0's point
armC <- function() {
  o <- Bi$outcome; w <- lg(Bi$warned) | flat(P16$emr_pkg)
  ifelse(grepl("^(CORRECT-QUIET|CORRECT-WARNED|SHORT-|SE-WRONG-)", o), with_w(core(o), w), o)
}
# arm start check at k on the gated cases
armS <- function(K, gate, extra_warn = NULL) {
  Pk <- P[P$K == as.character(K), ]; Pk <- Pk[match(P16$key, paste(Pk$id, Pk$k)), ]
  Hg <- num(Pk$H_gap); pg <- num(Pk$pkg_gap)
  err <- lg(Pk$pkg_error)
  mv <- !err & is.finite(Hg) & (!is.finite(pg) | Hg < pg - 1e-3)
  agree <- num(Pk$H_reach) >= 2
  flH <- flat(Pk$emr_H)
  o <- Bi$outcome
  w_nm <- lg(Bi$warned) | !agree | flH
  o_nm <- ifelse(grepl("^(CORRECT-QUIET|CORRECT-WARNED|SHORT-|SE-WRONG-)", o), with_w(core(o), w_nm), o)
  vc <- val_class(Hg, Bi)
  w_m <- !agree | flH
  if (!is.null(extra_warn)) w_m <- w_m | extra_warn(Pk)
  o_m <- ifelse(vc == "CORRECT", with_w("CORRECT-SEU", w_m), ifelse(vc == "SHORT", with_w("SHORT", w_m), vc))
  res <- ifelse(mv, o_m, o_nm)
  res <- ifelse(gate, res, armC())
  attr(res, "moved") <- mv & gate
  attr(res, "Pk") <- Pk
  res
}
lev <- c("CORRECT-QUIET", "CORRECT-SEU-QUIET", "CORRECT-WARNED", "CORRECT-SEU-WARNED",
         "CORRECT-REFUSED", "SHORT-WARNED", "SHORT-SILENT", "SE-WRONG-WARNED", "SE-WRONG-SILENT",
         "WRONG-REFUSED-RIGHTLY", "REF-BEATEN", "UNSCORED")
tab <- function(o, sel) {
  t <- table(factor(o[sel], levels = lev))
  c(max = sum(t[grepl("^CORRECT-(QUIET|SEU|WARNED)", names(t))]),
    seu = sum(t[grepl("SEU", names(t))]),
    quiet = sum(t[c("CORRECT-QUIET", "CORRECT-SEU-QUIET")]),
    shW = t[["SHORT-WARNED"]], shS = t[["SHORT-SILENT"]],
    seW = t[["SE-WRONG-WARNED"]], seS = t[["SE-WRONG-SILENT"]],
    refused = t[["CORRECT-REFUSED"]] + t[["WRONG-REFUSED-RIGHTLY"]],
    beaten = t[["REF-BEATEN"]], unsc = t[["UNSCORED"]],
    silent = t[["SHORT-SILENT"]] + t[["SE-WRONG-SILENT"]], draws = sum(sel))
}
isT3 <- tier[P16$id] %in% "T3"; isU <- tier[P16$id] %in% "U"
all1 <- rep(TRUE, nrow(P16))
arms <- list(B0 = Bi$outcome, C = armC(),
             T4 = armS(4, isT3), T8 = armS(8, isT3), T16 = armS(16, isT3),
             T3U16 = armS(16, isT3 | isU), all16 = armS(16, all1))
dsel <- P16$kind == "DEFECT"
for (lab in c("DEFECT", "DEFECT-noC", "NOREPRO", "CONTROL")) {
  sel <- switch(lab, "DEFECT" = dsel, "DEFECT-noC" = dsel & !P16$id %in% cent,
                "NOREPRO" = P16$kind == "NOREPRO", "CONTROL" = P16$kind == "CONTROL")
  cat("\n== arms,", lab, "\n")
  print(do.call(rbind, lapply(arms, tab, sel = sel)))
}

# ---------------------------------------------- the moved draws under T16
cat("\n== T16: DEFECT draws whose point moves (SEs unscored), by case\n")
t16 <- arms$T16; mv <- attr(t16, "moved"); Pk <- attr(t16, "Pk")
x <- data.frame(id = P16$id, k = P16$k, out = t16, B0 = Bi$outcome, emr_H = signif(num(Pk$emr_H), 3),
                eigabs_H = signif(num(Pk$eigabs_H), 3), hnote = Pk$hnote_H,
                maxabs = signif(num(Pk$maxabs_H), 3), key = Pk$key_maxabs_H)[mv & dsel, ]
print(x, row.names = FALSE)
cat("moved DEFECT draws:", nrow(x), "| CORRECT-SEU-QUIET:", sum(x$out == "CORRECT-SEU-QUIET"),
    "| CORRECT-SEU-WARNED:", sum(x$out == "CORRECT-SEU-WARNED"), "\n")
ind <- is.na(x$emr_H) | x$emr_H < -1e-6
cat("moved at-max draws whose unit-diagonal Hessian at the new point is indefinite",
    "(emr_H < -1e-6, -Inf) or not finite:",
    sum(grepl("^CORRECT", x$out) & ind), "of", sum(grepl("^CORRECT", x$out)),
    "; of the QUIET ones:", sum(x$out == "CORRECT-SEU-QUIET" & ind), "of",
    sum(x$out == "CORRECT-SEU-QUIET"), "\n")
cat("B0 at-value-maximum draws (CORRECT-* or SE-WRONG-*) on DEFECT:",
    sum(grepl("^(CORRECT-(QUIET|WARNED)|SE-WRONG)", arms$B0[dsel])),
    "| T16 at value maximum:", sum(grepl("^(CORRECT-(QUIET|WARNED|SEU)|SE-WRONG)", t16[dsel])),
    "| T16 at max with SEs scored right:", sum(t16[dsel] %in% c("CORRECT-QUIET", "CORRECT-WARNED")), "\n")
# the T16 arm if a moved point with an indefinite Hessian is warned (0.88.0's
# "Hessian is not positive definite" becomes frmtmb_cert_se under the design)
t16w <- armS(16, isT3, extra_warn = function(Pk) { e <- num(Pk$emr_H); is.na(e) | e < -1e-6 })
cat("T16 with an indefinite-Hessian warning at the moved point:\n")
print(rbind(T16 = tab(t16, dsel), T16_pd = tab(t16w, dsel)))

cat("\n== T16 quiet DEFECT draws by tier and case\n")
q <- dsel & t16 %in% c("CORRECT-QUIET", "CORRECT-SEU-QUIET")
print(table(id = P16$id[q], out = t16[q]))
cat("T3 DEFECT draws with no warning under T16:", sum(dsel & isT3 & !grepl("WARNED|REFUSED|UNSCORED|BEATEN", t16)),
    "of which at max:", sum(dsel & isT3 & t16 %in% c("CORRECT-QUIET", "CORRECT-SEU-QUIET")),
    "short:", sum(dsel & isT3 & t16 %in% c("SHORT-SILENT", "SE-WRONG-SILENT")), "\n")

# -------------------------------------------------------------------- cost
cat("\n== cost on the 151 controls (seconds over 0.88.0's frm())\n")
cs <- P16$kind == "CONTROL"
pk <- num(P16$pkg_sec); hp <- num(P16$hsec_pkg); hp[is.na(hp)] <- 0
costS <- function(K, gate) {
  Pk <- P[P$K == as.character(K), ]; Pk <- Pk[match(P16$key, paste(Pk$id, Pk$k)), ]
  hh <- num(Pk$hsec_H); hh[is.na(hh) | !lg(Pk$moved)] <- 0
  ex <- num(Pk$H_sec) - pk + hp + hh
  ifelse(gate, ex, hp)
}
cr <- function(extra, sel) { r <- (pk[sel] + extra[sel]) / pk[sel]
  c(summed = sum(pk[sel] + extra[sel]) / sum(pk[sel]), median = median(r), max = max(r), n = sum(sel)) }
print(rbind(C = cr(hp, cs), T4 = cr(costS(4, isT3), cs), T8 = cr(costS(8, isT3), cs),
            T16 = cr(costS(16, isT3), cs), T3U16 = cr(costS(16, isT3 | isU), cs),
            all16 = cr(costS(16, all1), cs)), digits = 3)
cat("summed seconds: frm() on controls", signif(sum(pk[cs]), 4), "| flat-test Hessians", signif(sum(hp[cs]), 4), "\n")
cat("largest flat-test Hessian seconds on controls:\n")
o <- order(-hp[cs]); print(data.frame(id = P16$id[cs][o], hsec = signif(hp[cs][o], 3), frm = signif(pk[cs][o], 3))[1:6, ], row.names = FALSE)
cat("\n== cost on every sampled T3 draw (any kind), k = 4, 8, 16\n")
for (K in c(4, 8, 16)) {
  Pk <- P[P$K == as.character(K), ]; Pk <- Pk[match(P16$key, paste(Pk$id, Pk$k)), ]
  s <- isT3 & !lg(P16$pkg_error) & is.finite(pk)
  hh <- num(Pk$hsec_H); hh[is.na(hh) | !lg(Pk$moved)] <- 0
  r0 <- (num(Pk$H_sec[s]) + hp[s]) / pk[s]
  r1 <- (num(Pk$H_sec[s]) + hp[s] + hh[s]) / pk[s]
  cat(sprintf("K=%2d draws %d cases %d | summed %.3g median %.3g | with the Hessian at the moved point: summed %.3g median %.3g\n",
              K, sum(s), length(unique(P16$id[s])), sum(num(Pk$H_sec[s]) + hp[s]) / sum(pk[s]), median(r0),
              sum(num(Pk$H_sec[s]) + hp[s] + hh[s]) / sum(pk[s]), median(r1)))
}

# ---------------------------------- the T3 gate and random-slope controls
cat("\n== random-slope controls (formula has (x | g) with a slope) and their columns\n")
rsl <- c(grep("-rs-|slope|orthodont", unique(P16$id[cs]), value = TRUE))
print(data.frame(id = rsl, tier = tier[rsl], S16 = arms$all16[match(rsl, P16$id)]), row.names = FALSE)
g2 <- isT3 | P16$id %in% c("c-real-orthodont", "c-gau-sleep-slope", "c-gau-sleep-slope-reml")
cat("T16 with the three real-data slope controls gated as T3:\n")
print(rbind(T16 = cr(costS(16, isT3), cs), T16_slope = cr(costS(16, g2), cs)), digits = 3)
print(table(armS(16, g2)[cs]))

# ---------------------------------------------------------- the SE run
cat("\n== [SE]: switched DEFECT draws at the maximum\n")
S$atmax <- grepl("^(CORRECT-QUIET|CORRECT-WARNED|SE-WRONG)", S$base_outcome)
sw <- S[S$atmax & S$kind == "DEFECT" & !is.na(S$se_explained) & S$se_explained == "convergence", ]
cat("draws", nrow(sw), "| SE-WRONG in 0.88.0", sum(grepl("^SE-WRONG", sw$base_outcome)),
    "| right under the analysis", sum(grepl("^SE-WRONG", sw$base_outcome) & !lg(sw$an_se_wrong)),
    "| right in 0.88.0, wrong under the analysis", sum(!grepl("^SE-WRONG", sw$base_outcome) & lg(sw$an_se_wrong)), "\n")
print(table(id = sw$id, base = sw$base_outcome, an_wrong = sw$an_se_wrong))
cat("B4 on the corpus (switched DEFECT draws): SE-WRONG draws 0.88.0",
    sum(grepl("^SE-WRONG", sw$base_outcome)), "-> B4", sum(lg(sw$an_se_wrong)), "\n")
nsw <- S[S$atmax & (is.na(S$se_explained) | S$se_explained != "convergence"), ]
cat("unswitched at-max draws where analysis and reported verdicts differ:",
    sum(lg(nsw$pkg_se_wrong) != lg(nsw$an_se_wrong)), "\n")
cat("\nDSYNTH REV RECOMPUTE DONE\n")

# ------------------------------------------- reviewer rerun at moved points
cat("\n== reviewer rerun dev/dsynth-rev-seu.R at the T16 moved points\n")
R <- rdir("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-rev-out")
R$key <- paste(R$id, R$k)
P16m <- P[P$K == "16", ]; P16m$key <- paste(P16m$id, P16m$k)
R$H_gap_lane <- num(P16m$H_gap[match(R$key, P16m$key)])
R$t16 <- t16[match(R$key, P16$key)]
cat("draws rerun:", nrow(R), "| |gap_m - lane H_gap| max:",
    signif(max(abs(num(R$gap_m) - R$H_gap_lane)), 3), "\n")
print(table(case = R$id, T16 = R$t16))
cat("route A (sdreport at p_m): pdHess FALSE", sum(R$A_pdHess %in% "FALSE"),
    "| SE wrong", sum(R$A_wrong %in% "TRUE"), "of", nrow(R), "\n")
print(table(case = R$id, A_wrong = R$A_wrong))
cat("route B (frm() started at p_m):\n")
print(table(case = R$id, B = R$B_outcome))
print(table(T16 = R$t16, B = R$B_outcome))

# -------------------------------- cost with a refit from the moved point
cat("\n== T3 cost at k = 16 with one more frm() at each moved point (route B)\n")
Pk <- P[P$K == "16", ]; Pk <- Pk[match(P16$key, paste(Pk$id, Pk$k)), ]
s <- isT3 & !lg(P16$pkg_error) & is.finite(pk)
mvd <- lg(Pk$moved)
base_c <- num(Pk$H_sec[s]) + hp[s]
refit_c <- base_c + ifelse(mvd[s], pk[s], 0)
cat(sprintf("T3 draws %d, moved %d | summed %.3g -> %.3g | median %.3g -> %.3g\n",
            sum(s), sum(s & mvd), sum(base_c) / sum(pk[s]), sum(refit_c) / sum(pk[s]),
            median(base_c / pk[s]), median(refit_c / pk[s])))

# -------------------------- agreement rule on T3 draws 0.88.0 gets right
cat("\n== T3 draws CORRECT-QUIET under 0.88.0 (all kinds) and their T16 outcome\n")
rq <- isT3 & Bi$outcome == "CORRECT-QUIET"
print(data.frame(id = P16$id[rq], kind = P16$kind[rq], k = P16$k[rq], T16 = t16[rq],
                 reach = Pk$H_reach[rq], cen = P16$id[rq] %in% cent), row.names = FALSE)
cat("T3 right-quiet draws:", sum(rq), "| warned under T16:", sum(rq & t16 != "CORRECT-QUIET"), "\n")

# --------------------------------- all random-slope controls gated as T3
g3 <- isT3 | P16$id %in% rsl
cat("\nT16 with all", length(rsl), "random-slope controls gated:\n")
print(rbind(T16 = cr(costS(16, isT3), cs), T16_allslope = cr(costS(16, g3), cs)), digits = 3)
print(table(armS(16, g3)[cs]))

# ------------------------------------------------------ section 1 cost
b0 <- B[B$kind == "CONTROL" & B$k == "0", ]
cat("\ncontrols k = 0: median fit_sec", signif(median(num(b0$fit_sec)), 3),
    "| median fit_sec / core_sec", signif(median(num(b0$fit_sec) / num(b0$core_sec), na.rm = TRUE), 3), "\n")
cat("timing control in [POL] (second frm() over first), controls: median",
    signif(median(num(P16$pkg_sec_ratio[cs])), 3), "range",
    paste(signif(range(num(P16$pkg_sec_ratio[cs])), 3), collapse = " to "), "\n")
cat("\nDSYNTH REV RECOMPUTE PART 2 DONE\n")

# ------------------------------------------------------ tier T4 under S16
isT4 <- tier[P16$id] %in% "T4"
cat("\n== T4 (several maxima, no search stated) controls under the start check\n")
print(data.frame(id = P16$id[isT4], kind = P16$kind[isT4], S16 = arms$all16[isT4],
                 reach = Pk$H_reach[isT4], moved = Pk$moved[isT4]), row.names = FALSE)
print(rbind(T16 = cr(costS(16, isT3), cs), T3T4_16 = cr(costS(16, isT3 | isT4), cs)), digits = 3)
cat("\nDSYNTH REV RECOMPUTE PART 3 DONE\n")

# ------------- an implementable slope trigger: every random-slope model T3
slope_def <- c("d-alias-slope-cor", "d-cs-slope-corlim", "d-gau1e5-sdzero", "d-slope-corclamp-short")
gS <- isT3 | P16$id %in% c(rsl, slope_def)
aS <- armS(16, gS)
cat("\n== T16 with every random-slope model gated (T3 + 4 T2 slope DEFECT cases + 18 slope controls)\n")
print(rbind(T16 = tab(t16, dsel), T16_anyslope = tab(aS, dsel)))
print(rbind(T16 = cr(costS(16, isT3), cs), T16_anyslope = cr(costS(16, gS), cs)), digits = 3)
cat("controls:"); print(table(aS[cs]))
cat("\nDSYNTH REV RECOMPUTE PART 4 DONE\n")
