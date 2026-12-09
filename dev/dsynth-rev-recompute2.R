# Reviewer of lane dsynth (design round d089), punch verification: the
# recommended arm ("gate k=16", route B at moved points) and its costs,
# recomputed from the per-draw rows with the reviewer's own rules and the
# reviewer's own gate (dev/dsynth-rev-gate.R), not with dsynth-join2.R.
#   Rscript dev/dsynth-rev-recompute2.R > dev/dsynth-rev-recompute2.log
# No fit. Rules, from the rewritten design's text (sections 2.1, 2.2):
#   not gated: 0.88.0's outcome, warned also where the flat test fires at
#     0.88.0's point (arm C);
#   gated, not moved: 0.88.0's value and SE outcome, warned by 0.88.0, by
#     disagreement (fewer than 2 of the 17 points within 1e-3 of the
#     best) or by the flat test at the point;
#   gated, moved (best start end > 1e-3 below frm()'s value, no refusal):
#     route B's outcome (frm() again from the moved point, its value, SEs
#     and conditions), warned also by disagreement or the flat test at the
#     moved point; where route B failed: 0.88.0's outcome, warned (the
#     design's fallback), counted apart as "fallback".
options(width = 200, stringsAsFactors = FALSE)
rd <- function(f) read.delim(f, na.strings = c("NA", ""), colClasses = "character")
rdir <- function(d) {
  fs <- list.files(d, "[.]tsv$", full.names = TRUE)
  x <- lapply(fs, rd); cn <- unique(unlist(lapply(x, names)))
  do.call(rbind, lapply(x, function(y) { for (c in setdiff(cn, names(y))) y[[c]] <- NA; y[cn] }))
}
num <- function(x) suppressWarnings(as.numeric(x))
lg <- function(x) !is.na(x) & toupper(x) %in% c("TRUE", "T")
W <- "C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev"
B <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv")
P <- rdir(file.path(W, "dsynth-out/policy"))
U <- rdir(file.path(W, "dsynth-out/seu"))
G <- rd(file.path(W, "dsynth-rev-out/gate.tsv"))
gl <- readLines(file.path(W, "dsynth-rev-gate.log"))
ode_ids <- sub(" .*", "", grep("frmtmb[.]ode", grep("extension functions:", gl, value = TRUE), value = TRUE))
cat("ODE bodies read from the spec's calls:", paste(ode_ids, collapse = ", "), "\n")
G$gate <- (lg(G$nl) & !G$id %in% ode_ids) | lg(G$gp) | lg(G$slope) | lg(G$famg)
L <- rd(file.path(W, "design-d089/dsynth-gate.tsv"))
cat("reviewer gate equals the lane's on", sum(G$gate == lg(L$gate[match(G$id, L$id)])), "of", nrow(G), "cases\n")
print(table(G$kind, G$gate))
gate <- setNames(G$gate, G$id)

P16 <- P[P$K == "16", ]; P16$key <- paste(P16$id, P16$k)
B$key <- paste(B$id, B$k); Bi <- B[match(P16$key, B$key), ]; stopifnot(!anyNA(Bi$id))
U$key <- paste(U$id, U$k); Ui <- U[match(P16$key, U$key), ]
flat <- function(e) { e <- num(e); !is.na(e) & e >= -1e-6 & e < 1e-6 }
core <- function(o) sub("-(WARNED|SILENT|QUIET)$", "", o)
ww <- function(cr, w) ifelse(cr %in% c("SHORT", "SE-WRONG"), paste0(cr, ifelse(w, "-WARNED", "-SILENT")),
                      ifelse(cr == "CORRECT", paste0("CORRECT-", ifelse(w, "WARNED", "QUIET")), cr))
scorable <- function(o) grepl("^(CORRECT-QUIET|CORRECT-WARNED|SHORT-|SE-WRONG-)", o)
o0 <- Bi$outcome
armC <- ifelse(scorable(o0), ww(core(o0), lg(Bi$warned) | flat(P16$emr_pkg)), o0)
Hg <- num(P16$H_gap); pg <- num(P16$pkg_gap); err <- lg(P16$pkg_error)
mv <- !err & is.finite(Hg) & (!is.finite(pg) | Hg < pg - 1e-3)
agree <- num(P16$H_reach) >= 2
flH <- flat(P16$emr_H)
g <- gate[P16$id]
nm <- ifelse(scorable(o0), ww(core(o0), lg(Bi$warned) | !agree | flH), o0)
bok <- !is.na(Ui$B_status) & Ui$B_status == "fit"
bo <- Ui$B_outcome
bw <- !is.na(bo) & grepl("WARNED$", bo)
m_ok <- ifelse(scorable(bo), ww(core(bo), bw | !agree | flH), bo)
m_fb <- ifelse(scorable(o0), ww(core(o0), rep(TRUE, length(o0))), o0)
cat("\nmoved gated draws:", sum(g & mv), "| route B rows:", sum(g & mv & !is.na(Ui$id)),
    "| route B fit:", sum(g & mv & bok), "| failed or missing:", sum(g & mv & !bok), "\n")
print(table(id = P16$id[g & mv & !bok], base = o0[g & mv & !bok]))
G16 <- ifelse(!g, armC, ifelse(!mv, nm, ifelse(bok, m_ok, m_fb)))
fb <- g & mv & !bok
summ <- function(o, sel) c(right = sum(o[sel] %in% c("CORRECT-QUIET", "CORRECT-WARNED")),
  value_max = sum(o[sel] %in% c("CORRECT-QUIET", "CORRECT-WARNED") | grepl("^SE-WRONG", o[sel])),
  quiet = sum(o[sel] == "CORRECT-QUIET"),
  shW = sum(o[sel] == "SHORT-WARNED"), shS = sum(o[sel] == "SHORT-SILENT"),
  seW = sum(o[sel] == "SE-WRONG-WARNED"), seS = sum(o[sel] == "SE-WRONG-SILENT"),
  beaten = sum(o[sel] == "REF-BEATEN"), unsc = sum(o[sel] == "UNSCORED"),
  silent = sum(o[sel] %in% c("SHORT-SILENT", "SE-WRONG-SILENT")), draws = sum(sel))
ds <- P16$kind == "DEFECT"; cs <- P16$kind == "CONTROL"; ns <- P16$kind == "NOREPRO"
cat("\n== DEFECT draws 0 to 4\n")
print(rbind(B0 = summ(o0, ds), C = summ(armC, ds), G16 = summ(G16, ds),
            G16_no_fallback = summ(G16, ds & !fb)))
cat("fallback draws (route B failed, 0.88.0's fit reported, warned):", sum(fb & ds), "\n")
print(data.frame(id = P16$id[fb], k = P16$k[fb], B0 = o0[fb], G16 = G16[fb], emr_H = signif(num(P16$emr_H[fb]), 3)), row.names = FALSE)
cat("\n== NOREPRO draw 0\n"); print(rbind(B0 = summ(o0, ns), G16 = summ(G16, ns)))
cat("\n== CONTROL draw 0\n"); print(rbind(B0 = summ(o0, cs), G16 = summ(G16, cs)))
cat("REF-BEATEN among gated draws:", sum(g & G16 == "REF-BEATEN"), "of", sum(g), "\n")

cat("\n== gated draws CORRECT-QUIET under 0.88.0, warned under G16\n")
rq <- g & o0 == "CORRECT-QUIET"
cat("right-quiet gated:", sum(rq), "( CONTROL", sum(rq & cs), "NOREPRO", sum(rq & ns), "DEFECT", sum(rq & ds),
    ") | warned:", sum(rq & G16 != "CORRECT-QUIET"), "\n")
print(data.frame(id = P16$id[rq & G16 != "CORRECT-QUIET"], k = P16$k[rq & G16 != "CORRECT-QUIET"],
                 G16 = G16[rq & G16 != "CORRECT-QUIET"]), row.names = FALSE)
cat("gated DEFECT draws with no warning:", sum(g & ds & !grepl("WARNED|REFUSED|UNSCORED|BEATEN", G16)),
    "| at the maximum:", sum(g & ds & G16 == "CORRECT-QUIET"),
    "| silent wrong:", sum(g & ds & G16 %in% c("SHORT-SILENT", "SE-WRONG-SILENT")), "\n")

cat("\n== cost ([POL] seconds over 0.88.0's frm() of the same draw)\n")
pk <- num(P16$pkg_sec); hp <- num(P16$hsec_pkg); hp[is.na(hp)] <- 0
hh <- num(P16$hsec_H); hh[is.na(hh) | !lg(P16$moved)] <- 0
start_ex <- num(P16$H_sec) - pk + hp + hh
rB <- num(Ui$B_over_frm); rB[is.na(rB) | !(g & mv)] <- 0
ex_noB <- ifelse(g, start_ex, hp); ex_B <- ex_noB + ifelse(g & mv, rB * pk, 0)
cr <- function(ex, sel) { r <- (pk[sel] + ex[sel]) / pk[sel]
  c(summed = sum(pk[sel] + ex[sel]) / sum(pk[sel]), median = median(r), max = max(r), n = sum(sel)) }
gd <- g & !err & is.finite(pk)
print(rbind(controls_noB = cr(ex_noB, cs), controls_B = cr(ex_B, cs),
            gated_noB = cr(ex_noB, gd), gated_B = cr(ex_B, gd),
            gated_controls = cr(ex_B, gd & cs)), digits = 3)
cat("route B seconds over frm(), moved gated draws: median", signif(median(num(Ui$B_over_frm[g & mv]), na.rm = TRUE), 3),
    "| moved:", sum(gd & mv), "of", sum(gd), "gated draws\n")

T <- rdir(file.path(W, "dsynth-out/timing"))
cat("\n== timing run dev/dsynth-timing.R: rows", nrow(T), "cases", length(unique(T$id)), "\n")
cat("columns:", paste(names(T), collapse = " "), "\n")
cat("\nDSYNTH REV RECOMPUTE2 DONE\n")

cat("\n== REF-BEATEN coverage: gated draws whose reference can show a beaten end\n")
un <- g & (o0 == "UNSCORED" | G16 == "UNSCORED")
cat("gated draws", sum(g), "| UNSCORED (no beaten test possible)", sum(un), "| of them moved", sum(un & mv),
    "| scored gated draws", sum(g & !un), "\n")
print(table(id = P16$id[un], moved = mv[un]))
cat("gated cases whose family is tier U (the slope clause gates them):",
    paste(unique(P16$id[g & G$ft[match(P16$id, G$id)] %in% "U"]), collapse = ", "), "\n")
cat("\nDSYNTH REV RECOMPUTE2 PART 2 DONE\n")
