# Lane dsynth (design round d089): the predicted corpus outcomes of the
# design options. No fit: it joins rows that runs already wrote.
#
#   Rscript dev/dsynth-join.R            (from this lane's worktree root)
# Log: stdout (the driver line in dev/dsynth-findings.md names the log).
# Writes dev/design-d089/dsynth-arms.tsv, dsynth-cases.tsv,
# dsynth-cost.tsv, dsynth-se.tsv.
#
# Inputs (read-only):
#   B  lane dcorpus's baseline (frmtmb-wt-dcorpus/dev/fitcorpus/data/
#      baseline-088.tsv): the 0.88.0 outcome of every draw, SEs scored.
#   P  this lane's dev/dsynth-out/policy/*.tsv (dev/dsynth-policy.R):
#      H_k ends, the reported point, the curvature readings at it.
#   S  this lane's dev/dsynth-out/se/*.tsv (dev/dsynth-se.R).
#   D  lane dcert's dev/dcert-1b/probe/*.tsv (the ss3w restarts, the
#      scaled eigenvalue at 0.88.0's point) and its tiers table
#      dev/design-d089/dcert-tiers-v2.tsv.
#   T  lane dstarts's dev/dstarts-1b-out/policy-all.tsv and
#      policy-cold/*.tsv (to check P against).
#
# The sample of every arm is P's: DEFECT draws 0 to 4 (41 cases),
# NOREPRO draw 0 (7), CONTROL draw 0 (151).
#
# Arms (each a rule applied to measured rows; none is a new fit):
#   B0       0.88.0 (the baseline's outcome of the draw).
#   C        0.88.0's point and verdicts, plus the flat test at that
#            point: the unit-diagonal Hessian's smallest eigenvalue over
#            its largest in [-1e-6, 1e-6) (lane dcert's eig_flat6, read
#            here by dev/dsynth-policy.R at the same point) makes a
#            SILENT draw WARNED and a CORRECT-QUIET draw CORRECT-WARNED.
#   Sk       H_k on every fit (k = 4, 8, 16): frm()'s point is kept
#            unless a start ends more than 1e-3 lower (`moved`). Not
#            moved: the baseline's outcome (so a centered-reference case
#            keeps the baseline's centered scoring), WARNED where
#            0.88.0 warned, or fewer than 2 of the k + 1 points agree
#            within 1e-3 (`disagree`), or the flat test fires. Moved: the
#            value is scored on the user's tape at the new point
#            (R_gap); a point at the reference is CORRECT with its SEs
#            NOT scored (outcome CORRECT-SEU-*), since no package SE was
#            computed there; WARNED by disagree or the flat test there.
#   Sk_r     as Sk, but where the k + 1 points agree, 0.88.0's
#            convergence classes (frmtmb_conv_code, frmtmb_conv_gradient,
#            frmtmb_conv_gradient_nonfinite) are not counted: agreement
#            of starts replaces the local convergence warning.
#   Gk       Sk on cases of tier T3 or U (lane dcert's tiers v2), C on
#            the others. Gk_r likewise with Sk_r.
#   W3       lane dcert's ss3w (3 restarts at sd 3 around 0.88.0's point,
#            the fit's own objective) on tiers T3 and U, C elsewhere: a
#            gain above 1e-3 moves the point (CORRECT-SEU-WARNED if the
#            new value is within 1e-3 of the draw's reference, else
#            SHORT-WARNED); otherwise as C. dcert's rows cover 328 of the
#            363 sampled draws (not the unscored and refused DEFECT cases);
#            a draw with no row is treated as C.
a <- commandArgs(TRUE)
tree <- "C:/Users/adf44/source/r/frmtmb-wt-dsynth"
setwd(tree)
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, na.strings = c("NA", ""))
rdall <- function(dir) {
  fs <- list.files(dir, "[.]tsv$", full.names = TRUE)
  x <- lapply(fs, function(f) { y <- rd(f); y[] <- lapply(y, as.character); y })
  cn <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(y) { for (c in setdiff(cn, names(y))) y[[c]] <- NA; y[cn] })
  do.call(rbind, x)
}
num <- function(x) suppressWarnings(as.numeric(x))
lg <- function(x) toupper(as.character(x)) %in% c("TRUE", "T")
B <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv")
P <- rdall("dev/dsynth-out/policy")
S <- rdall("dev/dsynth-out/se")
D <- rdall("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/dcert-1b/probe")
Tr <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers-v2.tsv")
TA <- rd("C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev/dstarts-1b-out/policy-all.tsv")
TC <- rdall("C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev/dstarts-1b-out/policy-cold")
cat("inputs: baseline rows", nrow(B), "| policy rows", nrow(P), "cases",
    length(unique(P$id)), "| se rows", nrow(S), "cases", length(unique(S$id)),
    "| dcert probe rows", nrow(D), "| tiers", nrow(Tr), "\n")
key <- function(x) paste(x$id, x$k, sep = "#")
B$key <- key(B); P$key <- key(P); S$key <- key(S); D$key <- key(D)

# ---------------------------------------------------------------- checks
cat("\n== check 1: P against lane dstarts's rows of the same draws\n")
TT <- rbind(TA[!TA$id %in% TC$id, c("id", "k", "K", "H_gap", "H_reach")],
            TC[, c("id", "k", "K", "H_gap", "H_reach")])
m <- merge(P[, c("id", "k", "K", "H_gap", "H_reach")], TT,
           by = c("id", "k", "K"), suffixes = c("", ".ds"))
dg <- abs(num(m$H_gap) - num(m$H_gap.ds))
same <- (is.na(dg) & is.na(num(m$H_gap)) == is.na(num(m$H_gap.ds))) |
  (!is.na(dg) & dg <= 1e-6) |
  (is.infinite(num(m$H_gap)) & num(m$H_gap) == num(m$H_gap.ds))
cat("rows in both:", nrow(m), "| H_gap within 1e-6:", sum(same),
    "| H_reach equal:", sum(m$H_reach == m$H_reach.ds), "\n")
if (any(!same)) print(m[!same, ][seq_len(min(10, sum(!same))), ])
cat("\n== check 2: the flat test at 0.88.0's point, this lane against lane dcert\n")
f6 <- function(e) { e <- num(e); !is.na(e) & e >= -1e-6 & e < 1e-6 }
P16 <- P[P$K == "16", ]
md <- merge(P16[, c("key", "emr_pkg")], D[, c("key", "eig_min_rel")], by = "key")
cat("draws in both:", nrow(md), "| flat6 equal:",
    sum(f6(md$emr_pkg) == f6(md$eig_min_rel)), "| flat6 here:",
    sum(f6(md$emr_pkg)), "| flat6 dcert:", sum(f6(md$eig_min_rel)), "\n")
if (any(f6(md$emr_pkg) != f6(md$eig_min_rel)))
  print(md[f6(md$emr_pkg) != f6(md$eig_min_rel), ])

# ------------------------------------------------------------ the SE run
cat("\n== the SE analysis that 0.88.0 skips after a convergence warning (dev/dsynth-se.R)\n")
S$atmax <- grepl("^(CORRECT-QUIET|CORRECT-WARNED|SE-WRONG)", S$base_outcome)
S$expl <- ifelse(is.na(S$se_explained), "", S$se_explained)
Sx <- S[S$atmax, ]
Sx$base_se_wrong <- grepl("^SE-WRONG", Sx$base_outcome)
cat("at-maximum draws:", nrow(Sx), "in", length(unique(Sx$id)), "cases;",
    "reported SEs reproduce the baseline's SE verdict on",
    sum(lg(Sx$pkg_se_wrong) == Sx$base_se_wrong), "\n")
tabse <- aggregate(list(draws = rep(1, nrow(Sx))),
  by = list(id = Sx$id, kind = Sx$kind, switch = Sx$expl == "convergence",
            base = Sx$base_outcome, analysis_se_wrong = lg(Sx$an_se_wrong)),
  FUN = sum)
tabse <- tabse[order(tabse$kind, tabse$id), ]
print(tabse, row.names = FALSE)
sw <- Sx[Sx$expl == "convergence" & Sx$kind == "DEFECT", ]
cat("DEFECT at-max draws with the switch:", nrow(sw), "; SE-WRONG in 0.88.0:",
    sum(sw$base_se_wrong), "; of those right under the analysis:",
    sum(sw$base_se_wrong & !lg(sw$an_se_wrong)), "(cases:",
    paste(unique(sw$id[sw$base_se_wrong & !lg(sw$an_se_wrong)]), collapse = ","),
    "); right in 0.88.0 and wrong under the analysis:",
    sum(!sw$base_se_wrong & lg(sw$an_se_wrong)), "\n")
cat("keys scored on those draws (an_n):\n")
print(tapply(num(sw$an_n), sw$id, max))
cat("lost reasons of the analysis on switched SE-WRONG draws (first draw of each case):\n")
for (i in unique(sw$id)) {
  x <- sw[sw$id == i & sw$base_se_wrong, ]
  if (nrow(x)) cat(" ", i, ":", x$an_lost[1], "| lost wrong:",
                   x$an_lost_wrong[1], "| finite wrong:", x$an_finite_wrong[1],
                   "| se_rel:", signif(num(x$an_se_rel[1]), 3), "\n")
}
ns <- Sx[Sx$expl != "convergence", ]
cat("at-max draws without the switch:", nrow(ns), "; verdict differs between",
    "the reported SEs and the analysis:",
    sum(lg(ns$pkg_se_wrong) != lg(ns$an_se_wrong)), "(cases:",
    paste(unique(ns$id[lg(ns$pkg_se_wrong) != lg(ns$an_se_wrong)]), collapse = ","),
    ")\n")
write.table(tabse, "dev/design-d089/dsynth-se.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE)

# ------------------------------------------------------------------ arms
tier <- setNames(Tr$tier, Tr$id)
gated <- function(id) tier[id] %in% c("T3", "U")
gated3 <- function(id) tier[id] %in% "T3"
cent <- c("d-alias-slope-cor", "d-nl-pole-reslope", "d-slope-bnd-prop",
          "d-slope-facyear", "d-slope-smooth-flat")
conv_cls <- c("frmtmb_conv_code", "frmtmb_conv_gradient",
              "frmtmb_conv_gradient_nonfinite")
Bi <- B[match(P16$key, B$key), ]
stopifnot(identical(Bi$key, P16$key))
upgrade <- function(o, flag) {
  o <- ifelse(flag & grepl("-SILENT$", o), sub("-SILENT$", "-WARNED", o), o)
  ifelse(flag & o == "CORRECT-QUIET", "CORRECT-WARNED", o)
}
other_warn <- vapply(strsplit(ifelse(is.na(Bi$wcls), "", Bi$wcls), ";"),
                     function(w) any(nzchar(w) & !w %in% conv_cls), NA)
Di <- D[match(P16$key, D$key), ]
cat("\n== dcert rows for the sampled draws:", sum(!is.na(Di$key)), "of", nrow(P16), "\n")

arm_C <- function(Pk) upgrade(Bi$outcome, f6(Pk$emr_pkg))
arm_S <- function(Pk, replace_conv = FALSE) {
  # a refusal of the model or input check stays a refusal
  moved <- lg(Pk$moved) & !lg(Pk$pkg_error)
  dis <- lg(Pk$disagree)
  fl <- f6(Pk$emr_H)
  bw <- lg(Bi$warned)
  if (replace_conv) bw <- ifelse(dis, bw, other_warn)
  o <- Bi$outcome
  # not moved: the baseline's value and SE class, warned by the rule
  w0 <- bw | dis | fl
  base_core <- sub("-(WARNED|SILENT|QUIET)$", "", o)
  o_nm <- ifelse(base_core %in% c("SHORT", "SE-WRONG"),
                 paste0(base_core, ifelse(w0, "-WARNED", "-SILENT")),
          ifelse(base_core == "CORRECT",
                 paste0("CORRECT-", ifelse(w0, "WARNED", "QUIET")), o))
  # moved: scored on R_gap (user's tape)
  rg <- num(Pk$R_gap)
  w1 <- dis | fl
  ro <- Pk$R_outcome
  o_m <- ifelse(grepl("^CORRECT", ro),
                paste0("CORRECT-SEU-", ifelse(w1, "WARNED", "QUIET")),
         ifelse(grepl("^SHORT", ro),
                paste0("SHORT-", ifelse(w1, "WARNED", "SILENT")), ro))
  ifelse(moved, o_m, o_nm)
}
arm_W3 <- function() {
  g <- num(Di$ss3w_gain)
  mv <- !is.na(g) & g > 1e-3
  newf <- num(Di$fn_fit) - g
  reached <- mv & !lg(Bi$no_max) & is.finite(newf - num(Bi$fn_ref_k)) &
    (newf - num(Bi$fn_ref_k)) <= 1e-3
  oc <- upgrade(Bi$outcome, f6(P16$emr_pkg))
  beaten <- mv & is.finite(newf - num(Bi$fn_ref_k)) &
    (newf - num(Bi$fn_ref_k)) < -1e-4
  ifelse(beaten, "REF-BEATEN", ifelse(mv & reached, "CORRECT-SEU-WARNED",
         ifelse(mv, "SHORT-WARNED", oc)))
}
arms <- list(B0 = Bi$outcome, C = arm_C(P16))
for (kk in c(4, 8, 16)) {
  Pk <- P[P$K == as.character(kk), ]
  Pk <- Pk[match(P16$key, Pk$key), ]
  s <- arm_S(Pk); sr <- arm_S(Pk, TRUE); cc <- arm_C(Pk)
  g <- gated(P16$id)
  arms[[paste0("S", kk)]] <- s
  arms[[paste0("S", kk, "_r")]] <- sr
  arms[[paste0("G", kk)]] <- ifelse(g, s, cc)
  arms[[paste0("G", kk, "_r")]] <- ifelse(g, sr, cc)
  arms[[paste0("T", kk)]] <- ifelse(gated3(P16$id), s, cc)
}
arms$W3 <- ifelse(gated(P16$id), arm_W3(), arms$C)
lev <- c("CORRECT-QUIET", "CORRECT-SEU-QUIET", "CORRECT-WARNED",
         "CORRECT-SEU-WARNED", "CORRECT-REFUSED", "SHORT-WARNED",
         "SHORT-SILENT", "SE-WRONG-WARNED", "SE-WRONG-SILENT",
         "WRONG-REFUSED-RIGHTLY", "REF-BEATEN", "UNSCORED")
summ <- function(sel, label) {
  out <- do.call(rbind, lapply(names(arms), function(an) {
    o <- factor(arms[[an]][sel], levels = lev)
    tb <- table(o)
    stopifnot(sum(tb) == sum(sel))
    data.frame(sample = label, arm = an, t(as.integer(tb)),
               silent_wrong = sum(arms[[an]][sel] %in% c("SHORT-SILENT", "SE-WRONG-SILENT")),
               draws = sum(sel), check.names = FALSE)
  }))
  names(out)[3:(2 + length(lev))] <- lev
  out
}
kind <- P16$kind
res <- rbind(summ(kind == "DEFECT", "DEFECT draws 0-4"),
             summ(kind == "DEFECT" & !P16$id %in% cent,
                  "DEFECT draws 0-4 without the 5 centered-reference cases"),
             summ(kind == "NOREPRO", "NOREPRO draw 0"),
             summ(kind == "CONTROL", "CONTROL draw 0"))
cat("\n== predicted outcomes by arm (draws)\n")
op <- options(width = 250)
print(res, row.names = FALSE)
write.table(res, "dev/design-d089/dsynth-arms.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE)

cat("\n== CONTROL draws not CORRECT-QUIET (or CORRECT-SEU-QUIET), by arm\n")
for (an in names(arms)) {
  s <- kind == "CONTROL" & !arms[[an]] %in% c("CORRECT-QUIET", "CORRECT-SEU-QUIET")
  if (any(s)) cat(sprintf("%-7s %d: %s\n", an, sum(s),
    paste(paste0(P16$id[s], "=", arms[[an]][s]), collapse = ", ")))
  else cat(sprintf("%-7s 0\n", an))
}
cat("\n== CONTROL draws where H_16 moves the point (by > 1e-3 on the user's tape)\n")
mvc <- kind == "CONTROL" & lg(P16$moved)
print(P16[mvc, c("id", "pkg_outcome", "R_outcome", "R_gap", "pkg_gap",
                 "H_reach", "maxabs_H", "key_maxabs_H")], row.names = FALSE)

# per DEFECT case
cat("\n== DEFECT cases: draws (of 5) per arm reaching the maximum (CORRECT-*), and silent wrong\n")
dsel <- kind == "DEFECT"
ids <- sort(unique(P16$id[dsel]))
pc <- do.call(rbind, lapply(ids, function(i) {
  s <- dsel & P16$id == i
  x <- data.frame(id = i, tier = tier[i], centered = i %in% cent,
                  draws = sum(s), stringsAsFactors = FALSE)
  for (an in c("B0", "C", "S4", "S8", "S16", "S16_r", "G4", "G8", "G16", "G16_r",
               "T4", "T8", "T16", "W3")) {
    x[[paste0(an, "_ok")]] <- sum(grepl("^CORRECT", arms[[an]][s]) &
                                    arms[[an]][s] != "CORRECT-REFUSED")
    x[[paste0(an, "_sil")]] <- sum(arms[[an]][s] %in% c("SHORT-SILENT", "SE-WRONG-SILENT"))
  }
  x
}))
print(pc, row.names = FALSE)
write.table(pc, "dev/design-d089/dsynth-cases.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE)
scored <- pc$id[!vapply(pc$id, function(i) all(arms$B0[dsel & P16$id == i] == "UNSCORED"), NA)]
for (an in c("B0", "C", "S4", "S8", "S16", "G4", "G8", "G16", "T4", "T8", "T16", "W3")) {
  okc <- pc[[paste0(an, "_ok")]] == pc$draws
  cat(sprintf("%-4s cases reaching the maximum on every sampled draw: %d of %d scored; with a silent wrong draw: %d\n",
              an, sum(okc & pc$id %in% scored), length(scored),
              sum(pc[[paste0(an, "_sil")]] > 0)))
}

# ----------------------------------------------------------------- cost
cat("\n== cost on CONTROL draw 0 (seconds over 0.88.0 frm() of the same draw, same process)\n")
pk <- num(P16$pkg_sec)
hp <- num(P16$hsec_pkg); hp[is.na(hp)] <- 0
cost <- list()
for (kk in c(4, 8, 16)) {
  Pk <- P[P$K == as.character(kk), ]; Pk <- Pk[match(P16$key, Pk$key), ]
  hh <- num(Pk$hsec_H); hh[is.na(hh) | !lg(Pk$moved)] <- 0
  extra_S <- num(Pk$H_sec) - pk + hp + hh
  cost[[paste0("S", kk)]] <- extra_S
  cost[[paste0("G", kk)]] <- ifelse(gated(P16$id), extra_S, hp)
  cost[[paste0("T", kk)]] <- ifelse(gated3(P16$id), extra_S, hp)
}
cost$C <- hp
wsec <- num(Di$ss3w_sec); wsec[is.na(wsec)] <- 0
dsec <- num(Di$fit_sec) + num(Di$post_sec)
cs <- kind == "CONTROL"
ct <- do.call(rbind, lapply(names(cost), function(an) {
  r <- (pk[cs] + cost[[an]][cs]) / pk[cs]
  data.frame(arm = an, draws = sum(cs),
             summed = sum(pk[cs] + cost[[an]][cs]) / sum(pk[cs]),
             median = median(r), q1 = quantile(r, 0.25), q3 = quantile(r, 0.75),
             max = max(r), gated_draws = sum(cs & gated(P16$id)),
             row.names = NULL)
}))
# W3: dcert's own seconds (its ss3w and Hessian over its frm() + summary())
rw <- ifelse(gated(P16$id), (dsec + wsec + num(Di$h_sec)) / dsec,
             (dsec + num(Di$h_sec)) / dsec)
ct <- rbind(ct, data.frame(arm = "W3 (dcert's timing)", draws = sum(cs),
  summed = sum((dsec + ifelse(gated(P16$id), wsec, 0) + num(Di$h_sec))[cs]) / sum(dsec[cs]),
  median = median(rw[cs]), q1 = quantile(rw[cs], 0.25), q3 = quantile(rw[cs], 0.75),
  max = max(rw[cs]), gated_draws = sum(cs & gated(P16$id)), row.names = NULL))
print(ct, row.names = FALSE, digits = 3)
cat("timing control, second frm() over first (pkg_sec_ratio), CONTROL draws: median",
    signif(median(num(P16$pkg_sec_ratio[cs])), 3), "q1", signif(quantile(num(P16$pkg_sec_ratio[cs]), 0.25), 3),
    "q3", signif(quantile(num(P16$pkg_sec_ratio[cs]), 0.75), 3), "\n")
cat("summed 0.88.0 frm() seconds on the CONTROL sample:", signif(sum(pk[cs]), 4),
    "; on its gated (T3, U) draws:", signif(sum(pk[cs & gated(P16$id)]), 4), "\n")
gsel <- cs & gated(P16$id)
cat("gated CONTROL draws, H_16 cost over frm(): summed",
    signif(sum(num(P16$H_sec[gsel]) + hp[gsel]) / sum(pk[gsel]), 3), "median",
    signif(median((num(P16$H_sec[gsel]) + hp[gsel]) / pk[gsel]), 3), "\n")
write.table(ct, "dev/design-d089/dsynth-cost.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE)

# ------------------------------------------------- agreement and flat test
cat("\n== H_16 draws short of the maximum with every point agreeing (silent under S16)\n")
s16 <- arms$S16
print(data.frame(id = P16$id, k = P16$k, arm = s16, R_gap = signif(num(P16$R_gap), 3),
                 reach = P16$H_reach, emr_H = signif(num(P16$emr_H), 3))[
  s16 %in% c("SHORT-SILENT", "SE-WRONG-SILENT"), ], row.names = FALSE)
cat("\n== what the flat test adds on DEFECT draws (arm C against B0)\n")
print(table(B0 = arms$B0[dsel], C = arms$C[dsel]))
cat("\n== a guard on moved ends: H_16 draws that move (not refused), by S16 outcome,",
    "with the curvature at the new point\n")
mv16 <- lg(P16$moved) & !lg(P16$pkg_error)
gd <- data.frame(id = P16$id[mv16], kind = P16$kind[mv16], S16 = arms$S16[mv16],
                 emr_H = num(P16$emr_H[mv16]), eigabs_H = num(P16$eigabs_H[mv16]),
                 maxabs_H = num(P16$maxabs_H[mv16]))
ag <- do.call(rbind, lapply(split(gd, paste(gd$id, gd$S16)), function(x)
  data.frame(id = x$id[1], kind = x$kind[1], S16 = x$S16[1], draws = nrow(x),
             emr_min = signif(min(x$emr_H), 3), emr_max = signif(max(x$emr_H), 3),
             eigabs_min = signif(min(x$eigabs_H), 3),
             maxabs_max = signif(max(x$maxabs_H), 3))))
print(ag[order(ag$kind, ag$id), ], row.names = FALSE)
cat("moved draws reaching the maximum with emr_H < -1e-6 (a 'no negative",
    "curvature' guard would refuse them):",
    sum(grepl("^CORRECT", gd$S16) & !is.na(gd$emr_H) & gd$emr_H < -1e-6), "of",
    sum(grepl("^CORRECT", gd$S16)), "\n")
gsel3 <- cs & gated3(P16$id)
cat("T3-gated CONTROL draws:", sum(gsel3), "; summed 0.88.0 seconds on them:",
    signif(sum(pk[gsel3]), 4), "\n")
cat("\n== H_k cost on every sampled draw of a T3 or U case, any kind (the cost a gated fit pays)\n")
for (tt in c("T3", "U")) for (kk in c(4, 8, 16)) {
  Pk <- P[P$K == as.character(kk), ]; Pk <- Pk[match(P16$key, Pk$key), ]
  s <- tier[P16$id] %in% tt & !lg(P16$pkg_error) & is.finite(num(P16$pkg_sec))
  r <- (num(Pk$H_sec[s]) + hp[s]) / pk[s]
  cat(sprintf("%s k=%2d: draws %3d (cases %2d; CONTROL draws %2d) | summed %.3g | median %.3g (q1 %.3g, q3 %.3g, max %.3g)\n",
              tt, kk, sum(s), length(unique(P16$id[s])), sum(s & kind == "CONTROL"),
              sum(num(Pk$H_sec[s]) + hp[s]) / sum(pk[s]), median(r),
              quantile(r, 0.25), quantile(r, 0.75), max(r)))
}
cat("\nDSYNTH JOIN DONE\n")
options(op)
cat("\n== transitions B0 -> T16 (DEFECT draws 0-4 and NOREPRO draw 0)\n")
sel <- kind %in% c("DEFECT", "NOREPRO")
print(table(B0 = arms$B0[sel], T16 = arms$T16[sel]))
cat("draws CORRECT-QUIET under B0 and WARNED under T16:\n")
w <- sel & arms$B0 == "CORRECT-QUIET" & arms$T16 != "CORRECT-QUIET"
print(data.frame(id = P16$id[w], k = P16$k[w], T16 = arms$T16[w],
                 disagree = P16$disagree[w], emr_pkg = signif(num(P16$emr_pkg[w]), 3)))
cat("\nDSYNTH JOIN TRANSITIONS DONE\n")
