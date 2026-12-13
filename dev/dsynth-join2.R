# Lane dsynth (design round d089), punch list: the design arms again, on
# the computed gate (item 1) with the moved points scored by route B
# (item 2). No fit.  From the worktree root:  Rscript dev/dsynth-join2.R
# Log: stdout (dev/dsynth-join2.log). Writes dev/design-d089/
# dsynth-arms2.tsv, dsynth-cases2.tsv, dsynth-cost2.tsv. The first
# version (dev/dsynth-join.R, gate = lane dcert's tier label, moved points
# not SE-scored) stays as the record the review read.
#
# Inputs, besides dev/dsynth-join.R's (whose checks and SE block run
# first, unchanged, by sourcing its lines up to its arms section):
#   G   dev/design-d089/dsynth-gate.tsv (dev/dsynth-gate.R): the gate, a
#       rule on the model's spec; the reference tape of each case
#   U   dev/dsynth-out/seu/*.tsv (dev/dsynth-seu.R): at every point the
#       gated start check moves to at k = 16, route A (sdreport at the
#       point) and route B (frm() started at the point: its value, SEs
#       and warnings, scored by fc_classify()), and route B's seconds
#       over frm()'s (B_over_frm, same process)
#   TM  dev/dsynth-out/timing/*.tsv (dev/dsynth-timing.R): interleaved
#       timing on the 34 gated controls, with a control frm()/frm()
#
# Arms (rules on measured rows):
#   B0     0.88.0.
#   C      0.88.0 plus the flat test at its point.
#   Gk     the start check at k on gated models (the gate of G); C on
#          the others. A point is moved when the best of the k ends is
#          more than 1e-3 below frm()'s value (not on a refused fit).
#          k = 16: a moved point is refit by route B and scored on value
#          and SEs as run.R scores a draw; warned by route B's own
#          warnings, by disagreement of the k + 1 points, or by the flat
#          test at the moved point. Where route B stops with an optimizer
#          error, the design reports frm()'s own fit, warned (its
#          baseline outcome made WARNED). Where route B could not run
#          (the case passes its own start: d-nl-ridge-weakprior),
#          NOT-RUN. k = 4, 8: route B was not run at their points, so a
#          moved point at the maximum is CORRECT-SEU-* (SEs not scored).
#   G16_ode  G16 with the gate_all rule (ODE bodies of frmtmb.ode gated too).
#   G16_t3   G16 with the gate_T3only rule (T4 families not gated).
#   G16_seu  G16 with the moved points not SE-scored (the first
#          version's rule), for comparison.
#   Gk_r   Gk, but where the k + 1 points agree 0.88.0's convergence
#          classes are not counted (option B3).
#   L16    the first version's arm: gate = lane dcert's tier T3 (the
#          corpus label), moved points not SE-scored.
#   REV16  the reviewer's check: gate = L16's plus the 4 T2 slope DEFECT
#          cases and the 18 controls whose id matches -rs-|slope|orthodont
#          (dev/dsynth-rev-recompute.R), moved points not SE-scored.
#   S16    the start check on every fit, moved points not SE-scored.
#   W3     lane dcert's ss3w on gated models, C on the others.
src <- readLines("dev/dsynth-join.R")
cut <- grep("^# -+ arms$", src)[1] - 1
eval(parse(text = src[seq_len(cut)]))
cat("\n================ dsynth-join2: the computed gate and route B\n")
Gt <- rd("dev/design-d089/dsynth-gate.tsv")
U <- rdall("dev/dsynth-out/seu"); U$key <- key(U)
TM <- rdall("dev/dsynth-out/timing")
gate <- setNames(lg(Gt$gate), Gt$id)
gate_all <- setNames(lg(Gt$gate_all), Gt$id)
gate3 <- setNames(lg(Gt$gate_T3only), Gt$id)
tier <- setNames(Tr$tier, Tr$id)
cent <- Gt$id[Gt$ref_tape %in% "centered"]
cat("centered-reference cases (meta tape):", length(cent), ":",
    paste(cent, collapse = ", "), "\n")
conv_cls <- c("frmtmb_conv_code", "frmtmb_conv_gradient",
              "frmtmb_conv_gradient_nonfinite")
Bi <- B[match(P16$key, B$key), ]
stopifnot(identical(Bi$key, P16$key))
Di <- D[match(P16$key, D$key), ]
upgrade <- function(o, flag) {
  o <- ifelse(flag & grepl("-SILENT$", o), sub("-SILENT$", "-WARNED", o), o)
  ifelse(flag & o == "CORRECT-QUIET", "CORRECT-WARNED", o)
}
other_warn <- vapply(strsplit(ifelse(is.na(Bi$wcls), "", Bi$wcls), ";"),
                     function(w) any(nzchar(w) & !w %in% conv_cls), NA)
kind <- P16$kind
gP <- gate[P16$id]
Pk_of <- function(kk) { Pk <- P[P$K == as.character(kk), ]
  Pk[match(P16$key, Pk$key), ] }
arm_C <- f <- function() upgrade(Bi$outcome, f6(P16$emr_pkg))
# the start check, moved points per `route`: "seu" (not SE-scored) or "B"
arm_S <- function(Pk, route = "seu", replace_conv = FALSE) {
  moved <- lg(Pk$moved) & !lg(Pk$pkg_error)
  dis <- lg(Pk$disagree); fl <- f6(Pk$emr_H)
  bw <- lg(Bi$warned)
  if (replace_conv) bw <- ifelse(dis, bw, other_warn)
  o <- Bi$outcome
  core <- sub("-(WARNED|SILENT|QUIET)$", "", o)
  w0 <- bw | dis | fl
  o_nm <- ifelse(core %in% c("SHORT", "SE-WRONG"),
                 paste0(core, ifelse(w0, "-WARNED", "-SILENT")),
          ifelse(core == "CORRECT", paste0("CORRECT-", ifelse(w0, "WARNED", "QUIET")), o))
  w1 <- dis | fl
  ro <- Pk$R_outcome
  o_seu <- ifelse(grepl("^CORRECT", ro), paste0("CORRECT-SEU-", ifelse(w1, "WARNED", "QUIET")),
           ifelse(grepl("^SHORT", ro), paste0("SHORT-", ifelse(w1, "WARNED", "SILENT")), ro))
  if (route == "B") {
    Ui <- U[match(P16$key, U$key), ]
    need <- moved & gP
    if (any(need & is.na(Ui$key))) stop("route B rows missing: ",
      paste(P16$key[need & is.na(Ui$key)], collapse = ","))
    bo <- Ui$B_outcome
    notrun <- !is.na(bo) & bo == "ERROR" & grepl("multiple actual", Ui$B_note)
    bfail <- !is.na(bo) & bo == "ERROR" & !notrun
    bw2 <- !is.na(Ui$B_wcls) & nzchar(Ui$B_wcls)
    if (replace_conv) bw2 <- ifelse(dis, bw2, vapply(strsplit(ifelse(is.na(Ui$B_wcls), "",
      Ui$B_wcls), ";"), function(w) any(nzchar(w) & !w %in% conv_cls), NA))
    bcore <- sub("-(WARNED|SILENT|QUIET)$", "", ifelse(is.na(bo), "", bo))
    wB <- bw2 | dis | fl
    o_B <- ifelse(notrun, "NOT-RUN", ifelse(bfail, upgrade(o, TRUE),
           ifelse(bcore %in% c("SHORT", "SE-WRONG", "CORRECT"),
                  paste0(bcore, ifelse(wB, "-WARNED", ifelse(bcore == "CORRECT", "-QUIET", "-SILENT"))),
                  bo)))
    o_seu <- o_B
  }
  ifelse(moved, o_seu, o_nm)
}
lab3 <- tier[P16$id] %in% "T3"
rsl <- grep("-rs-|slope|orthodont", unique(P16$id[kind == "CONTROL"]), value = TRUE)
rev_gate <- lab3 | P16$id %in% c(rsl, "d-alias-slope-cor", "d-cs-slope-corlim",
                                 "d-gau1e5-sdzero", "d-slope-corclamp-short")
arms <- list(B0 = Bi$outcome, C = arm_C())
for (kk in c(4, 8)) {
  Pk <- Pk_of(kk)
  arms[[paste0("G", kk)]] <- ifelse(gP, arm_S(Pk), arms$C)
  arms[[paste0("G", kk, "_r")]] <- ifelse(gP, arm_S(Pk, replace_conv = TRUE), arms$C)
}
P16k <- Pk_of(16)
arms$G16 <- ifelse(gP, arm_S(P16k, "B"), arms$C)
arms$G16_r <- ifelse(gP, arm_S(P16k, "B", TRUE), arms$C)
arms$G16_seu <- ifelse(gP, arm_S(P16k), arms$C)
gA <- gate_all[P16$id]; g3 <- gate3[P16$id]
arms$G16_ode <- ifelse(gA, arm_S(P16k, "B"), arms$C)
arms$G16_t3 <- ifelse(g3, arm_S(P16k, "B"), arms$C)
arms$L16 <- ifelse(lab3, arm_S(P16k), arms$C)
arms$REV16 <- ifelse(rev_gate, arm_S(P16k), arms$C)
arms$S16 <- arm_S(P16k)
g <- num(Di$ss3w_gain); mv <- !is.na(g) & g > 1e-3
newf <- num(Di$fn_fit) - g; dref <- newf - num(Bi$fn_ref_k)
w3 <- ifelse(mv & is.finite(dref) & dref < -1e-4, "REF-BEATEN",
      ifelse(mv & !lg(Bi$no_max) & is.finite(dref) & dref <= 1e-3, "CORRECT-SEU-WARNED",
      ifelse(mv, "SHORT-WARNED", arms$C)))
arms$W3 <- ifelse(gP, w3, arms$C)
lev <- c("CORRECT-QUIET", "CORRECT-SEU-QUIET", "CORRECT-WARNED",
         "CORRECT-SEU-WARNED", "CORRECT-REFUSED", "SHORT-WARNED",
         "SHORT-SILENT", "SE-WRONG-WARNED", "SE-WRONG-SILENT",
         "WRONG-REFUSED-RIGHTLY", "REF-BEATEN", "NOT-RUN", "UNSCORED")
summ <- function(sel, label) {
  do.call(rbind, lapply(names(arms), function(an) {
    a <- arms[[an]][sel]
    if (!all(a %in% lev)) stop("unknown outcome in ", an, ": ",
                               paste(setdiff(a, lev), collapse = ","))
    tb <- table(factor(a, levels = lev))
    x <- data.frame(sample = label, arm = an, t(as.integer(tb)), check.names = FALSE)
    names(x)[3:(2 + length(lev))] <- lev
    x$max_se <- sum(a %in% c("CORRECT-QUIET", "CORRECT-WARNED"))
    x$max_value <- sum(grepl("^CORRECT|^SE-WRONG", a) & a != "CORRECT-REFUSED")
    x$silent_wrong <- sum(a %in% c("SHORT-SILENT", "SE-WRONG-SILENT"))
    x$draws <- sum(sel)
    x
  }))
}
res <- rbind(summ(kind == "DEFECT", "DEFECT draws 0-4"),
             summ(kind == "DEFECT" & !P16$id %in% cent,
                  "DEFECT draws 0-4 without the centered-reference cases"),
             summ(kind == "NOREPRO", "NOREPRO draw 0"),
             summ(kind == "CONTROL", "CONTROL draw 0"))
op <- options(width = 250)
cat("\n== predicted outcomes by arm (draws); max_se = CORRECT-QUIET + CORRECT-WARNED (value and SE right);",
    "max_value = every draw at the maximum in value (CORRECT-* and SE-WRONG-*, not refused)\n")
print(res, row.names = FALSE)
write.table(res, "dev/design-d089/dsynth-arms2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n== check: the reviewer's numbers (arm REV16, DEFECT): at the maximum (CORRECT-*, SEU counted)",
    sum(grepl("^CORRECT", arms$REV16[kind == "DEFECT"]) & arms$REV16[kind == "DEFECT"] != "CORRECT-REFUSED"),
    "| silent", sum(arms$REV16[kind == "DEFECT"] %in% c("SHORT-SILENT", "SE-WRONG-SILENT")),
    "| controls quiet", sum(arms$REV16[kind == "CONTROL"] %in% c("CORRECT-QUIET", "CORRECT-SEU-QUIET")),
    "of", sum(kind == "CONTROL"), "\n")
cat("== the same count for L16 (first version) and G16_seu (computed gate):",
    sum(grepl("^CORRECT", arms$L16[kind == "DEFECT"]) & arms$L16[kind == "DEFECT"] != "CORRECT-REFUSED"),
    sum(grepl("^CORRECT", arms$G16_seu[kind == "DEFECT"]) & arms$G16_seu[kind == "DEFECT"] != "CORRECT-REFUSED"), "\n")

cat("\n== CONTROL draws not quiet, by arm\n")
for (an in names(arms)) {
  s <- kind == "CONTROL" & !arms[[an]] %in% c("CORRECT-QUIET", "CORRECT-SEU-QUIET")
  cat(sprintf("%-8s %d %s\n", an, sum(s), paste(paste0(P16$id[s], "=", arms[[an]][s]), collapse = ", ")))
}

# ----------------------------------------------------- route A and B
cat("\n== route A and route B at the gated moved points (k = 16)\n")
mvG <- gP & lg(P16k$moved) & !lg(P16k$pkg_error)
Um <- U[match(P16$key[mvG], U$key), ]
cat("moved gated draws:", sum(mvG), "| route rows:", sum(!is.na(Um$key)),
    "| gap_m equals the policy's H_gap within 1e-6:",
    sum(abs(num(Um$gap_m) - num(P16k$H_gap[mvG])) <= 1e-6, na.rm = TRUE), "\n")
atmax <- grepl("^CORRECT", P16k$R_outcome[mvG])
cat("moved to the maximum in value:", sum(atmax), "\n")
cat("route A SE-wrong:", sum(lg(Um$A_wrong[atmax])), "of", sum(atmax),
    "| pdHess FALSE:", sum(Um$A_pdHess[atmax] %in% "FALSE"), "\n")
cat("route B outcome on those:\n"); print(table(Um$B_outcome[atmax]))
cat("route B not run or failed (all moved draws):\n")
print(Um[Um$B_outcome %in% "ERROR", c("id", "k", "base")], row.names = FALSE)
cat("route B warnings on draws at the maximum:\n")
print(table(Um$id[atmax], ifelse(is.na(Um$B_wcls[atmax]), "", Um$B_wcls[atmax])))
cat("route B seconds over frm() (same process), moved gated draws: median",
    signif(median(num(Um$B_over_frm), na.rm = TRUE), 3), "q1",
    signif(quantile(num(Um$B_over_frm), 0.25, na.rm = TRUE), 3), "q3",
    signif(quantile(num(Um$B_over_frm), 0.75, na.rm = TRUE), 3), "max",
    signif(max(num(Um$B_over_frm), na.rm = TRUE), 3), "\n")

# ------------------------------------------------------------- per case
dsel <- kind == "DEFECT"
ids <- sort(unique(P16$id[dsel]))
show <- c("B0", "C", "G4", "G16", "S16", "W3")
pc <- do.call(rbind, lapply(ids, function(i) {
  s <- dsel & P16$id == i
  x <- data.frame(id = i, gate = gate[i], centered = i %in% cent,
                  draws = sum(s), stringsAsFactors = FALSE)
  for (an in show) {
    a <- arms[[an]][s]
    x[[paste0(an, "_ok")]] <- sum(a %in% c("CORRECT-QUIET", "CORRECT-WARNED",
                                           "CORRECT-SEU-QUIET", "CORRECT-SEU-WARNED"))
    x[[paste0(an, "_sil")]] <- sum(a %in% c("SHORT-SILENT", "SE-WRONG-SILENT"))
  }
  x
}))
write.table(pc, "dev/design-d089/dsynth-cases2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
scored <- pc$id[!vapply(pc$id, function(i) all(arms$B0[dsel & P16$id == i] == "UNSCORED"), NA)]
for (an in show) cat(sprintf("%-4s cases at the maximum on every sampled draw: %d of %d scored; with a silent draw: %d\n",
  an, sum(pc[[paste0(an, "_ok")]] == pc$draws & pc$id %in% scored), length(scored),
  sum(pc[[paste0(an, "_sil")]] > 0)))

# ---------------------------------------------------------------- cost
pk <- num(P16$pkg_sec)
hp <- num(P16$hsec_pkg); hp[is.na(hp)] <- 0
Ui <- U[match(P16$key, U$key), ]
costk <- function(kk, gsel, routeB = FALSE) {
  Pk <- Pk_of(kk)
  hh <- num(Pk$hsec_H); hh[is.na(hh) | !lg(Pk$moved)] <- 0
  ex <- num(Pk$H_sec) - pk + hp + hh
  if (routeB) { rb <- num(Ui$B_over_frm) * pk
    rb[is.na(rb) | !(lg(Pk$moved) & !lg(Pk$pkg_error))] <- 0; ex <- ex + rb }
  ifelse(gsel, ex, hp)
}
cs <- kind == "CONTROL"
cr <- function(ex, s, lab) { r <- (pk[s] + ex[s]) / pk[s]
  data.frame(arm = lab, draws = sum(s), summed = sum(pk[s] + ex[s]) / sum(pk[s]),
             median = median(r), q1 = quantile(r, 0.25), q3 = quantile(r, 0.75),
             max = max(r), row.names = NULL) }
ct <- rbind(cr(hp, cs, "C"),
            cr(costk(4, gP), cs, "G4"), cr(costk(8, gP), cs, "G8"),
            cr(costk(16, gP, TRUE), cs, "G16"),
            cr(costk(16, gA, TRUE), cs, "G16_ode"),
            cr(costk(16, g3, TRUE), cs, "G16_t3"),
            cr(costk(16, lab3), cs, "L16"), cr(costk(16, rev_gate), cs, "REV16"),
            cr(costk(16, rep(TRUE, nrow(P16))), cs, "S16"))
# W3 on lane dcert's own timing (its ss3w and Hessian over its frm() +
# summary() of the same draw), gated by the computed rule
wsec <- num(Di$ss3w_sec); wsec[is.na(wsec)] <- 0
dsec <- num(Di$fit_sec) + num(Di$post_sec); hsec <- num(Di$h_sec)
okd <- cs & is.finite(dsec) & is.finite(hsec)
rw <- (dsec + ifelse(gP, wsec, 0) + hsec) / dsec
ct <- rbind(ct, data.frame(arm = "W3", draws = sum(okd),
  summed = sum((dsec + ifelse(gP, wsec, 0) + hsec)[okd]) / sum(dsec[okd]),
  median = median(rw[okd]), q1 = quantile(rw[okd], 0.25), q3 = quantile(rw[okd], 0.75),
  max = max(rw[okd]), row.names = NULL))
gsel <- gP & !lg(P16$pkg_error) & is.finite(pk)
ct <- rbind(ct, cr(costk(4, gP), gsel, "G4 on gated draws (all kinds)"),
            cr(costk(8, gP), gsel, "G8 on gated draws (all kinds)"),
            cr(costk(16, gP), gsel, "G16 without route B, gated draws"),
            cr(costk(16, gP, TRUE), gsel, "G16 with route B, gated draws"),
            cr(costk(16, gP, TRUE), gsel & cs, "G16 with route B, gated CONTROL draws"))
cat("\n== cost ([POL] seconds over 0.88.0's frm() of the same draw; route B by its measured ratio)\n")
print(ct, row.names = FALSE, digits = 3)
cat("gated draws:", sum(gsel), "(CONTROL", sum(gsel & cs), ") | moved among them:",
    sum(gsel & lg(P16k$moved)), "\n")
cat("\n== interleaved timing on the gated controls (dev/dsynth-timing.R)\n")
tsum <- function(sel, lab) {
  tc <- num(TM$control[sel]); tcs <- num(TM$cost_starts[sel]); tcf <- num(TM$cost_flat[sel])
  fa <- pmin(num(TM$frm_a[sel]), num(TM$frm_b[sel]))
  cat(lab, ": controls", sum(sel), "| timing control frm_a/frm_b: median", signif(median(tc), 3),
      "min", signif(min(tc), 3), "max", signif(max(tc), 3), "\n")
  cat("  start check (frm + 16 starts + flat Hessian) over frm: median", signif(median(tcs), 3),
      "q1", signif(quantile(tcs, 0.25), 3), "q3", signif(quantile(tcs, 0.75), 3),
      "max", signif(max(tcs), 3), "| summed", signif(sum(fa * tcs) / sum(fa), 3), "\n")
  cat("  flat test alone over frm: median", signif(median(tcf), 3), "| summed",
      signif(sum(fa * tcf) / sum(fa), 3), "\n")
}
tsum(TM$id %in% names(gate)[gate], "recommended gate")
tsum(rep(TRUE, nrow(TM)), "gate_all (with the ODE bodies)")
mt <- match(P16$id, TM$id)
pol_ratio <- (num(Pk_of(16)$H_sec) + hp) / pk
cat("the same gated controls in [POL] (draw 0): median", signif(median(pol_ratio[cs & gP]), 3),
    "| summed", signif(sum((num(Pk_of(16)$H_sec) + hp)[cs & gP]) / sum(pk[cs & gP]), 3), "\n")
tim <- ifelse(cs & gP, pk * num(TM$cost_starts[mt]), pk + hp)
cat("all 151 controls with the timing run's ratio on the gated ones (weights: [POL] frm seconds): summed",
    signif(sum(tim[cs]) / sum(pk[cs]), 3), "| median", signif(median((tim / pk)[cs]), 3), "\n")
write.table(ct, "dev/design-d089/dsynth-cost2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ------------------------------------- agreement on right fits (item 4)
cat("\n== gated draws that 0.88.0 scores CORRECT-QUIET, and G16 on them\n")
rq <- gP & Bi$outcome == "CORRECT-QUIET"
print(data.frame(kind = kind[rq], id = P16$id[rq], k = P16$k[rq], G16 = arms$G16[rq],
                 reach = P16k$H_reach[rq], centered = P16$id[rq] %in% cent)[arms$G16[rq] != "CORRECT-QUIET", ],
      row.names = FALSE)
cat("right-quiet gated draws:", sum(rq), "(CONTROL", sum(rq & cs), ", NOREPRO",
    sum(rq & kind == "NOREPRO"), ", DEFECT", sum(rq & dsel), ") | warned under G16:",
    sum(rq & arms$G16 != "CORRECT-QUIET"), "\n")
cat("gated DEFECT draws with no warning under G16:", sum(dsel & gP & arms$G16 %in%
    c("CORRECT-QUIET", "SHORT-SILENT", "SE-WRONG-SILENT")), "| of which at the maximum:",
    sum(dsel & gP & arms$G16 == "CORRECT-QUIET"), "| short:",
    sum(dsel & gP & arms$G16 == "SHORT-SILENT"), "\n")

# ------------------------------------- exposure of the start check (item 5)
cat("\n== moved gated draws: REF-BEATEN and the largest |parameter| at the moved point\n")
mx <- num(P16k$maxabs_H)
print(aggregate(list(draws = rep(1, sum(mvG)), maxabs = mx[mvG]),
                by = list(id = P16$id[mvG], G16 = arms$G16[mvG]),
                FUN = function(v) if (length(v) && all(v == 1)) sum(v) else signif(max(v), 3)),
      row.names = FALSE)
cat("REF-BEATEN among the", sum(gsel), "gated draws under G16:", sum(arms$G16[gsel] == "REF-BEATEN"), "\n")
# punch verification N2: an UNSCORED draw cannot show a REF-BEATEN end
unsc_g <- gsel & arms$G16 %in% c("UNSCORED", "NOT-RUN") & Bi$outcome == "UNSCORED"
cat("scored gated draws (G16 outcome not UNSCORED; baseline value settled):",
    sum(gsel & !unsc_g), "| UNSCORED gated draws:", sum(unsc_g),
    "| of them moved:", sum(unsc_g & lg(P16k$moved)),
    "(cases:", paste(unique(P16$id[unsc_g & lg(P16k$moved)]), collapse = ", "), ")",
    "| REF-BEATEN among the scored:", sum(arms$G16[gsel & !unsc_g] == "REF-BEATEN"), "\n")

cat("\n== transitions B0 -> G16 (DEFECT and NOREPRO)\n")
sel <- kind %in% c("DEFECT", "NOREPRO")
print(table(B0 = arms$B0[sel], G16 = arms$G16[sel]))
cat("\n== B3 at k = 4 and 16 (G_r against G, DEFECT silent)\n")
for (an in c("G4", "G4_r", "G16", "G16_r"))
  cat(an, sum(arms[[an]][dsel] %in% c("SHORT-SILENT", "SE-WRONG-SILENT")), "\n")
options(op)
cat("\nDSYNTH JOIN2 DONE\n")
