# Lane dcert (design round d089), phase 1b, items 6 and 7: joins the probe
# rows (dev/dcert-probe.R, via dev/dcert-probe-driver.sh) to the corpus
# baseline's outcomes, and scores
#   - the unclassed warnings and messages, by raise site (item 6: what the
#     text adds to the baseline's classes),
#   - the SE check's tier, deferral, se_explained and lost reasons,
#   - the candidate evidence tests (item 7): true and false alarms with
#     95% Clopper-Pearson intervals, and cost against the fit's own time.
#
# Run from the worktree root:  Rscript dev/dcert-tests.R
# Reads dev/dcert-1b/probe/*.tsv, the corpus baseline (read-only) and
#       dev/design-d089/dcert-unclassed.tsv.
# Writes dev/design-d089/dcert-candidate-tests.tsv,
#        dev/design-d089/dcert-join-unclassed.tsv,
#        dev/dcert-out/tests-summary.txt (pasted into the findings).

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
root <- normalizePath(".", winslash = "/")
od <- file.path(root, "dev", "dcert-out")
rd <- function(f) utils::read.delim(f, quote = "", stringsAsFactors = FALSE,
                                    na.strings = "NA", comment.char = "")
bf <- paste0("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/",
             "data/baseline-088.tsv")
b <- rd(bf)
pf <- Sys.glob(file.path(root, "dev", "dcert-1b", "probe", "*.tsv"))
P <- do.call(rbind, lapply(pf, function(f) {
  x <- rd(f)
  x[] <- lapply(x, as.character)
  x
}))
num <- function(x) suppressWarnings(as.numeric(x))
`%|%` <- function(a, b) ifelse(is.na(a), b, a)
P$k <- as.integer(P$k)
key <- function(id, k) paste(id, k)
m <- match(key(P$id, P$k), key(b$id, b$k))
P$outcome <- b$outcome[m]
P$mechanism <- b$mechanism[m]
P$base_fn <- num(b$fn_fit[m])
# the draw's reference value; where the baseline has none (a case whose
# parameter layout differs from its reference), the fit's value minus its gap
P$base_fnref <- ifelse(is.finite(num(b$fn_ref_k[m])), num(b$fn_ref_k[m]),
                       num(b$fn_fit[m]) - num(b$gap[m]))
P$fnref_from_gap <- !is.finite(num(b$fn_ref_k[m])) & is.finite(P$base_fnref)
P$gap_tape <- b$gap_tape[m]
P$base_fit_sec <- num(b$fit_sec[m])
P$base_post_sec <- num(b$post_sec[m])
P$same_fit <- is.finite(num(P$fn_fit)) & is.finite(P$base_fn) &
  abs(num(P$fn_fit) - P$base_fn) <= 1e-6 * pmax(1, abs(P$base_fn))
P$truth <- ifelse(P$outcome %in% c("SHORT-WARNED", "SHORT-SILENT",
                                   "SE-WRONG-WARNED", "SE-WRONG-SILENT"),
                  "wrong",
           ifelse(P$outcome %in% c("CORRECT-QUIET", "CORRECT-WARNED"),
                  "right", "other"))
P$wk <- ifelse(grepl("^SHORT", P$outcome), "short",
        ifelse(grepl("^SE-WRONG", P$outcome), "se", ""))
P$silent <- grepl("SILENT", P$outcome)

cp <- function(x, n) if (n == 0) c(NA, NA) else
  as.numeric(stats::binom.test(x, n)$conf.int)
fmt <- function(x, n) {
  ci <- cp(x, n)
  sprintf("%d/%d (%.3f; %.3f-%.3f)", x, n, if (n) x / n else NA, ci[1], ci[2])
}

# cohorts: scored draws with a returned fit, whose probe refit is the
# baseline's fit (same objective)
ok <- P$status == "fit" & P$truth %in% c("right", "wrong")
coh <- list(
  wrong = ok & P$kind == "DEFECT" & P$truth == "wrong",
  short = ok & P$kind == "DEFECT" & P$wk == "short",
  se = ok & P$kind == "DEFECT" & P$wk == "se",
  silent = ok & P$kind == "DEFECT" & P$truth == "wrong" & P$silent,
  defect_right = ok & P$kind == "DEFECT" & P$truth == "right",
  control = ok & P$kind == "CONTROL",
  norepro = ok & P$kind == "NOREPRO")
ncoh <- vapply(coh, sum, 0L)

# ---- candidate tests -----------------------------------------------------
tol <- 1e-3
emr <- num(P$eig_min_rel)
tests <- list(
  ss3 = num(P$ss3_gain) > tol,
  ss3_one_start = num(P$ss3_gain1) > tol,
  ss3w = num(P$ss3w_gain) > tol,
  ss0 = num(P$ss0_gain) > tol,
  g_raw = num(P$g_raw) > tol,
  g_opt = num(P$g_opt) > tol,
  nd = num(P$nd) > tol,
  eig_neg = emr < -1e-6,
  eig_flat = emr >= -1e-6 & emr < 1e-9,
  eig_any = emr < 1e-9,
  # the scaled eigenvalue read at the corpus's route-B flat threshold
  # (1e-6) instead of 1e-9 (phase 1b review)
  eig_flat6 = emr >= -1e-6 & emr < 1e-6,
  # NOT a test: the reference's own rule and threshold at the fit's
  # point, which on an SE-WRONG draw is the reference point; it restates
  # the label (phase 1b review), kept only as "agreement with the
  # reference rule" and in no combination
  se2_reference_rule = num(P$se2_mismatch_lost) > 0 | num(P$se2_rel) > 0.05)
# absolute curvature in the optimizer's coordinates (dev/dcert-probe-abs.R)
af <- Sys.glob(file.path(root, "dev", "dcert-1b", "probe-abs", "*.tsv"))
A <- if (length(af)) do.call(rbind, lapply(af, function(f) {
  x <- rd(f); x[] <- lapply(x, as.character); x
})) else NULL
ma <- if (!is.null(A)) match(key(P$id, P$k), key(A$id, as.integer(A$k)))
P$hdiag_min <- if (!is.null(A)) num(A$hdiag_min[ma]) else NA
P$hdiag_min_key <- if (!is.null(A)) A$hdiag_min_key[ma] else NA
P$eig_abs_min <- if (!is.null(A)) num(A$eig_abs_min[ma]) else NA
P$abs_h_sec <- if (!is.null(A)) num(A$h_sec[ma]) else NA
P$abs_same <- if (!is.null(A)) {
  is.finite(num(A$fn_fit[ma])) & is.finite(num(P$fn_fit)) &
    abs(num(A$fn_fit[ma]) - num(P$fn_fit)) <= 1e-6 * pmax(1, abs(num(P$fn_fit)))
} else NA
tests$abs_flat = P$hdiag_min < 1e-6 | P$eig_abs_min < 1e-6
tests$ss_any = tests$ss3 | tests$ss3w | tests$ss0
tests$hessian = tests$nd | tests$eig_any
tests$all = tests$ss_any | tests$hessian | tests$g_opt
tests$all_flat6 = tests$all | tests$eig_flat6
tests$all_abs = tests$all | tests$abs_flat
cost_of <- list(
  ss3 = "ss3_sec", ss3_one_start = "ss3_sec", ss3w = "ss3w_sec",
  ss0 = "ss0_sec", g_raw = "g_sec", g_opt = "g_sec",
  nd = c("g_sec", "h_sec"), eig_neg = "h_sec", eig_flat = "h_sec",
  eig_any = "h_sec", eig_flat6 = "h_sec", se2_reference_rule = "h_sec",
  abs_flat = "abs_h_sec",
  ss_any = c("ss3_sec", "ss3w_sec", "ss0_sec"),
  hessian = c("g_sec", "h_sec"),
  all = c("ss3_sec", "ss3w_sec", "ss0_sec", "g_sec", "h_sec"),
  all_flat6 = c("ss3_sec", "ss3w_sec", "ss0_sec", "g_sec", "h_sec"),
  all_abs = c("ss3_sec", "ss3w_sec", "ss0_sec", "g_sec", "h_sec"))
base_t <- num(P$fit_sec) + num(P$post_sec)
warned_now <- nzchar(P$wcls_all %|% "") | nzchar(P$post_wcls %|% "")
TT <- do.call(rbind, lapply(names(tests), function(tn) {
  x <- tests[[tn]] %in% TRUE
  cs <- rowSums(sapply(cost_of[[tn]], function(cc) num(P[[cc]])))
  if (tn == "ss3_one_start") cs <- num(P$ss3_sec) / 3
  rel <- cs / base_t
  rel_c <- rel[coh$control]
  case_hit <- function(mask) {
    ids <- unique(P$id[mask])
    sum(vapply(ids, function(i) any(x[mask & P$id == i]), NA))
  }
  data.frame(
    test = tn,
    wrong = fmt(sum(x & coh$wrong), ncoh[["wrong"]]),
    short = fmt(sum(x & coh$short), ncoh[["short"]]),
    se_wrong = fmt(sum(x & coh$se), ncoh[["se"]]),
    silent = fmt(sum(x & coh$silent), ncoh[["silent"]]),
    silent_cases_hit = paste0(case_hit(coh$silent), "/",
                              length(unique(P$id[coh$silent]))),
    wrong_cases_hit = paste0(case_hit(coh$wrong), "/",
                             length(unique(P$id[coh$wrong]))),
    false_defect_right = fmt(sum(x & coh$defect_right), ncoh[["defect_right"]]),
    false_control = fmt(sum(x & coh$control), ncoh[["control"]]),
    control_cases_hit = paste0(case_hit(coh$control), "/",
                               length(unique(P$id[coh$control]))),
    cost_rel_median_control = signif(stats::median(rel_c, na.rm = TRUE), 3),
    cost_rel_q90_control = signif(stats::quantile(rel_c, 0.9, na.rm = TRUE),
                                  3),
    cost_rel_max_control = signif(max(rel_c, na.rm = TRUE), 3),
    cost_rel_median_defect = signif(stats::median(rel[coh$wrong],
                                                  na.rm = TRUE), 3),
    stringsAsFactors = FALSE)
}))
utils::write.table(TT, file.path(root, "dev", "design-d089",
                                 "dcert-candidate-tests.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- unclassed conditions, by site -----------------------------------------
U <- rd(file.path(root, "dev", "design-d089", "dcert-unclassed.tsv"))
# the first string literal of each site's call: what its message starts
# with or contains
lit <- regmatches(U$text, regexpr('"[^"]{12,}"', U$text))
U$lit <- NA_character_
U$lit[regexpr('"[^"]{12,}"', U$text) > 0] <- substr(gsub('"', "", lit), 1, 30)
split_txt <- function(t) {
  t[is.na(t)] <- ""
  strsplit(t, " || ", fixed = TRUE)
}
cond <- function(cls, txt) {
  cl <- strsplit(ifelse(is.na(cls), "", cls), ";", fixed = TRUE)
  tx <- split_txt(txt)
  mapply(function(a, b) {
    if (!length(a)) return(character(0))
    b <- rep_len(c(b, ""), length(a))
    b[a %in% c("frmtmb_warning", "frmtmb_message")]
  }, cl, tx, SIMPLIFY = FALSE)
}
ucond <- mapply(c, cond(P$wcls_all, P$wtxt), cond(P$mcls_all, P$mtxt),
                cond(P$post_wcls, P$post_wtxt), cond(P$post_mcls, P$post_mtxt),
                SIMPLIFY = FALSE)
# A message is built by the function that raises it or by a helper it
# calls (the lost-SE warning's text is se_lost_message()'s, raised by
# re_check_act()), so its opening words are looked up in every source
# line of core and the extensions, longest fragment first; the site is the
# function whose code holds them.
src_files <- c(Sys.glob(file.path(root, "R", "*.R")),
               Sys.glob(file.path(root, "extensions", "*", "R", "*.R")))
src <- do.call(rbind, lapply(src_files, function(f) {
  x <- readLines(f, warn = FALSE)
  fn_at <- cummax(ifelse(grepl("^[A-Za-z_.][A-Za-z0-9_.]* <- function", x),
                         seq_along(x), 0L))
  data.frame(file = sub(paste0(root, "/"), "", f, fixed = TRUE),
             line = seq_along(x), text = x,
             fn = ifelse(fn_at > 0, sub(" <- function.*$", "", x[pmax(fn_at, 1)]),
                         ""), stringsAsFactors = FALSE)
}))
site_cache <- new.env()
# two texts whose opening words have more than one builder, by hand:
# ald_se_report()'s text is raised with its class (frmtmb_ald_no_se), so an
# unclassed "Standard errors are not available" is se_lost_message()'s,
# raised by re_check_act(); the observation-level text is built at
# R/fit.R:3926 (check_re_structure()) and raised by re_check_act()
by_hand_sites <- c(
  "^Standard errors are not available for" =
    "R/se-check.R:5086 se_lost_message (raised by re_check_act)",
  "gives every observation its own random effect" =
    "R/fit.R:3926 check_re_structure (raised by re_check_act)")
site_of <- function(t) {
  t <- trimws(t)
  for (p in names(by_hand_sites)) {
    if (grepl(p, t)) return(by_hand_sites[[p]])
  }
  for (n in c(30L, 22L, 15L)) {
    fr <- substr(t, 1, n)
    hit <- which(grepl(fr, src$text, fixed = TRUE))
    if (length(hit)) {
      h <- hit[1]
      return(paste0(src$file[h], ":", src$line[h], " ", src$fn[h]))
    }
  }
  paste0("unmatched: ", substr(t, 1, 60))
}
us <- lapply(ucond, function(ts) unique(vapply(ts, site_of, "")))
all_sites <- sort(unique(unlist(us)))
UJ <- do.call(rbind, lapply(all_sites, function(s) {
  f <- vapply(us, function(z) s %in% z, NA)
  data.frame(site = s,
             group = {
               fnm <- sub("^.* ", "", s)
               g <- U$group[U$top == fnm]
               if (length(g)) g[1] else
                 "(the text's builder; raised by another function)"
             },
             wrong = fmt(sum(f & coh$wrong), ncoh[["wrong"]]),
             silent_wrong_note = sum(f & coh$silent),
             defect_right = fmt(sum(f & coh$defect_right),
                                ncoh[["defect_right"]]),
             control = fmt(sum(f & coh$control), ncoh[["control"]]),
             cases = paste(unique(P$id[f]), collapse = ";"),
             stringsAsFactors = FALSE)
}))
utils::write.table(UJ, file.path(root, "dev", "design-d089",
                                 "dcert-join-unclassed.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- the SE check's state --------------------------------------------------
tierlab <- ifelse(is.na(P$se_tier), "none (no analysis kept)",
                  paste0("tier ", P$se_tier))
reasons <- lapply(P$se_lost_reasons, function(s) {
  if (is.na(s) || !nzchar(s)) return(character(0))
  unique(sub("^.*:", "", strsplit(s, ";", fixed = TRUE)[[1]]))
})

sink(file.path(od, "tests-summary.txt"))
cat("probe files:", length(pf), " rows:", nrow(P), "\n")
cat("rows by kind x status:\n"); print(table(P$kind, P$status))
cat("rows matched to a baseline row:", sum(!is.na(m)), "; same objective as",
    "the baseline fit (1e-6 relative):", sum(P$same_fit, na.rm = TRUE),
    "; differ:", sum(!P$same_fit & P$status == "fit", na.rm = TRUE), "\n")
dif <- P$status == "fit" & !P$same_fit
if (any(dif)) {
  cat("  draws whose refit differs from the baseline's:\n")
  print(utils::head(P[dif, c("id", "k", "fn_fit", "base_fn")], 30),
        row.names = FALSE)
}
cat("absolute-curvature rows (dev/dcert-probe-abs.R) joined:",
    sum(!is.na(P$hdiag_min) & ok), "of", sum(ok), "scored draws with a fit;",
    "same objective as the probe refit:", sum(P$abs_same %in% TRUE & ok), "
")
cat("cohorts (draws):", paste(names(ncoh), ncoh, sep = "=", collapse = ", "),
    "\n")
cat("control sample: draws 0 to 4 of each CONTROL case;",
    length(unique(P$id[coh$control])), "cases\n")
cat("\ncandidate tests (alarm rule in dev/dcert-probe.R): true alarms on",
    "wrong DEFECT draws, false alarms on right DEFECT and CONTROL draws;",
    "cost = test seconds over frm() + summary() seconds of the same draw\n")
print(TT, row.names = FALSE, right = FALSE)
cat("\nwhat each test adds to the conditions the fit raised (any warning,",
    "incl. unclassed): wrong draws with NO warning that the test catches\n")
for (tn in names(tests)) {
  x <- tests[[tn]] %in% TRUE
  cat(sprintf("  %-14s %s\n", tn,
              fmt(sum(x & coh$wrong & !warned_now), sum(coh$wrong & !warned_now))))
}
cat("\nSE check state by cohort (draws):\n")
for (cn in c("wrong", "short", "se", "silent", "defect_right", "control")) {
  cat(" ", cn, ": tier:", paste(names(table(tierlab[coh[[cn]]])),
                                table(tierlab[coh[[cn]]]), sep = "=",
                                collapse = ", "),
      "| deferred at frm():", sum(P$se_deferred[coh[[cn]]] == "TRUE",
                                  na.rm = TRUE),
      "| se_explained:", paste(names(table(P$se_explained[coh[[cn]]])),
                               table(P$se_explained[coh[[cn]]]), sep = "=",
                               collapse = ", "), "\n")
}
cat("\nlost-SE reasons by cohort (draws carrying each reason):\n")
allr <- sort(unique(unlist(reasons)))
for (r in allr) {
  f <- vapply(reasons, function(z) r %in% z, NA)
  cat(sprintf("  %-12s wrong %s | se_wrong %d | control %s\n", r,
              fmt(sum(f & coh$wrong), ncoh[["wrong"]]), sum(f & coh$se),
              fmt(sum(f & coh$control), ncoh[["control"]])))
}
cat("\nunclassed conditions by site (draws):\n")
print(UJ[, c("site", "group", "wrong", "silent_wrong_note", "defect_right",
             "control")], row.names = FALSE, right = FALSE)
cat("\noptimizer code not 0 with no warning, by cohort and conv_classes:\n")
cz <- num(P$conv) != 0 & !warned_now & ok
print(table(P$kind[cz], P$conv_classes[cz] %|% "", useNA = "ifany"))
cat("  their messages:\n")
print(table(P$mcls_all[cz] %|% ""))
# per wrong DEFECT case: how many of its wrong draws each test flags
cat("\nper DEFECT case with wrong draws: draws flagged by each test (of the",
    "case's wrong draws); W = warned by the package now\n")
show <- c("ss3", "ss3w", "ss0", "g_opt", "nd", "eig_any", "eig_flat6",
          "abs_flat", "all")
ids <- unique(P$id[coh$wrong])
pc <- do.call(rbind, lapply(ids, function(i) {
  s <- coh$wrong & P$id == i
  c(id = i, mech = substr(P$mechanism[s][1], 1, 28), n = sum(s),
    W = sum(warned_now[s]), silent = sum(P$silent[s]),
    vapply(show, function(tn) sum(tests[[tn]][s] %in% TRUE), 0))
}))
print(as.data.frame(pc), row.names = FALSE, right = FALSE)
cat("\nCONTROL draws each test flags (false alarms), by case:\n")
for (tn in c("ss3w", "g_opt", "eig_any", "eig_flat6", "abs_flat",
            "se2_reference_rule")) {
  s <- coh$control & tests[[tn]] %in% TRUE
  tt <- table(P$id[s])
  cat(sprintf("  %-8s %s\n", tn, paste(names(tt), tt, sep = "=",
                                       collapse = "; ")))
}
cat("\nsilent wrong draws (no warning now): their Newton decrement and",
    "smallest scaled eigenvalue\n")
s <- coh$silent
cat("  nd: max", signif(max(num(P$nd[s]), na.rm = TRUE), 3), "; eig_min_rel:",
    "min", signif(min(emr[s], na.rm = TRUE), 3), "; g_opt: median",
    signif(stats::median(num(P$g_opt[s]), na.rm = TRUE), 3), ", max",
    signif(max(num(P$g_opt[s]), na.rm = TRUE), 3), "\n")
cat("\nper silent case (draws): scaled eigenvalue, absolute curvature in",
    "the optimizer's coordinates, gradient\n")
for (i in unique(P$id[s])) {
  si <- s & P$id == i
  cat(sprintf("  %-22s n %2d | eig_min_rel %.2g to %.2g | hdiag_min %.2g to %.2g (%s) | eig_abs_min %.2g to %.2g | g_opt %.2g to %.2g | abs draws matched %d\n",
              i, sum(si), min(emr[si]), max(emr[si]),
              min(P$hdiag_min[si]), max(P$hdiag_min[si]),
              paste(unique(P$hdiag_min_key[si]), collapse = ","),
              min(P$eig_abs_min[si]), max(P$eig_abs_min[si]),
              min(num(P$g_opt[si])), max(num(P$g_opt[si])),
              sum(P$abs_same[si] %in% TRUE)))
}
# per draw, what one fit's restarts get: each hit's best value against
# the draw's reference value (baseline fn_ref_k, on the user's tape)
cat("\nrestarts per draw on silent wrong draws: hits, and of the hits how",
    "many reached the reference (best restart value within 1e-3 of the",
    "draw's fn_ref_k) or only a higher point still short\n")
reach <- function(gain) {
  v <- num(P$fn_fit) - num(gain)
  v - P$base_fnref
}
for (tn in c("ss3", "ss3w")) {
  g <- if (tn == "ss3") P$ss3_gain else P$ss3w_gain
  rr <- reach(g)
  hit <- tests[[tn]] %in% TRUE
  cat(sprintf("  %-5s silent draws hit %s; of the hits, reached %d, still short %d, reference not on the user tape %d\n",
              tn, fmt(sum(hit & s), sum(s)),
              sum(hit & s & is.finite(rr) & rr <= 1e-3),
              sum(hit & s & is.finite(rr) & rr > 1e-3),
              sum(hit & s & !is.finite(rr))))
  for (i in unique(P$id[s])) {
    si <- s & P$id == i
    if (!any(hit & si)) {
      cat(sprintf("      %-22s 0/%d\n", i, sum(si)))
      next
    }
    cat(sprintf("      %-22s %d/%d; reached %d, still short %d (residual %.3g to %.3g)\n",
                i, sum(hit & si), sum(si),
                sum(hit & si & is.finite(rr) & rr <= 1e-3),
                sum(hit & si & is.finite(rr) & rr > 1e-3),
                min(rr[hit & si]), max(rr[hit & si])))
  }
}
cat("\npolicy class: frmtmb_ald_no_se on control draws of the baseline:",
    sum(grepl("frmtmb_ald_no_se", b$policy_wcls) & b$kind == "CONTROL"),
    "of", sum(b$kind == "CONTROL"), "\n")
sink()
cat(readLines(file.path(od, "tests-summary.txt")), sep = "\n")
cat("DONE tests\n")
