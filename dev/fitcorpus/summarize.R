# Writes the outcome tables of a run into <out-dir>/summary.md, as one
# marked block that is pasted verbatim into the record.
#   Rscript dev/fitcorpus/summarize.R <out-dir>
# Run from the worktree root. Every number comes from <out-dir>/results.tsv
# (and the references in dev/fitcorpus/data/refs for the route counts).
out <- commandArgs(TRUE)[1]
source("dev/fitcorpus/lib.R")
r <- fc_read_tsv(file.path(out, "results.tsv"))
num <- function(x) suppressWarnings(as.numeric(x))
r$gap <- num(r$gap)
r$fit_sec <- num(r$fit_sec)
r$trace_sec <- num(r$trace_sec)
r$core_sec <- num(r$core_sec)
r$warned <- r$warned %in% c("TRUE", TRUE)
oc <- fc_outcomes
lines <- character(0)
say <- function(...) lines <<- c(lines, paste0(...))
tab_md <- function(df) {
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  body <- apply(df, 1, function(x) paste0("| ", paste(x, collapse = " | "),
                                          " |"))
  c(hdr, sep, body)
}
count_by <- function(key, rows = r) {
  k <- rows[[key]]
  k[is.na(k) | !nzchar(k)] <- "(none)"
  m <- table(factor(k), factor(rows$outcome, levels = oc))
  m <- m[, colSums(m) > 0, drop = FALSE]
  df <- data.frame(group = rownames(m), as.data.frame.matrix(m),
                   check.names = FALSE, stringsAsFactors = FALSE)
  df$draws <- rowSums(m)
  names(df)[1] <- key
  df
}
# one outcome per case: the draws' majority, and whether draws differ
per_case <- do.call(rbind, lapply(split(r, r$id), function(x) {
  t <- table(x$outcome)
  data.frame(id = x$id[1], kind = x$kind[1], mechanism = x$mechanism[1],
             family_group = x$family_group[1], extension = x$extension[1],
             method = x$method[1], draws = nrow(x),
             majority = names(t)[which.max(t)],
             outcomes = paste(names(t), t, sep = "=", collapse = " "),
             unstable = length(t) > 1,
             gap_max = if (all(is.na(x$gap))) NA else max(x$gap, na.rm = TRUE),
             gap_min = if (all(is.na(x$gap))) NA else min(x$gap, na.rm = TRUE),
             warned_draws = sum(x$warned),
             fit_sec_med = stats::median(x$fit_sec, na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
fc_write_tsv(per_case, file.path(out, "per-case.tsv"))

say("<!-- BEGIN FITCORPUS SUMMARY (dev/fitcorpus/summarize.R ", out, ") -->")
say("")
say("Run: `", out, "`, frmtmb ", paste(unique(r$frmtmb), collapse = ", "),
    "; ", length(unique(r$id)), " cases, ", nrow(r), " draws (",
    sum(per_case$kind == "DEFECT"), " DEFECT, ",
    sum(per_case$kind == "CONTROL"), " CONTROL, ",
    sum(per_case$kind == "NOREPRO"), " NOREPRO cases: backlog items that",
    " do not reproduce on this library, run and reported apart).")
say("")
nd <- table(r$id)
few <- nd[nd < 20]
expect <- vapply(names(nd), function(i) {
  f <- file.path(fc_root(), "cases", paste0(i, ".R"))
  if (file.exists(f)) as.integer(fc_load_case(f)$draws) else NA_integer_
}, 0L)
say("- Draws: ", nrow(r), " rows against ", sum(expect, na.rm = TRUE),
    " the cases ask for",
    " (", sum(nd != expect, na.rm = TRUE), " cases short of their own count); ",
    "cases with fewer than 20 draws by their own setting: ",
    if (length(few)) paste0(names(few), " (", few, ")", collapse = ", ") else "none",
    ".")
say("")
say("### Outcomes by kind (draws)")
say("")
lines <- c(lines, tab_md(count_by("kind")))
say("")
say("### Outcomes by kind (cases, majority of draws)")
say("")
m <- table(per_case$kind, factor(per_case$majority, levels = oc))
m <- m[, colSums(m) > 0, drop = FALSE]
lines <- c(lines, tab_md(data.frame(kind = rownames(m),
                                    as.data.frame.matrix(m),
                                    check.names = FALSE)))
say("")
for (key in c("mechanism", "family_group", "extension", "method")) {
  say("### Outcomes by ", key, " (draws)")
  say("")
  lines <- c(lines, tab_md(count_by(key)))
  say("")
}

# defect questions
dr <- r[r$kind == "DEFECT", ]
dc <- per_case[per_case$kind == "DEFECT", ]
say("### Defect cases")
say("")
silent <- dc$id[grepl("SHORT-SILENT|SE-WRONG-SILENT", dc$outcomes)]
say("- Defect cases with at least one SHORT-SILENT or SE-WRONG-SILENT draw: ",
    length(silent), " of ", nrow(dc), " (majority silent: ",
    sum(dc$majority %in% c("SHORT-SILENT", "SE-WRONG-SILENT")), ").")
sg <- dr$gap[dr$outcome == "SHORT-SILENT"]
wg <- dr$gap[dr$outcome == "SHORT-WARNED"]
q <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) "none" else paste(
  sprintf("%.3g", stats::quantile(x, c(0, 0.25, 0.5, 0.75, 1))),
  collapse = " / ")
}
nfin <- function(x) sum(is.finite(x))
say("- Objective gap of SHORT-SILENT draws (min / q1 / median / q3 / max): ",
    q(sg), " (", nfin(sg), " draws with a finite gap of ", length(sg),
    "; a no-maximum draw's gap is to the case's stated supremum, NA ",
    "where it states none).")
say("- Objective gap of SHORT-WARNED draws: ", q(wg), " (", nfin(wg),
    " finite of ", length(wg), "; Inf where the fit's objective is not ",
    "finite).")
# a threshold that splits a case: gaps within a factor 2 of gap_short
near <- unique(r$id[is.finite(r$gap) & r$gap > fc_thr$gap_short / 2 &
                      r$gap < 2 * fc_thr$gap_short])
say("- Cases with a draw whose gap is within a factor 2 of gap_short (",
    fc_thr$gap_short, "): ", if (length(near)) paste(near, collapse = ", ")
    else "none", ".")
# a boundary verdict near its threshold: the move of a parameter called
# at its limit (or not) within a factor 2 of `reach`
bfiles <- file.path(fc_root(), "data", "refs",
                    paste0(unique(r$id), ".bnd.tsv"))
nb <- character(0)
for (bf in bfiles[file.exists(bfiles)]) {
  bt <- fc_read_tsv(bf)
  s <- abs(suppressWarnings(as.numeric(bt$shift_diff)))
  j <- which(is.finite(s) & s > fc_thr$reach / 2 & s < 2 * fc_thr$reach)
  if (length(j)) nb <- c(nb, sprintf("%s %s (move %.2g)", bt$id[j[1]],
                                     paste(bt$key[j], collapse = ", "),
                                     s[j[1]]))
}
say("- Cases with a boundary verdict whose move is within a factor 2 of ",
    "reach (", fc_thr$reach, "): ", if (length(nb)) paste(nb, collapse = "; ")
    else "none", ".")
say("")
lines <- c(lines, tab_md(dc[, c("id", "mechanism", "outcomes", "gap_min",
                                "gap_max")] |>
  transform(gap_min = sprintf("%.3g", gap_min),
            gap_max = sprintf("%.3g", gap_max))))
say("")
# what told the user: the warning classes of each defect case's warned
# draws, so a design sees whether a SHORT-WARNED fit was warned about its
# stop or only about something else
say("What warned on the defect cases' warned draws (classes, draws carrying each):")
say("")
told <- do.call(rbind, lapply(split(dr, dr$id), function(x) {
  w <- unlist(strsplit(x$wcls[x$warned], ";"))
  w <- w[!is.na(w) & nzchar(w)]
  t <- if (length(w)) sort(table(w), decreasing = TRUE) else NULL
  data.frame(id = x$id[1], warned_draws = sum(x$warned),
             classes = if (is.null(t)) "" else
               paste(names(t), t, sep = " ", collapse = "; "))
}))
lines <- c(lines, tab_md(told[told$warned_draws > 0, ]))
say("")
# silent failures by mechanism
sl <- dr[dr$outcome %in% c("SHORT-SILENT", "SE-WRONG-SILENT"), ]
if (nrow(sl)) {
  t <- table(sl$mechanism, sl$outcome)
  say("Silent failures by mechanism (draws; cases in parentheses):")
  say("")
  df <- data.frame(mechanism = rownames(t), as.data.frame.matrix(t),
                   cases = vapply(rownames(t), function(m)
                     length(unique(sl$id[sl$mechanism == m])), 0L),
                   check.names = FALSE)
  lines <- c(lines, tab_md(df))
  say("")
}
# the case the se_inf question was about, as the harness now scores it (a
# finite package SE where the reference's is infinite is se_finite_wrong)
al <- r[r$id == "d-alias-ri-reml", ]
if (nrow(al)) {
  tt <- table(al$outcome)
  say("- d-alias-ri-reml (both log sds unidentified by construction): ",
      paste(names(tt), tt, sep = "=", collapse = " "),
      "; SEs the fit reports finite where the reference's is infinite: ",
      paste(unique(al$se_finite_wrong), collapse = " | "), ".")
  say("")
}
# controls
cr <- r[r$kind == "CONTROL", ]
cc <- per_case[per_case$kind == "CONTROL", ]
scored <- cr[!cr$outcome %in% c("UNSCORED", "REF-BEATEN"), ]
alarm <- scored$outcome != "CORRECT-QUIET"
# raw: a policy warning (fc_thr$policy_classes) counted as a warning too
pol <- if (is.null(scored$policy_wcls)) rep(FALSE, nrow(scored)) else
  !is.na(scored$policy_wcls) & nzchar(scored$policy_wcls)
alarm_raw <- alarm | pol
say("### Control cases")
say("")
bt <- function(x, n) {
  if (!n) return("n = 0")
  ci <- stats::binom.test(x, n)$conf.int
  sprintf("%d of %d (%.4f; 95%% Clopper-Pearson %.4f to %.4f)", x, n, x / n,
          ci[1], ci[2])
}
say("- Scored control draws not CORRECT-QUIET: ", bt(sum(alarm), nrow(scored)),
    "; counting the policy class ", paste(fc_thr$policy_classes,
                                          collapse = ", "),
    " as a warning (raw): ", bt(sum(alarm_raw), nrow(scored)), ".")
ca <- vapply(split(alarm, scored$id), any, NA)
car <- vapply(split(alarm_raw, scored$id), any, NA)
say("- Scored control cases with any draw not CORRECT-QUIET: ",
    bt(sum(ca), length(ca)), "; raw: ", bt(sum(car), length(car)),
    ". The draws of one case are not independent, so the case count is ",
    "the one to read.")
say("- Control draws UNSCORED: ", sum(cr$outcome == "UNSCORED"), " of ",
    nrow(cr), " (", length(unique(cr$id[cr$outcome == "UNSCORED"])),
    " cases); REF-BEATEN: ", sum(cr$outcome == "REF-BEATEN"), " (",
    length(unique(cr$id[cr$outcome == "REF-BEATEN"])), " cases).")
wc <- unlist(strsplit(cr$wcls[cr$warned & cr$outcome != "UNSCORED"], ";"))
wc <- wc[!is.na(wc) & nzchar(wc)]
if (length(wc)) {
  t <- sort(table(wc), decreasing = TRUE)
  say("- Warning classes on scored control draws (draws carrying each): ",
      paste(names(t), t, sep = " ", collapse = "; "), ".")
}
say("")
lines <- c(lines, tab_md(cc[cc$majority != "CORRECT-QUIET" |
                              cc$unstable, c("id", "outcomes")]))
say("")
# the cases that do not reproduce, apart
nc <- per_case[per_case$kind == "NOREPRO", ]
if (nrow(nc)) {
  say("### NOREPRO cases (backlog items that do not reproduce on this library)")
  say("")
  lines <- c(lines, tab_md(nc[, c("id", "mechanism", "outcomes")]))
  say("")
}
# cost
say("### Cost (control draws with a fit)")
say("")
fs <- cr$fit_sec[cr$status == "fit"]
say("- frm() wall time, seconds (min / q1 / median / q3 / max): ", q(fs),
    " over ", length(fs), " draws.")
sh <- cr$trace_sec[cr$status == "fit"] / cr$fit_sec[cr$status == "fit"]
say("- Share of frm()'s time inside an outermost traced function: ", q(sh),
    ".")
c0 <- cr[cr$status == "fit" & cr$k == 0 & is.finite(cr$core_sec) &
           cr$core_sec > 0, ]
say("- frm() time over the core time (taping, one nlminb, sdreport) on draw ",
    "0: ", q(c0$fit_sec / c0$core_sec), " over ", nrow(c0), " cases.")
say("")
# stability
say("### Stability under ulp draws")
say("")
un <- per_case[per_case$unstable, ]
say("- Cases whose draws take more than one outcome: ", nrow(un), " of ",
    nrow(per_case), " (", sum(un$kind == "DEFECT"), " DEFECT, ",
    sum(un$kind == "CONTROL"), " CONTROL, ", sum(un$kind == "NOREPRO"),
    " NOREPRO).")
if (nrow(un)) lines <- c(lines, "", tab_md(un[, c("id", "kind", "outcomes")]))
rb <- r[r$ref_beaten %in% c("TRUE", TRUE), ]
say("")
say("- Draws below their reference by more than ref_beaten: ", nrow(rb),
    if (nrow(rb)) paste0(" (", paste(unique(rb$id), collapse = ", "), ")"))
say("")
say("<!-- END FITCORPUS SUMMARY -->")
writeLines(lines, file.path(out, "summary.md"))
cat(lines, sep = "\n")
