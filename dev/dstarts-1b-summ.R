# Lane dstarts, phase 1b: the tables of the join, the decide runs and the
# policy runs, from <out-dir>/{join,decide,policy}/*.tsv and the corpus
# baseline. Writes <out-dir>/summary.md (pasted into
# dev/dstarts-findings.md as a marked block) and per-path and per-case
# tables under <out-dir>.
#   Rscript dev/dstarts-1b-summ.R <out-dir>
a <- commandArgs(TRUE); out <- a[1]
source("dev/dstarts-1b-lib.R")
rd <- function(sub) {
  fs <- list.files(file.path(out, sub), "[.]tsv$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  x <- do.call(rbind, lapply(fs, function(f) {
    y <- fc_read_tsv(f); y[] <- lapply(y, as.character); y }))
  x
}
J <- rd("join"); D <- rd("decide"); Y <- rd("policy")
L <- character(0)
say <- function(...) L <<- c(L, paste0(...))
tab_md <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
good <- c("CORRECT-QUIET", "CORRECT-WARNED", "CORRECT-REFUSED")
bad <- c("SHORT-WARNED", "SHORT-SILENT", "SE-WRONG-WARNED", "SE-WRONG-SILENT")

# ------------------------------------------------------------------ join
say("### Join: the run")
say("")
J$k <- as.integer(J$k)
say("- Draws run: ", nrow(J), " of ", nrow(base_rows), " in the baseline; cases ",
    length(unique(J$id)), ".")
same <- J$outcome == J$base_outcome
say("- Outcome equal to the baseline's on the same draw: ", sum(same, na.rm = TRUE),
    " of ", nrow(J), ". Differing draws: ",
    if (any(!same, na.rm = TRUE)) paste(paste0(J$id[which(!same)], " k=",
      J$k[which(!same)], " ", J$base_outcome[which(!same)], "->",
      J$outcome[which(!same)]), collapse = "; ") else "none", ".")
fd <- suppressWarnings(abs(as.numeric(J$fn_diff)))
say("- |objective at the fit - baseline's| over draws with both: max ",
    format(max(fd, na.rm = TRUE), digits = 3), ", draws above 1e-8: ",
    sum(fd > 1e-8, na.rm = TRUE), ".")
say("")
parse_tr <- function(s) {
  if (is.na(s) || !nzchar(s)) return(NULL)
  p <- strsplit(strsplit(s, ";", fixed = TRUE)[[1]], "[=/]")
  data.frame(fn = vapply(p, `[`, "", 1),
             calls = as.integer(vapply(p, `[`, "", 2)),
             acted = as.integer(vapply(p, `[`, "", 3)),
             gain = as.numeric(vapply(p, `[`, "", 4)),
             sec = as.numeric(vapply(p, `[`, "", 5)), stringsAsFactors = FALSE)
}
T <- do.call(rbind, lapply(seq_len(nrow(J)), function(i) {
  t <- parse_tr(J$ds_trace[i]); if (is.null(t)) return(NULL)
  cbind(J[rep(i, nrow(t)), c("id", "kind", "k", "outcome", "fit_sec",
                             "value_settled")], t)
}))
T$fit_sec <- as.numeric(T$fit_sec)
fc_write_tsv(T, file.path(out, "join-long.tsv"))
say("### What the trace adds to the baseline's trace_calls")
say("")
pat <- fc_trace_pattern
pn <- short(ds_paths)
m <- grepl(pat, sub("^.*::", "", pn))
say("- The corpus traces names matching `", pat, "`. Of the 54 paths, ",
    sum(m), " match it and ", sum(!m), " do not: ",
    paste(pn[!m], collapse = ", "), ".")
say("- The corpus records calls and time. This trace also records, per call,",
    " whether the path ACTED (returned another point than it was given, or",
    " a path-specific signal; dev/dstarts-1b-lib.R) and the objective it",
    " gained, counts only calls inside the user's frm() (not summary(),",
    " diagnose() or the dry-run tape), and attributes each warning to the",
    " innermost path on the stack.")
say("")

say("### Join: per path (draws)")
say("")
say("Columns: `ran` draws where the path was called; `acted` draws where it",
    " acted (NA: the path records no act); among scored DEFECT and NOREPRO",
    " draws (value settled): `act_ok` acted and the draw is CORRECT-*;",
    " `act_bad` acted and the draw is SHORT-* or SE-WRONG-*; `miss` the draw",
    " is SHORT-* or SE-WRONG-* and the path did not act; control draws:",
    " `ctl_ran`, `ctl_act`, and `ctl_sec` the path's inclusive seconds summed",
    " over control draws (outermost calls) against `ctl_fit` all control",
    " frm() seconds.")
say("")
ctl_fit <- sum(as.numeric(J$fit_sec[J$kind == "CONTROL"]), na.rm = TRUE)
all_fns <- unique(c(short(c(ds_paths, ds_extra))))
rows <- lapply(all_fns, function(f) {
  t <- T[T$fn == f, ]
  dn <- J$kind != "CONTROL" & J$value_settled == "TRUE"
  key <- paste(J$id, J$k)
  tk <- paste(t$id, t$k)
  act <- tk[t$acted > 0]
  nd <- J[dn, ]
  nkey <- paste(nd$id, nd$k)
  gg <- ds_group[c(paste0("frmtmb::", f), f)]; gg <- gg[!is.na(gg)]
  data.frame(path = f, group = if (length(gg)) gg[[1]] else "",
             ran = nrow(t), ran_cases = length(unique(t$id)),
             acted = if (f %in% ds_na) "NA" else as.character(sum(t$acted > 0)),
             act_cases = if (f %in% ds_na) "NA" else
               as.character(length(unique(t$id[t$acted > 0]))),
             act_ok = sum(nkey %in% act & nd$outcome %in% good),
             act_bad = sum(nkey %in% act & nd$outcome %in% bad),
             miss = if (f %in% ds_na) "NA" else
               as.character(sum(!(nkey %in% act) & nd$outcome %in% bad)),
             ctl_ran = sum(t$kind == "CONTROL"),
             ctl_act = sum(t$kind == "CONTROL" & t$acted > 0),
             ctl_sec = format(sum(t$sec[t$kind == "CONTROL"], na.rm = TRUE),
                              digits = 3),
             stringsAsFactors = FALSE)
})
PT <- do.call(rbind, rows)
PT$group[is.na(PT$group)] <- ""
PT <- PT[order(PT$group, PT$path), ]
fc_write_tsv(PT, file.path(out, "join-per-path.tsv"))
L <- c(L, tab_md(PT))
say("")
say("Control frm() seconds over all control draws (ctl_fit): ",
    format(ctl_fit, digits = 4), ". Scored DEFECT and NOREPRO draws: ",
    sum(J$kind != "CONTROL" & J$value_settled == "TRUE"), "; of them SHORT-* or",
    " SE-WRONG-*: ", sum(J$kind != "CONTROL" & J$value_settled == "TRUE" &
                       J$outcome %in% bad), ".")
say("")
# per failing case: which paths acted on it
say("### Join: failing DEFECT cases and the paths that acted on them")
say("")
fail <- J[J$kind == "DEFECT" & J$outcome %in% bad, ]
fr <- lapply(split(fail, fail$id), function(x) {
  t <- T[T$id == x$id[1] & T$k %in% x$k & T$acted > 0, ]
  ran <- T[T$id == x$id[1] & T$k %in% x$k, ]
  data.frame(id = x$id[1], draws_failing = nrow(x),
             outcomes = paste(names(table(x$outcome)), table(x$outcome),
                              sep = "=", collapse = " "),
             acted = paste(sort(unique(t$fn)), collapse = ", "),
             stringsAsFactors = FALSE)
})
if (length(fr)) L <- c(L, tab_md(do.call(rbind, fr)))
say("")

# ---------------------------------------------------------------- decide
if (!is.null(D)) {
  say("### Decide runs (a path switched off)")
  say("")
  D$gap_on <- as.numeric(D$gap_on); D$gap_off <- as.numeric(D$gap_off)
  D$sec_on <- as.numeric(D$sec_on); D$sec_off <- as.numeric(D$sec_off)
  dg <- D$gap_off - D$gap_on
  D$effect <- ifelse(D$on %in% good & !(D$off %in% good), "decides",
              ifelse(!(D$on %in% good) & D$off %in% good, "hurts",
              ifelse(D$on == D$off & (is.na(dg) | abs(dg) <= 1e-3), "none",
              ifelse(is.finite(dg) & dg > 1e-3, "gains", ifelse(
                is.finite(dg) & dg < -1e-3, "loses", "changes")))))
  fc_write_tsv(D, file.path(out, "decide-all.tsv"))
  say("`decides`: on CORRECT-*, off not; `hurts`: the reverse; `gains`: same",
      " class, the path lowers the objective by more than 1e-3 (gap_off -",
      " gap_on > 1e-3); `loses`: the path raises it; `changes`: another",
      " change of outcome; `none`: same outcome, gaps within 1e-3. `on_off`",
      " is the median of frm() seconds on over off on that row's draws.")
  say("")
  sw <- lapply(split(D, D$switch), function(x) {
    f <- function(kk) { y <- x[if (kk == "CONTROL") x$kind == "CONTROL" else
      x$kind != "CONTROL", ]
      if (!nrow(y)) return("-")
      tb <- table(y$effect)
      paste(names(tb), tb, sep = "=", collapse = " ") }
    data.frame(switch = x$switch[1], runs = nrow(x),
               defect_noRepro = f("D"), control = f("CONTROL"),
               decides_cases = paste(unique(x$id[x$effect == "decides"]),
                                     collapse = ", "),
               on_off = format(stats::median(x$sec_on / x$sec_off,
                                             na.rm = TRUE), digits = 3),
               stringsAsFactors = FALSE)
  })
  L <- c(L, tab_md(do.call(rbind, sw)))
  say("")
}

# ---------------------------------------------------------------- policy
if (!is.null(Y)) {
  say("### Generic k-start policies")
  say("")
  num <- c("A_gap", "H_gap", "pkg_gap", "A_sec", "H_sec", "pkg_sec",
           "pkg_sec_ratio", "tape_sec", "A_evals", "np")
  for (n in num) Y[[n]] <- as.numeric(Y[[n]])
  fc_write_tsv(Y, file.path(out, "policy-all.tsv"))
  say("- Draws: ", length(unique(paste(Y$id, Y$k))), " (",
      paste(names(table(Y$kind[Y$K == "4"])), table(Y$kind[Y$K == "4"]),
            sep = " ", collapse = ", "), "). Cost control, frm() second",
      " time over first on the same draw: median ",
      format(stats::median(Y$pkg_sec_ratio[Y$K == "4"], na.rm = TRUE),
             digits = 3), ", q1 to q3 ",
      paste(format(stats::quantile(Y$pkg_sec_ratio[Y$K == "4"], c(.25, .75),
                                   na.rm = TRUE), digits = 3), collapse = " to "),
      ".")
  say("")
  oc <- c("CORRECT-QUIET", "CORRECT-WARNED", "SHORT-WARNED", "SHORT-SILENT",
          "SE-WRONG-WARNED", "SE-WRONG-SILENT", "CORRECT-REFUSED",
          "WRONG-REFUSED-RIGHTLY", "REF-BEATEN", "UNSCORED", "ERROR")
  cnt <- function(v) { tb <- table(factor(v, levels = oc))
    paste(names(tb)[tb > 0], tb[tb > 0], sep = "=", collapse = " ") }
  pr <- list()
  for (kd in c("DEFECT", "NOREPRO", "CONTROL")) {
    y <- Y[Y$kind == kd & Y$K == "4", ]
    if (!nrow(y)) next
    pr[[length(pr) + 1]] <- data.frame(kind = kd, policy = "0.88.0 frm()",
      outcomes = cnt(y$pkg_outcome), cost = "1", stringsAsFactors = FALSE)
    for (kk in c("4", "8", "16")) {
      y <- Y[Y$kind == kd & Y$K == kk, ]
      for (pol in c("A", "H")) {
        r <- y[[paste0(pol, "_sec")]] / y$pkg_sec
        pr[[length(pr) + 1]] <- data.frame(kind = kd,
          policy = paste0(pol, "_", kk),
          outcomes = cnt(y[[paste0(pol, "_outcome")]]),
          cost = paste0(format(stats::median(r, na.rm = TRUE), digits = 3),
                        " (", paste(format(stats::quantile(r, c(.25, .75),
                          na.rm = TRUE), digits = 3), collapse = " to "), ")"),
          stringsAsFactors = FALSE)
      }
    }
  }
  say("Outcomes of the draws (the package's are the baseline's, which scores",
      " SEs too; the policies' are scored on the objective alone). `cost`:",
      " median (q1 to q3) of the policy's seconds over frm()'s on the same",
      " draw (A: the tape and its k runs; H: A plus frm()).")
  say("")
  L <- c(L, tab_md(do.call(rbind, pr)))
  say("")
  say("Per DEFECT case, draw 0 (gap in log-likelihood units; outcome):")
  say("")
  y0 <- Y[Y$kind == "DEFECT" & Y$k == "0", ]
  pc <- lapply(split(y0, y0$id), function(x) {
    g <- function(kk, col) { v <- x[x$K == kk, col]; if (length(v)) v[1] else NA }
    data.frame(id = x$id[1], pkg = x$pkg_outcome[1],
               pkg_gap = format(as.numeric(x$pkg_gap[1]), digits = 3),
               A4 = g("4", "A_outcome"), A8 = g("8", "A_outcome"),
               A16 = g("16", "A_outcome"),
               A16_gap = format(as.numeric(g("16", "A_gap")), digits = 3),
               H16 = g("16", "H_outcome"), np = x$np[1],
               stringsAsFactors = FALSE)
  })
  L <- c(L, tab_md(do.call(rbind, pc)))
  say("")
}
writeLines(L, file.path(out, "summary.md"))
cat(L, sep = "\n")
cat("\nSUMM DONE", nrow(J), "join draws;", if (is.null(D)) 0 else nrow(D),
    "decide runs;", if (is.null(Y)) 0 else nrow(Y), "policy rows\n")
