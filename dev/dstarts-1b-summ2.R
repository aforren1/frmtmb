# Lane dstarts, phase 1b: the policy tables per DRAW, beside 0.88.0 scored
# the same way, from <out-dir>/policy-all.tsv (dev/dstarts-1b-summ.R).
#   Rscript dev/dstarts-1b-summ2.R <out-dir>
# 1. 0.88.0 re-scored on the objective alone (its baseline gap and its
#    baseline warned flag), so that it compares with the policies, which
#    say nothing on SEs.
# 2. For each 0.88.0 outcome of a scored draw (SHORT-SILENT, SHORT-WARNED,
#    CORRECT-*), what each policy gives: reached the reference within
#    1e-3 (CORRECT-*), short and warned, short and silent.
# 3. False alarms on the control draws with 95% Clopper-Pearson
#    intervals.
# 4. The DEFECT cases a policy fixes on every sampled draw, on some, on
#    none.
# Writes <out-dir>/summary2.md.
a <- commandArgs(TRUE); out <- a[1]
source("dev/dstarts-1b-lib.R")
Y <- fc_read_tsv(file.path(out, "policy-all.tsv"))
B <- base_rows[, c("id", "k", "gap", "warned", "outcome", "value_settled",
                   "no_max", "short_floor")]
names(B)[3:8] <- paste0("b_", names(B)[3:8])
Y <- merge(Y, B, by = c("id", "k"), all.x = TRUE)
L <- character(0); say <- function(...) L <<- c(L, paste0(...))
tab_md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
cp <- function(x, n) if (n == 0) "NA" else sprintf("%d/%d (%.3f to %.3f)", x, n,
  stats::qbeta(0.025, x, n - x + 1) * (x > 0),
  if (x == n) 1 else stats::qbeta(0.975, x + 1, n - x))
# 0.88.0 on the objective alone
obj_class <- function(r) {
  if (!isTRUE(r$b_value_settled) && !isTRUE(r$b_no_max)) return("UNSCORED")
  o <- r$b_outcome
  if (o %in% c("CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY", "ERROR")) return(o)
  w <- if (isTRUE(r$b_warned)) "WARNED" else "SILENT"
  if (isTRUE(r$b_no_max)) return(paste0("SHORT-", w))
  g <- suppressWarnings(as.numeric(r$b_gap))
  fl <- suppressWarnings(as.numeric(r$b_short_floor)); if (!is.finite(fl)) fl <- 0
  if (!is.finite(g)) return(if (o %in% c("SHORT-WARNED", "SHORT-SILENT")) o else "UNSCORED")
  if (g < -fc_thr$ref_beaten) return("REF-BEATEN")
  if (g > max(fc_thr$gap_short, fl)) return(paste0("SHORT-", w))
  if (g > fc_thr$gap_short || fl > 0) return("UNSCORED")
  if (isTRUE(r$b_warned)) "CORRECT-WARNED" else "CORRECT-QUIET"
}
Y$pkg_obj <- vapply(seq_len(nrow(Y)), function(i) obj_class(Y[i, ]), "")
grp <- function(o) ifelse(grepl("^CORRECT-(QUIET|WARNED)$", o), "reached",
  ifelse(o == "SHORT-WARNED", "short-warned", ifelse(o == "SHORT-SILENT",
  "short-silent", "other")))
say("### Policies per draw, 0.88.0 scored the same way (objective only)")
say("")
say("Draws: ", length(unique(paste(Y$id, Y$k))), ". `reached`: the reported",
    " point is within 1e-3 of the reference (CORRECT-QUIET or CORRECT-WARNED);",
    " `other`: UNSCORED, refused or below the reference.")
say("")
rows <- list()
for (kd in c("DEFECT", "NOREPRO", "CONTROL")) {
  y4 <- Y[Y$kind == kd & Y$K == 4, ]
  if (!nrow(y4)) next
  g <- table(factor(grp(y4$pkg_obj), c("reached", "short-warned",
                                       "short-silent", "other")))
  rows[[length(rows) + 1]] <- data.frame(kind = kd, policy = "0.88.0",
    reached = g[["reached"]], short_warned = g[["short-warned"]],
    short_silent = g[["short-silent"]], other = g[["other"]],
    quiet_of_reached = sum(y4$pkg_obj == "CORRECT-QUIET"))
  for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
    y <- Y[Y$kind == kd & Y$K == kk, ]
    o <- y[[paste0(pol, "_outcome")]]
    g <- table(factor(grp(o), c("reached", "short-warned", "short-silent",
                                "other")))
    rows[[length(rows) + 1]] <- data.frame(kind = kd,
      policy = paste0(pol, "_", kk), reached = g[["reached"]],
      short_warned = g[["short-warned"]], short_silent = g[["short-silent"]],
      other = g[["other"]], quiet_of_reached = sum(o == "CORRECT-QUIET"))
  }
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("### What each policy does with 0.88.0's failing draws (DEFECT and NOREPRO)")
say("")
say("Rows: 0.88.0's objective-only outcome; cells: the policy's draws",
    " reached / short-warned / short-silent / other.")
say("")
rows <- list()
nd <- Y[Y$kind != "CONTROL", ]
for (po in c("SHORT-SILENT", "SHORT-WARNED", "CORRECT-QUIET", "CORRECT-WARNED")) {
  r <- data.frame(pkg = po, draws = sum(nd$pkg_obj == po & nd$K == 4))
  for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
    y <- nd[nd$pkg_obj == po & nd$K == kk, ]
    g <- table(factor(grp(y[[paste0(pol, "_outcome")]]),
                      c("reached", "short-warned", "short-silent", "other")))
    r[[paste0(pol, "_", kk)]] <- paste(g, collapse = "/")
  }
  rows[[length(rows) + 1]] <- r
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("### False alarms on controls (CORRECT-WARNED of reached control draws, 95% Clopper-Pearson)")
say("")
ct <- Y[Y$kind == "CONTROL", ]
rows <- list(data.frame(policy = "0.88.0", false_alarms = cp(
  sum(ct$pkg_obj[ct$K == 4] == "CORRECT-WARNED"),
  sum(grepl("^CORRECT-(QUIET|WARNED)$", ct$pkg_obj[ct$K == 4]))),
  short = sum(grepl("^SHORT", ct$pkg_obj[ct$K == 4]))))
for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
  o <- ct[[paste0(pol, "_outcome")]][ct$K == kk]
  rows[[length(rows) + 1]] <- data.frame(policy = paste0(pol, "_", kk),
    false_alarms = cp(sum(o == "CORRECT-WARNED"),
                      sum(grepl("^CORRECT-(QUIET|WARNED)$", o))),
    short = sum(grepl("^SHORT", o)))
}
L <- c(L, tab_md(do.call(rbind, rows)))
fa <- ct[ct$K == 16 & ct$A_outcome == "CORRECT-WARNED", c("id", "A_reach")]
say("")
say("Control draws A_16 warns on: ", if (nrow(fa)) paste(fa$id, collapse = ", ")
    else "none", ".")
say("")
say("### DEFECT cases by A_16 and H_16 over their sampled draws (draws 0 to 4)")
say("")
d16 <- Y[Y$kind == "DEFECT" & Y$K == 16, ]
cs <- lapply(split(d16, d16$id), function(x) data.frame(id = x$id[1],
  draws = nrow(x), pkg_reached = sum(grp(x$pkg_obj) == "reached"),
  A16_reached = sum(grp(x$A_outcome) == "reached"),
  H16_reached = sum(grp(x$H_outcome) == "reached"),
  A16_silent_short = sum(x$A_outcome == "SHORT-SILENT"),
  H16_silent_short = sum(x$H_outcome == "SHORT-SILENT"),
  unscored = sum(x$H_outcome == "UNSCORED")))
CS <- do.call(rbind, cs)
L <- c(L, tab_md(CS))
sc <- CS[CS$unscored < CS$draws, ]
say("")
say("Scored DEFECT cases: ", nrow(sc), ". H_16 reaches the reference on every",
    " sampled draw of ", sum(sc$H16_reached == sc$draws), ", on some of ",
    sum(sc$H16_reached > 0 & sc$H16_reached < sc$draws), ", on none of ",
    sum(sc$H16_reached == 0), "; 0.88.0 on every draw of ",
    sum(sc$pkg_reached == sc$draws), ".")
say("")
say("### By mechanism (DEFECT draws, scored ones only: not UNSCORED for 0.88.0 or H_16)")
say("")
mech <- unique(base_rows[, c("id", "mechanism")])
d16m <- merge(d16, mech, by = "id")
d16m <- d16m[d16m$H_outcome != "UNSCORED" & d16m$pkg_obj != "UNSCORED", ]
mt <- lapply(split(d16m, d16m$mechanism), function(x) data.frame(
  mechanism = x$mechanism[1], cases = length(unique(x$id)), draws = nrow(x),
  pkg_reached = sum(grp(x$pkg_obj) == "reached"),
  A16_reached = sum(grp(x$A_outcome) == "reached"),
  H16_reached = sum(grp(x$H_outcome) == "reached"),
  H16_short_silent = sum(x$H_outcome == "SHORT-SILENT")))
L <- c(L, tab_md(do.call(rbind, mt)))
say("")
say("### Cost per draw (seconds over 0.88.0 frm() on the same draw, median and q1 to q3; objective and gradient evaluations of A)")
say("")
rows <- list()
for (kd in c("DEFECT", "CONTROL")) for (kk in c(4, 8, 16)) {
  y <- Y[Y$kind == kd & Y$K == kk & is.finite(Y$pkg_sec) & Y$pkg_sec > 0, ]
  q <- function(v) paste0(format(stats::median(v, na.rm = TRUE), digits = 3),
    " (", paste(format(stats::quantile(v, c(.25, .75), na.rm = TRUE),
                       digits = 3), collapse = " to "), ")")
  rows[[length(rows) + 1]] <- data.frame(kind = kd, k = kk, draws = nrow(y),
    A = q(y$A_sec / y$pkg_sec), H = q(y$H_sec / y$pkg_sec),
    A_evals_median = stats::median(y$A_evals, na.rm = TRUE),
    sum_A_over_sum_pkg = format(sum(y$A_sec) / sum(y$pkg_sec), digits = 3))
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("Timing control: frm() run twice on each draw, second over first: median ",
    format(stats::median(Y$pkg_sec_ratio[Y$K == 4], na.rm = TRUE), digits = 3),
    ", q1 to q3 ", paste(format(stats::quantile(Y$pkg_sec_ratio[Y$K == 4],
    c(.25, .75), na.rm = TRUE), digits = 3), collapse = " to "),
    ". Draws where 0.88.0 refused (no frm() point, no bounds): ",
    paste(unique(Y$id[Y$pkg_error == TRUE]), collapse = ", "), ".")
writeLines(L, file.path(out, "summary2.md"))
cat(L, sep = "\n"); cat("\nSUMM2 DONE\n")
