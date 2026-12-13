# Lane dstarts, phase 1b punch round 1: the policy tables again, with
# (1) every case that passes a user `start` rerun with its starts spread
#     around the cold start (dev/dstarts-1b-policy-cold.R), reported apart
#     and used in the main tables in place of the user-start box;
# (2) 0.88.0 scored on the same tape as the policies (the user's tape:
#     its point's objective minus the baseline's reference value of the
#     draw, with the baseline's warned flag), so that no case mixes tapes;
# (3) the cost summed over draws beside the medians.
#   Rscript dev/dstarts-1b-summ3.R <out-dir>
# Writes <out-dir>/summary3.md.
a <- commandArgs(TRUE); out <- a[1]
source("dev/dstarts-1b-lib.R")
rd <- function(sub) {
  fs <- list.files(file.path(out, sub), "[.]tsv$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) {
    y <- fc_read_tsv(f); y[] <- lapply(y, as.character); y }))
}
num <- c("k", "K", "A_gap", "H_gap", "pkg_gap", "A_reach", "H_reach", "A_sec",
         "H_sec", "pkg_sec", "pkg_sec_ratio", "tape_sec", "A_evals", "np")
fix <- function(Y) { for (n in num) Y[[n]] <- as.numeric(Y[[n]]); Y }
Y0 <- fix(fc_read_tsv(file.path(out, "policy-all.tsv")))
C <- fix(rd("policy-cold"))
cold_ids <- unique(C$id)
Y <- rbind(Y0[!Y0$id %in% cold_ids, ], C[, names(Y0)])
B <- base_rows[, c("id", "k", "warned", "outcome", "value_settled", "no_max",
                   "short_floor")]
names(B)[3:7] <- paste0("b_", names(B)[3:7])
Y <- merge(Y, B, by = c("id", "k"), all.x = TRUE)
Y0 <- merge(Y0, B, by = c("id", "k"), all.x = TRUE)
C <- merge(C, B, by = c("id", "k"), all.x = TRUE)
refs <- fc_read_tsv(file.path(fc_dir, "data", "references.tsv"))
centered <- refs$id[refs$tape == "centered"]
L <- character(0); say <- function(...) L <<- c(L, paste0(...))
tab_md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
cp <- function(x, n) if (n == 0) "NA" else sprintf("%d/%d (%.3f to %.3f)", x, n,
  if (x == 0) 0 else stats::qbeta(0.025, x, n - x + 1),
  if (x == n) 1 else stats::qbeta(0.975, x + 1, n - x))
# 0.88.0 on the user's tape, as the policies are scored
pkg_user <- function(r) {
  o <- r$b_outcome
  if (o %in% c("CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY", "ERROR")) return(o)
  if (!isTRUE(r$b_value_settled) && !isTRUE(r$b_no_max)) return("UNSCORED")
  w <- if (isTRUE(r$b_warned)) "WARNED" else "SILENT"
  if (isTRUE(r$b_no_max)) return(paste0("SHORT-", w))
  g <- r$pkg_gap; fl <- suppressWarnings(as.numeric(r$b_short_floor))
  if (!is.finite(fl)) fl <- 0
  if (!is.finite(g)) return(if (grepl("^SHORT", o)) o else "UNSCORED")
  if (g < -fc_thr$ref_beaten) return("REF-BEATEN")
  if (g > max(fc_thr$gap_short, fl)) return(paste0("SHORT-", w))
  if (g > fc_thr$gap_short || fl > 0) return("UNSCORED")
  paste0("CORRECT-", if (isTRUE(r$b_warned)) "WARNED" else "QUIET")
}
for (nm in c("Y", "Y0", "C")) {
  z <- get(nm); z$pkg_u <- vapply(seq_len(nrow(z)), function(i) pkg_user(z[i, ]), "")
  assign(nm, z)
}
grp <- function(o) ifelse(grepl("^CORRECT-(QUIET|WARNED)$", o), "reached",
  ifelse(o == "SHORT-WARNED", "short-warned", ifelse(o == "SHORT-SILENT",
  "short-silent", "other")))
cnt4 <- function(o) { g <- table(factor(grp(o), c("reached", "short-warned",
                                                  "short-silent", "other")))
  paste(g, collapse = " / ") }

say("### Cases that pass a user start: starts around the user start and around the cold start")
say("")
say("Cells: reached / short-warned / short-silent / other over the case's",
    " sampled draws. `user box`: the first run (dev/dstarts-1b-policy.R);",
    " `cold box`: the rerun (dev/dstarts-1b-policy-cold.R).")
say("")
rows <- list()
for (id in sort(cold_ids)) {
  u <- Y0[Y0$id == id, ]; c0 <- C[C$id == id, ]
  r <- data.frame(id = id, draws = sum(u$K == 4), pkg_user_tape = cnt4(u$pkg_u[u$K == 4]))
  for (kk in c(4, 16)) {
    r[[paste0("H", kk, "_user_box")]] <- cnt4(u$H_outcome[u$K == kk])
    r[[paste0("H", kk, "_cold_box")]] <- cnt4(c0$H_outcome[c0$K == kk])
  }
  r$A16_cold_box <- cnt4(c0$A_outcome[c0$K == 16])
  rows[[length(rows) + 1]] <- r
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")

say("### Policies per draw (user-start cases with the cold box; everything on the user's tape)")
say("")
rows <- list()
for (kd in c("DEFECT", "NOREPRO", "CONTROL")) {
  y4 <- Y[Y$kind == kd & Y$K == 4, ]
  if (!nrow(y4)) next
  mk <- function(pol, o) { g <- table(factor(grp(o), c("reached", "short-warned",
    "short-silent", "other")))
    data.frame(kind = kd, policy = pol, reached = g[["reached"]],
               short_warned = g[["short-warned"]],
               short_silent = g[["short-silent"]], other = g[["other"]],
               quiet_of_reached = sum(o == "CORRECT-QUIET")) }
  rows[[length(rows) + 1]] <- mk("0.88.0", y4$pkg_u)
  for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
    y <- Y[Y$kind == kd & Y$K == kk, ]
    rows[[length(rows) + 1]] <- mk(paste0(pol, "_", kk), y[[paste0(pol, "_outcome")]])
  }
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("### What each policy does with 0.88.0's failing draws (DEFECT and NOREPRO, user's tape)")
say("")
nd <- Y[Y$kind != "CONTROL", ]
rows <- list()
for (po in c("SHORT-SILENT", "SHORT-WARNED", "CORRECT-QUIET", "CORRECT-WARNED")) {
  r <- data.frame(pkg = po, draws = sum(nd$pkg_u == po & nd$K == 4))
  for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
    y <- nd[nd$pkg_u == po & nd$K == kk, ]
    r[[paste0(pol, "_", kk)]] <- cnt4(y[[paste0(pol, "_outcome")]])
  }
  rows[[length(rows) + 1]] <- r
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("H_k is the lower of frm()'s point and A_k's ends, so by construction it",
    " never ends above 0.88.0's objective: rows with H_gap > pkg_gap: ",
    sum(is.finite(Y$H_gap) & is.finite(Y$pkg_gap) & Y$H_gap > Y$pkg_gap + 1e-12),
    " of ", nrow(Y), ".")
say("")
say("### False alarms on controls (95% Clopper-Pearson)")
say("")
ct <- Y[Y$kind == "CONTROL", ]
rows <- list(data.frame(policy = "0.88.0", false_alarms = cp(
  sum(ct$pkg_u[ct$K == 4] == "CORRECT-WARNED"),
  sum(grepl("^CORRECT-(QUIET|WARNED)$", ct$pkg_u[ct$K == 4]))),
  short = sum(grepl("^SHORT", ct$pkg_u[ct$K == 4]))))
for (kk in c(4, 8, 16)) for (pol in c("A", "H")) {
  o <- ct[[paste0(pol, "_outcome")]][ct$K == kk]
  rows[[length(rows) + 1]] <- data.frame(policy = paste0(pol, "_", kk),
    false_alarms = cp(sum(o == "CORRECT-WARNED"),
                      sum(grepl("^CORRECT-(QUIET|WARNED)$", o))),
    short = sum(grepl("^SHORT", o)))
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("### Agreement of starts: draws where a policy is SHORT-SILENT (its ends agree on a point short of the reference)")
say("")
ss <- Y[Y$kind != "CONTROL" & Y$K == 16 & (Y$A_outcome == "SHORT-SILENT" |
                                            Y$H_outcome == "SHORT-SILENT"), ]
why <- function(id) {
  if (id == "d-nl-cumpow-s22") return("no maximum (only a supremum): no point can be correct")
  if (id == "d-nl-hill-step") return("the tape is NaN at the maximum (x^h overflows above h 308)")
  ""
}
rows <- lapply(split(ss, ss$id), function(x) data.frame(id = x$id[1],
  draws = nrow(x), A16_silent = sum(x$A_outcome == "SHORT-SILENT"),
  H16_silent = sum(x$H_outcome == "SHORT-SILENT"),
  H16_gap = paste(format(range(x$H_gap), digits = 3), collapse = " to "),
  H16_reach = paste(range(x$H_reach), collapse = " to "),
  box = if (x$id[1] %in% cold_ids) "cold" else "tape start",
  note = why(x$id[1])))
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("### DEFECT cases (user's tape; cold box for user-start cases)")
say("")
d16 <- Y[Y$kind == "DEFECT" & Y$K == 16, ]
CS <- do.call(rbind, lapply(split(d16, d16$id), function(x) data.frame(
  id = x$id[1], draws = nrow(x), pkg_reached = sum(grp(x$pkg_u) == "reached"),
  A16_reached = sum(grp(x$A_outcome) == "reached"),
  H16_reached = sum(grp(x$H_outcome) == "reached"),
  H16_silent_short = sum(x$H_outcome == "SHORT-SILENT"),
  unscored = sum(x$H_outcome == "UNSCORED"),
  centered_ref = x$id[1] %in% centered, cold_box = x$id[1] %in% cold_ids)))
L <- c(L, tab_md(CS))
sc <- CS[CS$unscored < CS$draws, ]
say("")
say("Scored DEFECT cases: ", nrow(sc), ". H_16 reaches the reference on every",
    " sampled draw of ", sum(sc$H16_reached == sc$draws), ", on some of ",
    sum(sc$H16_reached > 0 & sc$H16_reached < sc$draws), ", on none of ",
    sum(sc$H16_reached == 0), "; 0.88.0 (user's tape) on every draw of ",
    sum(sc$pkg_reached == sc$draws), ". Cases whose reference the corpus",
    " takes on the centered tape (their user-tape gaps carry its error, up to",
    " 3.6e-3 on d-slope-bnd-prop): ", paste(sc$id[sc$centered_ref], collapse = ", "), ".")
say("")
say("### Cost (seconds over 0.88.0 frm() on the same draw)")
say("")
rows <- list()
for (kd in c("DEFECT", "CONTROL")) for (kk in c(4, 8, 16)) {
  y <- Y[Y$kind == kd & Y$K == kk & is.finite(Y$pkg_sec) & Y$pkg_sec > 0, ]
  q <- function(v) paste0(format(stats::median(v), digits = 3), " (",
    paste(format(stats::quantile(v, c(.25, .75)), digits = 3), collapse = " to "),
    "; max ", format(max(v), digits = 3), ")")
  rows[[length(rows) + 1]] <- data.frame(kind = kd, k = kk, draws = nrow(y),
    A_median_q1_q3_max = q(y$A_sec / y$pkg_sec),
    H_median_q1_q3_max = q(y$H_sec / y$pkg_sec),
    A_summed = format(sum(y$A_sec) / sum(y$pkg_sec), digits = 3),
    H_summed = format(sum(y$H_sec) / sum(y$pkg_sec), digits = 3),
    A_evals_median = stats::median(y$A_evals))
}
L <- c(L, tab_md(do.call(rbind, rows)))
say("")
say("`summed`: total policy seconds over total frm() seconds over the draws;",
    " the median control frm() takes ",
    format(stats::median(Y$pkg_sec[Y$kind == "CONTROL" & Y$K == 4]), digits = 3),
    " s, so the sum is driven by the heavy controls.")
writeLines(L, file.path(out, "summary3.md"))
cat(L, sep = "\n"); cat("\nSUMM3 DONE\n")
