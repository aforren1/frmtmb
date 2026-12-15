# Lane startchk: what one fit pays for the start check, case by case, and
# what a budget tied to the fit's own time would cut. Reads a [JOIN] arm
# of this build (per-start traces in starts_runs) and rellib-r31's arm;
# fits nothing but a dry-run tape per gated case (rows, outer parameters).
#   bash dev/fitcorpus/rscript.sh dev/startchk-budget.R <lib> [new-dir] [base-dir]
# Per draw: on = fit_sec of this build; r31 = fit_sec of rellib-r31; own =
# on minus the check's seconds (the fit this build makes before the
# check). A budget c stops launching starts once the starts have spent
# c * own; a start not launched loses its end.
a <- commandArgs(TRUE)
lib <- a[1]
nd <- if (length(a) >= 2) a[2] else "dev/startchk-out/join-m2"
bd <- if (length(a) >= 3) a[3] else "dev/startchk-out/join-base"
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
N <- fc_read_tsv(file.path(nd, "results.tsv"))
B <- fc_read_tsv(file.path(bd, "results.tsv"))
key <- function(x) paste(x$id, x$k)
B <- B[match(key(N), key(B)), ]
num <- function(x) suppressWarnings(as.numeric(x))
g <- !is.na(N$starts_runs) & nzchar(N$starts_runs) & N$starts_runs != "NA"
ev <- function(s, f) num(sub(paste0(".*;", f, "=([^;]*).*"), "\\1", s))
X <- data.frame(id = N$id[g], k = N$k[g], kind = N$kind[g],
                on = num(N$fit_sec[g]), r31 = num(B$fit_sec[g]),
                chk = ev(N$starts_ev[g], "s_starts") +
                  ev(N$starts_ev[g], "s_read") + ev(N$starts_ev[g], "s_refit"),
                runs = N$starts_runs[g], moved = grepl("moved=TRUE",
                                                       N$starts_ev[g]))
X$own <- X$on - X$chk
X$ratio <- X$on / X$r31
X$added <- X$on - X$r31
# rows and outer parameters, from draw 0's dry-run tape
ids <- unique(X$id)
info <- do.call(rbind, lapply(ids, function(id) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  tp <- fc_capture(cs$fit(d, dry_run = "objective"))$value
  np <- if (inherits(tp, "error")) NA else length(tp$obj$par)
  data.frame(id = id, rows = nrow(d), np = np)
}))
X <- merge(X, info, by = "id")
cat(sprintf("gated draws %d (cases %d)\n", nrow(X), length(ids)))
# per case: the median over its draws
C <- stats::aggregate(cbind(on, r31, own, chk, ratio, added) ~ id + kind +
                        rows + np, X, stats::median)
show <- function(o, title) {
  cat("\n", title, "\n", sep = "")
  cat(sprintf("  %-28s %-8s %7s %4s %9s %9s %9s %8s %9s\n", "id", "kind",
              "rows", "np", "r31 s", "own s", "on s", "ratio", "added s"))
  for (i in head(o, 10)) {
    cat(sprintf("  %-28s %-8s %7d %4d %9.3f %9.3f %9.3f %8.2f %9.2f\n",
                C$id[i], C$kind[i], as.integer(C$rows[i]), as.integer(C$np[i]),
                C$r31[i], C$own[i], C$on[i], C$ratio[i], C$added[i]))
  }
}
show(order(-C$ratio), "10 largest ratios, check on / rellib-r31 (median over draws)")
show(order(-C$added), "10 largest added seconds (median over draws)")
cat(sprintf("\nper-case ratio: median %.2f, 90%% %.2f, max %.2f; added seconds: median %.2f, 90%% %.2f, max %.2f\n",
            stats::median(C$ratio), stats::quantile(C$ratio, 0.9),
            max(C$ratio), stats::median(C$added),
            stats::quantile(C$added, 0.9), max(C$added)))

# the budget: start j is launched while the starts before it spent less
# than c * own; the c each draw needs is the spend before its last
# reaching start, over own
need <- vapply(seq_len(nrow(X)), function(i) {
  p <- strsplit(strsplit(X$runs[i], "|", fixed = TRUE)[[1]], ":",
                fixed = TRUE)
  sec <- as.numeric(vapply(p, `[`, "", 4))
  reach <- vapply(p, `[`, "", 2) != "-"
  before <- c(0, cumsum(sec))[seq_along(sec)]
  if (!any(reach)) 0 else max(before[reach]) / max(X$own[i], 1e-3)
}, 0)
X$need <- need
cat(sprintf("\nbudget a draw needs (spend before its last reaching start / own): median %.2f, 90%% %.2f, 99%% %.2f, max %.2f\n",
            stats::median(need), stats::quantile(need, 0.9),
            stats::quantile(need, 0.99), max(need)))
o <- order(-need)
cat("largest needs:\n")
for (i in head(o, 10)) cat(sprintf("  %s k%s need %.1f own %.3fs starts %.2fs moved %s\n",
                                   X$id[i], X$k[i], need[i], X$own[i],
                                   X$chk[i], X$moved[i]))
cat("\nc  draws-losing-a-reaching-start moved-draws-losing-one seconds-left(starts) max-added-per-fit\n")
for (cc in c(1, 2, 3, 5, 10, 20, 50)) {
  lose <- need > cc
  left <- vapply(seq_len(nrow(X)), function(i) {
    p <- strsplit(strsplit(X$runs[i], "|", fixed = TRUE)[[1]], ":",
                  fixed = TRUE)
    sec <- as.numeric(vapply(p, `[`, "", 4))
    before <- c(0, cumsum(sec))[seq_along(sec)]
    sum(sec[before < cc * max(X$own[i], 1e-3)])
  }, 0)
  cat(sprintf("%3g %6d %6d %9.1f %9.1f\n", cc, sum(lose),
              sum(lose & X$moved), sum(left), max(left)))
}
cat(sprintf("all starts: %.1f s\n", sum(X$chk)))
cat("STARTCHK BUDGET DONE\n")
