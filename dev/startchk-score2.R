# Lane startchk: drive2's arms, scored (no fit). The new controls of lane
# r2cases (draw 0), the R2 item cases (20 draws), the alias cases with
# starts = 16 (20 draws), and d-sn-nest-limit (5 draws), each on this
# build and, where run, on rellib-r31.
#   bash dev/fitcorpus/rscript.sh dev/startchk-score2.R
source("dev/startchk-corpus/lib.R")
O <- "dev/startchk-out"
rd <- function(a) fc_read_tsv(file.path(O, a, "results.tsv"))
key <- function(x) paste(x$id, x$k)
ev1 <- function(s) ifelse(is.na(s) | !nzchar(s) | s == "NA", "-",
                          sub(";s_starts.*", "", s))
tab <- function(x) paste(names(table(x)), table(x), sep = "=", collapse = " ")
gated_ctl <- c("c-gp-exact-gau", "c-gp-hsgp-gau", "c-gp-exact-pois",
               "c-gp-ri-gau", "c-gp-hsgp-pois", "c-gp-2d-gau",
               "c-nl-asym-gau", "c-nl-logis-gau", "c-nl-mm-gau", "c-nl-pois",
               "c-nl-logis-ri", "c-nl-satur-gam", "c-mo-gau", "c-mo-pois",
               "c-mo-bern", "c-mo-ri-gau", "c-mo-cum")

cat("== new controls and NOREPRO, draw 0 (rellib-r31 -> this build)\n")
N <- rd("new2-new")
B <- rd("new2-base")
B <- B[match(key(N), key(B)), ]
for (i in order(N$id)) {
  cat(sprintf("%-26s %-8s %-15s -> %-15s tier %-2s level %-12s wcls %s | %s\n",
              N$id[i], N$kind[i], B$outcome[i], N$outcome[i], N$cert_tier[i],
              N$cert_level[i], N$wcls[i], ev1(N$starts_ev[i])))
}
g <- N$id %in% gated_ctl
cat(sprintf("gated T3 controls: %d; tier T3 %d; warned %d; CORRECT-QUIET %d; on rellib-r31 warned %d\n",
            sum(g), sum(N$cert_tier[g] == "T3"), sum(N$warned[g] %in% "TRUE"),
            sum(N$outcome[g] == "CORRECT-QUIET"),
            sum(B$warned[g] %in% "TRUE")))
o <- !g
cat(sprintf("other new cases: %d; warned %d (rellib-r31 %d); outcome changed %d\n",
            sum(o), sum(N$warned[o] %in% "TRUE"), sum(B$warned[o] %in% "TRUE"),
            sum(N$outcome[o] != B$outcome[o])))

cat("\n== R2 item cases, 20 draws: outcomes on rellib-r31 | this build\n")
N <- rd("items-new")
B <- rd("items-base")
B <- B[match(key(N), key(B)), ]
for (id in sort(unique(N$id))) {
  w <- N$id == id
  cat(sprintf("%-26s %s | %s\n", id, tab(B$outcome[w]), tab(N$outcome[w])))
  cat(sprintf("%-26s   this build: tiers %s; levels %s; moved %d; refit kept %d failed %d lost %d; agree FALSE %d\n",
              "", tab(N$cert_tier[w]), tab(N$cert_level[w]),
              sum(grepl("moved=TRUE", N$starts_ev[w])),
              sum(grepl("refit=kept", N$starts_ev[w])),
              sum(grepl("refit=failed", N$starts_ev[w])),
              sum(grepl("refit=lost", N$starts_ev[w])),
              sum(grepl("agree=FALSE", N$starts_ev[w]))))
}

cat("\n== alias cases with frmtmb_control(starts = 16), 20 draws, this build (default arm in items)\n")
A <- rd("alias16")
for (id in sort(unique(A$id))) {
  w <- A$id == id
  wd <- N$id == id
  cat(sprintf("%-22s starts=16: %s | levels %s | moved %d agree FALSE %d | default: %s\n",
              id, tab(A$outcome[w]), tab(A$cert_level[w]),
              sum(grepl("moved=TRUE", A$starts_ev[w])),
              sum(grepl("agree=FALSE", A$starts_ev[w])), tab(N$outcome[wd])))
}

cat("\n== d-sn-nest-limit, 5 draws (rellib-r31 -> this build)\n")
N <- rd("snlim-new")
B <- rd("snlim-base")
B <- B[match(key(N), key(B)), ]
for (i in seq_len(nrow(N))) {
  cat(sprintf("k%s %s (%.1fs) -> %s (%.1fs) tier %s level %s gap %.4g -> %.4g | %s\n",
              N$k[i], B$outcome[i], as.numeric(B$fit_sec[i]), N$outcome[i],
              as.numeric(N$fit_sec[i]), N$cert_tier[i], N$cert_level[i],
              as.numeric(B$gap[i]), as.numeric(N$gap[i]), ev1(N$starts_ev[i])))
}
cat("STARTCHK SCORE2 DONE\n")
