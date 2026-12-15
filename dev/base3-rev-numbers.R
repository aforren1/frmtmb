# Reviewer of lane base3: regenerates the findings' numbers from the tsv
# files without the lane's scripts or the corpus's lib.R.
#   Rscript dev/base3-rev-numbers.R
# Run from the worktree root. No fit.
rd <- function(p) {
  x <- utils::read.delim(p, sep = "\t", quote = "", colClasses = "character",
                         na.strings = character(0), comment.char = "")
  x$key <- paste(x$id, x$k, sep = "#")
  x
}
b <- rd("dev/fitcorpus/data/baseline-088.tsv")
n <- rd("dev/fitcorpus/data/baseline-089.tsv")
r <- rd("dev/base3-out/r88on31/results.tsv")
nb <- names(rd("dev/fitcorpus/data/baseline-088.tsv"))

cat("== rows and columns\n")
cat("rows b", nrow(b), "n", nrow(n), "r88", nrow(r), "\n")
cat("cases b", length(unique(b$id)), "n", length(unique(n$id)), "\n")
cat("dup keys b", anyDuplicated(b$key), "n", anyDuplicated(n$key), "r88", anyDuplicated(r$key), "\n")
cat("keys b not in n", sum(!b$key %in% n$key), "; n not in b", sum(!n$key %in% b$key), "\n")
cat("columns identical in order:", identical(names(b), names(n)), length(names(n)) - 1, "\n")
cat("n status:", paste(names(table(n$status)), table(n$status), sep = "=", collapse = " "), "\n")
cat("n frmtmb column:", paste(names(table(n$frmtmb)), table(n$frmtmb), sep = "=", collapse = " "), "\n")
cat("r88 frmtmb column:", paste(names(table(r$frmtmb)), table(r$frmtmb), sep = "=", collapse = " "), "\n")
cat("n ERROR:", sum(n$outcome == "ERROR"), "\n")
# draws per case equal between arms
dpc <- merge(as.data.frame(table(id = b$id)), as.data.frame(table(id = n$id)), by = "id")
cat("cases with differing draw counts:", sum(dpc$Freq.x != dpc$Freq.y), "\n")
# kind is a property of the case, check it did not move
n <- n[match(b$key, n$key), ]
cat("kind equal row by row:", identical(b$kind, n$kind), "\n")

cat("\n== outcome counts by kind (b ; n)\n")
for (kd in c("DEFECT", "CONTROL", "NOREPRO")) {
  s <- b$kind == kd
  cat(kd, "draws", sum(s), "cases", length(unique(b$id[s])), "\n")
  tb <- table(b$outcome[s]); tn <- table(n$outcome[s])
  cat("  b :", paste(names(tb), tb, sep = "=", collapse = " "), "\n")
  cat("  n :", paste(names(tn), tn, sep = "=", collapse = " "), "\n")
}
D <- b$kind == "DEFECT"; C <- b$kind == "CONTROL"
silent <- function(o) o %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
cat("\nsilent DEFECT: b", sum(silent(b$outcome) & D), "n", sum(silent(n$outcome) & D),
    "(SHORT-SILENT", sum(n$outcome[D] == "SHORT-SILENT"), "SE-WRONG-SILENT",
    sum(n$outcome[D] == "SE-WRONG-SILENT"), ")\n")
sc_b <- sort(unique(b$id[silent(b$outcome) & D])); sc_n <- sort(unique(n$id[silent(n$outcome) & D]))
cat("DEFECT cases with silent: b", length(sc_b), "n", length(sc_n), "of", length(unique(b$id[D])), "\n")
cat("  n:", paste(sc_n, collapse = " "), "\n")
cat("  in b not n:", paste(setdiff(sc_b, sc_n), collapse = " "), "; in n not b:",
    paste(setdiff(sc_n, sc_b), collapse = " "), "\n")
cat("controls warned (warned==TRUE): b", sum(C & b$warned == "TRUE"), "n", sum(C & n$warned == "TRUE"),
    "of", sum(C), "\n")
cat("controls warned values n:", paste(names(table(n$warned[C])), table(n$warned[C]), sep = "=", collapse = " "), "\n")
pw <- n$policy_wcls[C & n$warned != "TRUE"]
cat("control policy_wcls (not warned):", paste(names(table(pw)), table(pw), sep = "=", collapse = " "), "\n")
cat("controls not CORRECT-QUIET n:", sum(C & n$outcome != "CORRECT-QUIET"), "\n")
cat("REF-BEATEN outcome all kinds: b", sum(b$outcome == "REF-BEATEN"), "n", sum(n$outcome == "REF-BEATEN"), "\n")
cat("ref_beaten column TRUE: b", sum(b$ref_beaten == "TRUE"), "n", sum(n$ref_beaten == "TRUE"), "\n")
nm <- function(x) suppressWarnings(as.numeric(x))
cat(sprintf("fit_sec sum b %.0f n %.0f; post_sec b %.0f n %.0f; control fit_sec ratio %.3f\n",
            sum(nm(b$fit_sec), na.rm = TRUE), sum(nm(n$fit_sec), na.rm = TRUE),
            sum(nm(b$post_sec), na.rm = TRUE), sum(nm(n$post_sec), na.rm = TRUE),
            sum(nm(n$fit_sec[C]), na.rm = TRUE) / sum(nm(b$fit_sec[C]), na.rm = TRUE)))

cat("\n== same outcome per case\n")
same_draw <- tapply(b$outcome == n$outcome, b$id, all)
same_set <- tapply(seq_len(nrow(b)), b$id, function(i)
  setequal(unique(b$outcome[i]), unique(n$outcome[i])))
cat("cases", length(same_draw), "same every draw", sum(same_draw), "same class set", sum(same_set), "\n")

cat("\n== differing draws and attribution\n")
dif <- which(b$outcome != n$outcome)
cat("differing draws", length(dif), "cases", length(unique(b$id[dif])), ":",
    paste(sort(unique(b$id[dif])), collapse = " "), "\n")
cat("kinds of differing draws:", paste(names(table(b$kind[dif])), table(b$kind[dif]), sep = "=", collapse = " "), "\n")
rr <- r[match(b$key[dif], r$key), ]
cat("differing draws not rerun on 0.88.0:", sum(is.na(rr$id)), "\n")
o88 <- rr$outcome
v <- ifelse(o88 == n$outcome[dif] & o88 == b$outcome[dif], "BOTH?",
     ifelse(o88 == n$outcome[dif], "library",
     ifelse(o88 == b$outcome[dif], "code", "NEITHER")))
cat("verdicts:", paste(names(table(v)), table(v), sep = "=", collapse = " "), "\n")
print(table(b$id[dif], v))
tab <- data.frame(id = b$id[dif], k = b$k[dif], b = b$outcome[dif], r88 = o88,
                  n = n$outcome[dif], v = v)
tab <- tab[order(tab$id, as.integer(tab$k)), ]
write.table(tab, "dev/base3-rev-out/attribution.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
# the rerun arm on every draw of the 7 cases
rb <- b[match(r$key, b$key), ]; rn <- n[match(r$key, n$key), ]
cat("r88 draws", nrow(r), "cases", length(unique(r$id)), "; r88 vs b differ", sum(r$outcome != rb$outcome),
    "; r88 vs n differ", sum(r$outcome != rn$outcome), "\n")
lib_keys <- r$key[r$outcome != rb$outcome]
cat("r88-vs-b differing set equals library-verdict set:",
    setequal(lib_keys, paste(tab$id, tab$k, sep = "#")[tab$v == "library"]), "\n")
# draws where 0.88.0 on RTMB 3.0 moved but 0.89.1 equals baseline (code undid library)
cat("r88 != b but n == b:", sum(r$outcome != rb$outcome & rn$outcome == rb$outcome), "\n")
# library draws: direction (rank) and per-case
rank <- c("CORRECT-QUIET" = 1, "CORRECT-WARNED" = 2, "SE-WRONG-WARNED" = 3, "SHORT-WARNED" = 3,
          "SE-WRONG-SILENT" = 4, "SHORT-SILENT" = 4)
L <- tab[tab$v == "library", ]
cat("library draws worse", sum(rank[L$n] > rank[L$b]), "better", sum(rank[L$n] < rank[L$b]),
    "same rank", sum(rank[L$n] == rank[L$b]), "\n")
cat("library draws:", paste0(L$id, " k", L$k, collapse = "; "), "\n")
Cd <- tab[tab$v == "code", ]
cat("code transitions:\n"); print(table(paste(Cd$id, Cd$b, "->", Cd$n)))

cat("\n== [JOIN]: DEFECT k 0..4, CONTROL k 0\n")
k <- as.integer(b$k)
jd <- D & k <= 4; jc <- C & k == 0
cat("JOIN DEFECT draws", sum(jd), "cases", length(unique(b$id[jd])), "; CONTROL draws", sum(jc),
    "cases", length(unique(b$id[C])), "\n")
cat("DEFECT draws per case min/max", range(table(b$id[D])), "; k range", range(k[D]), "\n")
for (arm in c("b", "n")) {
  o <- if (arm == "b") b$outcome else n$outcome
  od <- o[jd]
  ok <- sum(od %in% c("CORRECT-QUIET", "CORRECT-WARNED"))
  seW <- sum(od == "SE-WRONG-WARNED"); seS <- sum(od == "SE-WRONG-SILENT")
  shW <- sum(od == "SHORT-WARNED"); shS <- sum(od == "SHORT-SILENT")
  cat(sprintf("%s: ok %d value %d quiet(CQ) %d shW %d shS %d seW %d seS %d refus %d beat %d unsc %d silent %d err %d | controls %d quiet %d beat %d\n",
              arm, ok, ok + seW + seS, sum(od == "CORRECT-QUIET"), shW, shS, seW, seS,
              sum(od %in% c("CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY", "WRONG-REFUSED")),
              sum(od == "REF-BEATEN"), sum(od == "UNSCORED"), shS + seS, sum(od == "ERROR"),
              sum(jc), sum(o[jc] == "CORRECT-QUIET"), sum(o[jc] == "REF-BEATEN")))
}
cat("JOIN DEFECT outcomes n:", paste(names(table(n$outcome[jd])), table(n$outcome[jd]), sep = "=", collapse = " "), "\n")

cat("\n== multi-outcome DEFECT cases\n")
mo <- function(o, s) { u <- tapply(o[s], b$id[s], function(z) length(unique(z))); sort(names(u)[u > 1]) }
mb <- mo(b$outcome, D); mn <- mo(n$outcome, D)
cat("b", length(mb), ":", paste(mb, collapse = " "), "\n")
cat("n", length(mn), ":", paste(mn, collapse = " "), "\n")
ma <- mo(b$outcome, rep(TRUE, nrow(b)))
cat("b any kind", length(ma), "\n")
for (i in union(mb, mn)) {
  s <- b$id == i
  f <- function(o) { t <- table(o[s]); paste(names(t), t, sep = "=", collapse = " ") }
  cat(sprintf("  %s | %s | %s\n", i, f(b$outcome), f(n$outcome)))
}
cat("REV NUMBERS DONE\n")
