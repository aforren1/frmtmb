# Reviewer: 'all' without se2, and an eigenvalue flat test at 1e-6, on the
# lane's probe rows joined to the baseline (cohorts as dev/dcert-tests.R:
# wrong/right DEFECT and CONTROL draws with a fit whose objective matches).
base <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv", stringsAsFactors = FALSE)
P <- do.call(rbind, lapply(Sys.glob("dev/dcert-1b/probe/*.tsv"), read.delim,
                           stringsAsFactors = FALSE, colClasses = "character"))
n <- function(x) suppressWarnings(as.numeric(x))
P$k <- n(P$k)
M <- merge(P, base[, c("id", "kind", "k", "outcome", "warned")], by = c("id", "kind", "k"))
M <- M[M$status == "fit", ]
wrong <- M$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", M$outcome)
se <- M$kind == "DEFECT" & grepl("^SE-WRONG", M$outcome)
silent <- wrong & M$warned == "FALSE"
right <- M$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", M$outcome)
ctl <- M$kind == "CONTROL"
emr <- n(M$eig_min_rel); tol <- 1e-3
t <- list(
  ss_any = n(M$ss3_gain) > tol | n(M$ss3w_gain) > tol | n(M$ss0_gain) > tol,
  g_opt = n(M$g_opt) > tol,
  hessian = n(M$nd) > tol | emr < 1e-9,
  se2 = n(M$se2_mismatch_lost) > 0 | n(M$se2_rel) > 0.05,
  eig_flat6 = emr >= -1e-6 & emr < 1e-6)
t$all <- t$ss_any | t$g_opt | t$hessian | t$se2
t$all_no_se2 <- t$ss_any | t$g_opt | t$hessian
t$all_no_se2_flat6 <- t$all_no_se2 | t$eig_flat6
cnt <- function(x, m) sprintf("%d/%d", sum(x[m] %in% TRUE), sum(m))
cat("cohorts: wrong", sum(wrong), "se", sum(se), "silent", sum(silent), "right", sum(right), "control", sum(ctl), "\n")
for (nm in names(t)) {
  x <- t[[nm]]
  cat(sprintf("%-18s wrong %-8s se %-8s silent %-8s silent cases %d/10  right %-6s control %-7s control cases %d\n",
              nm, cnt(x, wrong), cnt(x, se), cnt(x, silent),
              length(unique(M$id[silent & x %in% TRUE])), cnt(x, right), cnt(x, ctl),
              length(unique(M$id[ctl & x %in% TRUE]))))
}
cat("\neig_flat6 silent cases hit:", paste(unique(M$id[silent & t$eig_flat6 %in% TRUE]), collapse = ", "), "\n")
cat("eig_flat6 control cases hit:", paste(unique(M$id[ctl & t$eig_flat6 %in% TRUE]), collapse = ", "), "\n")
cat("g_opt silent cases hit:", paste(unique(M$id[silent & t$g_opt %in% TRUE]), collapse = ", "), "\n")
