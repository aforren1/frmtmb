# Lane dcond (design round d089), phase 1b: the tables of the join and of
# the candidate rules, from dev/dcond-out/join/*.tsv (dev/dcond-join.R)
# and the corpus baseline (lane dcorpus's data/baseline-088.tsv,
# read-only). Prints marked blocks for dev/dcond-report.R and writes
# dev/design-d089/dcond-join.tsv (one row per case).
#
# Outcome of 0.88.0 per case: the majority of its draws in the baseline
# (as the corpus's summary counts cases), and its draw 0 (the draw every
# arm is run on). "SHORT" is SHORT-WARNED or SHORT-SILENT, "SE-WRONG"
# SE-WRONG-WARNED or SE-WRONG-SILENT, "CORRECT" CORRECT-QUIET or
# CORRECT-WARNED; CORRECT-REFUSED, WRONG-REFUSED-RIGHTLY, UNSCORED,
# REF-BEATEN and ERROR as they are.
options(width = 220)
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
rd <- function(p) utils::read.delim(p, sep = "\t", quote = "",
                                    stringsAsFactors = FALSE)
fs <- Sys.glob("dev/dcond-out/join/*.tsv")
L <- lapply(fs, function(f) {
  x <- rd(f)
  x[] <- lapply(x, as.character)
  x
})
allc <- unique(unlist(lapply(L, names)))
J <- do.call(rbind, lapply(L, function(x) {
  for (nm in setdiff(allc, names(x))) x[[nm]] <- NA_character_
  x[, allc]
}))
B <- rd(file.path(corpus, "data", "baseline-088.tsv"))
maj <- tapply(B$outcome, B$id, function(o) names(sort(table(o),
                                                       decreasing = TRUE))[1])
d0 <- B[B$k == 0, c("id", "outcome", "fit_sec", "post_sec")]
J$base_major <- unname(maj[J$id])
J$base_d0 <- d0$outcome[match(J$id, d0$id)]
J$base_sec <- as.numeric(d0$fit_sec[match(J$id, d0$id)]) +
  as.numeric(d0$post_sec[match(J$id, d0$id)])
grp <- function(o) {
  ifelse(grepl("^SHORT", o), "SHORT",
    ifelse(grepl("^SE-WRONG", o), "SE-WRONG",
      ifelse(grepl("^CORRECT-(QUIET|WARNED)", o), "CORRECT", o)))
}
dir.create("dev/design-d089", showWarnings = FALSE)
utils::write.table(J, "dev/design-d089/dcond-join.tsv", sep = "\t",
                   quote = FALSE, row.names = FALSE, na = "")

ids <- readLines("dev/dcond-out/join-ids.txt")
cat("BEGIN join totals\n")
cat(sprintf("cases %d, with a join row %d, missing %d%s\n", length(ids),
            nrow(J), length(setdiff(ids, J$id)),
            if (length(setdiff(ids, J$id))) paste0(" (",
              paste(setdiff(ids, J$id), collapse = ", "), ")") else ""))
print(table(kind = J$kind, pkg = J$pkg_status))
m_ok <- !is.na(J$st_package)
cat(sprintf("measured at the reference point: %d (DEFECT %d, CONTROL %d,",
            sum(m_ok), sum(m_ok & J$kind == "DEFECT"),
            sum(m_ok & J$kind == "CONTROL")),
    sprintf("NOREPRO %d)\n", sum(m_ok & J$kind == "NOREPRO")))
nm <- J[!m_ok, c("id", "kind", "pkg_status", "note")]
if (nrow(nm)) print(nm, row.names = FALSE)
n1 <- if ("nn1_package" %in% names(J)) {
  sum(as.numeric(unlist(J[, grep("^nn1_", names(J))])), na.rm = TRUE)
}
cat("directions reclassed flat -> unmeasured by N1 (all systems):", n1, "\n")
cat("END join totals\n\n")

st_tab <- function(s) {
  col <- paste0("st_", s)
  x <- J[m_ok, ]
  g <- ifelse(x$kind == "CONTROL", "CONTROL",
              paste0(x$kind, " ", grp(x$base_major)))
  t <- table(class = g, status = x[[col]])
  t
}
cat("BEGIN join package\n")
cat("rows: kind and the case's 0.88.0 outcome (majority of draws);",
    "columns: the package's own Hessian (fit_outer_hessian()) at the",
    "settled reference point\n")
print(st_tab("package"))
cat("END join package\n\n")
for (s in c("units", "optimizer", "natural", "jacobi_opt")) {
  cat(sprintf("BEGIN join %s\n", s))
  print(st_tab(s))
  cat(sprintf("END join %s\n\n", s))
}

cat("BEGIN join counts\n")
x <- J[m_ok, ]
bl <- function(s) x[[paste0("st_", s)]] %in% c("below", "failed")
anyb <- bl("package") | bl("units") | bl("optimizer")
for (cl in c("SHORT", "SE-WRONG")) {
  i <- x$kind == "DEFECT" & grp(x$base_major) == cl
  cat(sprintf(paste("DEFECT %s cases measured %d: a direction below in the",
                    "package's Hessian %d, in units or optimizer %d, in any",
                    "of the three %d; none in the three %d\n"),
              cl, sum(i), sum(i & bl("package")),
              sum(i & (bl("units") | bl("optimizer"))), sum(i & anyb),
              sum(i & !anyb)))
}
i <- x$kind == "DEFECT"
cat(sprintf(paste("DEFECT all measured %d: below in any of package, units,",
                  "optimizer %d; NOT a conditioning failure at the",
                  "reference (resolved in all three) %d\n"),
            sum(i), sum(i & anyb), sum(i & !anyb)))
i <- x$kind == "CONTROL"
cat(sprintf(paste("CONTROL measured %d: below in the package's Hessian %d,",
                  "in units or optimizer %d, in any of the three %d\n"),
            sum(i), sum(i & bl("package")),
            sum(i & (bl("units") | bl("optimizer"))), sum(i & anyb)))
i <- x$kind == "NOREPRO"
cat(sprintf("NOREPRO measured %d: below in any of the three %d\n", sum(i),
            sum(i & anyb)))
# a condition number the arithmetic cannot resolve (the package's matrix
# has its smallest eigenvalue within 100 x its rounding of the largest):
# reported as capped, not as a number
capd <- !is.na(x$st_package) & x$st_package != "not built" &
  is.na(suppressWarnings(as.numeric(x$kappa_package)))
kp <- suppressWarnings(as.numeric(x$kappa_package))
for (cl in c("SHORT", "SE-WRONG")) {
  i <- x$kind == "DEFECT" & grp(x$base_major) == cl
  cat(sprintf(paste("DEFECT %s: package kappa capped %d, above 1e8 %d, of",
                    "%d\n"), cl, sum(i & capd), sum(i & kp > 1e8,
                                                     na.rm = TRUE), sum(i)))
}
i <- x$kind == "CONTROL"
cat(sprintf("CONTROL: package kappa capped %d, above 1e8 %d, of %d\n",
            sum(i & capd), sum(i & kp > 1e8, na.rm = TRUE), sum(i)))
cat("DEFECT cases by conditioning at the reference:\n")
y <- x[x$kind == "DEFECT", ]
print(data.frame(id = y$id, outcome = y$base_major, package = y$st_package,
                 units = y$st_units, optimizer = y$st_optimizer,
                 jacobi_opt = y$st_jacobi_opt, white_start = y$st_white_start,
                 mechanism = y$mechanism), row.names = FALSE)
cat("CONTROL cases with a direction below in the package's Hessian:\n")
y <- x[x$kind == "CONTROL" & bl("package"), ]
if (nrow(y)) print(data.frame(id = y$id, units = y$st_units,
                              optimizer = y$st_optimizer,
                              jacobi_opt = y$st_jacobi_opt),
                   row.names = FALSE)
cat("END join counts\n\n")

cat("BEGIN rules\n")
arms <- c("bare", "rule_A", "rule_B", "pkg_B", "pkg_SE")
has <- !is.na(J$rule_A_outcome)
cat(sprintf("cases with the arms run: %d of %d (DEFECT %d, CONTROL %d)\n",
            sum(has), nrow(J), sum(has & J$kind == "DEFECT"),
            sum(has & J$kind == "CONTROL")))
nr <- J[!has, c("id", "kind", "note")]
if (nrow(nr)) {
  cat("not run:\n")
  print(nr, row.names = FALSE)
}
z <- J[has, ]
oc <- c("CORRECT", "SHORT", "SE-WRONG", "UNSCORED", "REF-BEATEN",
        "CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY", "ERROR")
for (k in c("DEFECT", "CONTROL")) {
  zz <- z[z$kind == k, ]
  tb <- rbind(
    `0.88.0 (draw 0)` = table(factor(grp(zz$base_d0), oc)),
    bare = table(factor(grp(zz$bare_outcome), oc)),
    rule_A = table(factor(grp(zz$rule_A_outcome), oc)),
    rule_B = table(factor(grp(zz$rule_B_outcome), oc)),
    pkg_B = table(factor(grp(zz$pkg_B_outcome), oc)),
    pkg_SE = table(factor(grp(zz$pkg_SE_outcome), oc)))
  cat(sprintf("%s cases (%d), outcome at draw 0:\n", k, nrow(zz)))
  print(tb)
  sil <- sum(grepl("SILENT", zz$base_d0))
  cat(sprintf(paste("  0.88.0 silent failures (SHORT-SILENT or",
                    "SE-WRONG-SILENT) at draw 0: %d; every arm failure is",
                    "silent (an arm warns of nothing)\n"), sil))
}
cat("DEFECT transitions, 0.88.0 draw 0 -> arm:\n")
zd <- z[z$kind == "DEFECT", ]
for (a in c("rule_A", "rule_B", "pkg_B", "pkg_SE")) {
  t <- table(`0.88.0` = grp(zd$base_d0),
             arm = grp(zd[[paste0(a, "_outcome")]]))
  cat(a, "\n")
  print(t)
}
cat("cost: arm seconds over 0.88.0's frm() plus its first SEs, the same",
    "process, draw 0 (min / q1 / median / q3 / max):\n")
for (a in arms) {
  r <- as.numeric(z[[paste0(a, "_sec")]]) / as.numeric(z$pkg_sec)
  r <- r[is.finite(r) & as.numeric(z$pkg_sec) >= 0.05]
  cat(sprintf("  %-7s %s over %d cases with pkg_sec >= 0.05 s\n", a,
              paste(signif(stats::quantile(r, c(0, .25, .5, .75, 1)), 3),
                    collapse = " / "), length(r)))
}
cat("  (proc.time() ticks at 10 ms; cases under 0.05 s are left out)\n")
cat("END rules\n\n")

cat("BEGIN redundancy\n")
cat("per inventory piece active in the 0.88.0 fit (flag): cases;",
    "0.88.0 draw 0 CORRECT; each rule CORRECT; cases where 0.88.0 is",
    "CORRECT and the rule is not (a counter-example to redundancy)\n")
fl <- c(f_autoscale = "C01-C04 autoscale pre-fit", f_routeb = "C15 route (b)",
        f_basis = "C09 optimizer basis", f_units = "C04-C07 par_units",
        f_centered = "C17 centered SE coordinates",
        f_beta_whiten = "C27 beta whitening", f_fn_scale = "C11 objective scale",
        f_polish = "C28 Newton polish", f_stationary = "stationary escape",
        f_sd_escape = "sd escape (C31)", f_smooth_sd = "smooth sd refit (C31)",
        f_prior_escape = "prior conflict escape")
rr <- lapply(names(fl), function(f) {
  if (!f %in% names(z)) return(NULL)
  w <- z[z[[f]] %in% "TRUE", ]
  pc <- grp(w$base_d0) == "CORRECT"
  ac <- grp(w$rule_A_outcome) == "CORRECT"
  bc <- grp(w$rule_B_outcome) == "CORRECT"
  data.frame(piece = fl[[f]], cases = nrow(w), pkg_correct = sum(pc),
             A_correct = sum(ac), B_correct = sum(bc),
             A_counter = sum(pc & !ac), B_counter = sum(pc & !bc),
             A_counter_ids = paste(w$id[pc & !ac], collapse = ","),
             B_counter_ids = paste(w$id[pc & !bc], collapse = ","))
})
print(do.call(rbind, rr), row.names = FALSE)
cat("END redundancy\n")
