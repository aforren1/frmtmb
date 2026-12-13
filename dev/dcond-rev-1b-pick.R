# Reviewer phase 1b (d089 dcond): pick the cases to check from the join
# table and the 0.88.0 baseline. Prints the SHORT defects with every arm,
# the controls an arm makes SE-WRONG with the keys at fault, and the
# defects whose 0.88.0 outcome changes across draws.
options(width = 250)
J <- read.delim("dev/design-d089/dcond-join.tsv", stringsAsFactors = FALSE)
B <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv",
                stringsAsFactors = FALSE)
cls <- function(x) sub("-(QUIET|WARNED|SILENT)$", "", x)
arms <- c("bare", "rule_A", "rule_B", "pkg_B", "pkg_SE")
cat("== DEFECT rows: base_d0 and arms\n")
D <- J[J$kind == "DEFECT", c("id", "base_major", "base_d0", paste0(arms, "_outcome"),
                              "f_autoscale", "f_routeb", "f_basis")]
print(D, row.names = FALSE)
cat("\n== CONTROL rows with an arm not CORRECT\n")
C <- J[J$kind == "CONTROL", ]
bad <- apply(C[, paste0(arms, "_outcome")], 1, function(v) any(!grepl("^CORRECT", v)))
print(C[bad, c("id", paste0(arms, "_outcome"), paste0(arms, "_se_rel"))], row.names = FALSE)
cat("\n== DEFECT cases whose 0.88.0 outcome varies across draws\n")
bd <- B[B$kind == "DEFECT", ]
v <- tapply(bd$outcome, bd$id, function(o) paste(names(table(o)), table(o), sep = "=", collapse = " "))
nv <- tapply(bd$outcome, bd$id, function(o) length(unique(cls(o))))
print(data.frame(id = names(v)[nv > 1], outcomes = v[nv > 1]), row.names = FALSE)
for (id in names(v)[nv > 1]) {
  x <- bd[bd$id == id & bd$k %in% 0:4, c("k", "outcome", "gap", "se_rel")]
  cat(id, ":", paste(x$k, x$outcome, sep = "=", collapse = " "), "\n")
}
