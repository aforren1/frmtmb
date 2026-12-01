# Lane cumse, fix round 2: the equivalence survey measured on the lane
# build (dev/cumse-equiv.sh) against the record dev/equiv-data/results.tsv
# (0.84.0): per pair the verdict, the level and the L4 z values (the
# standard errors' check against the posterior), and whether the axis
# rule fired in the pair's run (CUMSE-AXIS lines in its log).
#   Rscript dev/cumse-equiv-cmp.R <outdir>
out <- commandArgs(trailingOnly = TRUE)[1]
rec <- utils::read.delim("dev/equiv-data/results.tsv")
fs <- list.files(out, pattern = "[.]tsv$", full.names = TRUE)
new <- do.call(rbind, lapply(fs, function(f) {
  x <- utils::read.delim(f)
  x[, intersect(c("id", "verdict", "level", "l4_ok", "l4_z", "l2_ok",
                  "l1_ok"), names(x)), drop = FALSE]
}))
m <- merge(rec[, c("id", "verdict", "level", "l4_ok", "l4_z", "l2_ok",
                   "l1_ok")], new, by = "id", suffixes = c(".rec", ".new"),
           all.x = TRUE)
axis <- vapply(m$id, function(id) {
  f <- file.path(out, "logs", paste0(id, ".txt"))
  if (!file.exists(f)) return(NA_integer_)
  sum(grepl("^CUMSE-AXIS", readLines(f, warn = FALSE)))
}, 0L)
m$axis <- axis
same <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) &
                                                  as.character(a) ==
                                                    as.character(b))
m$verdict_same <- same(m$verdict.rec, m$verdict.new)
m$level_same <- same(m$level.rec, m$level.new)
m$l4_same <- same(m$l4_ok.rec, m$l4_ok.new)
cat(sprintf("pairs in the record %d, measured %d\n", nrow(rec),
            sum(!is.na(m$verdict.new))))
cat(sprintf("verdict same %d, level same %d, L4 ok same %d\n",
            sum(m$verdict_same), sum(m$level_same), sum(m$l4_same)))
cat(sprintf("pairs where the axis rule fired: %d (%s)\n", sum(m$axis > 0,
                                                              na.rm = TRUE),
            paste(m$id[(m$axis > 0) %in% TRUE], collapse = " ")))
d <- m[!(m$verdict_same & m$level_same & m$l4_same), ]
if (nrow(d)) {
  cat("changed pairs:\n")
  print(d[, c("id", "verdict.rec", "verdict.new", "level.rec", "level.new",
              "l4_ok.rec", "l4_ok.new", "axis")], row.names = FALSE)
}
l4 <- m[grepl("L4", m$level.rec), c("id", "l4_z.rec", "l4_z.new", "axis")]
cat("L4 z, record and lane:\n")
print(l4, row.names = FALSE)
