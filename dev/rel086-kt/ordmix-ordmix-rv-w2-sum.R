# Review of lane ordmix, fix round 1: summary of dev/reviews/ordmix-rv-w2.R
# (scales 1e-3, 1e-2, 0.99, 1.01), base against lane, by scale.
#   Rscript dev/reviews/ordmix-rv-w2-sum.R [prefix lo hi]
#   (prefix w2 or w3; lo, hi: the two scales of the continuity check)
o <- "dev/rel086-log/kt/ordmix-out/rv"
args <- commandArgs(trailingOnly = TRUE)
pre <- if (length(args)) args[1] else "w2"
lo <- if (length(args) > 1) as.numeric(args[2]) else 0.99
hi <- if (length(args) > 2) as.numeric(args[3]) else 1.01
`%||%` <- function(a, b) if (is.null(a)) b else a
wb <- readRDS(file.path(o, paste0(pre, "-base-W.rds")))
wl <- readRDS(file.path(o, paste0(pre, "-lane-W.rds")))
cls <- function(r) {
  if (!is.null(r$err)) return(paste("ERROR", substr(r$err, 1, 40)))
  x <- sub("^\\[([^]]+)\\].*", "\\1", r$w)
  if (!length(x)) "-" else paste(x, collapse = ",")
}
rows <- lapply(names(wb), function(k) {
  a <- wb[[k]]
  b <- wl[[k]]
  p <- strsplit(k, " ")[[1]]
  data.frame(case = p[2], kind = p[3], seed = p[4], scale = as.numeric(p[5]),
             ll_b = a$ll %||% NA, ll_l = b$ll %||% NA,
             code_b = a$code %||% NA, code_l = b$code %||% NA,
             w_b = cls(a), w_l = cls(b), nl_b = a$nlost %||% NA,
             nl_l = b$nlost %||% NA, same_par = identical(a$par, b$par),
             stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)
tab$d <- tab$ll_l - tab$ll_b
cat("fits per arm:", nrow(tab), "\n")
for (s in sort(unique(tab$scale))) {
  t <- tab[tab$scale == s, ]
  nb <- t$w_b != "-"
  nl <- t$w_l != "-"
  cat(sprintf(paste0("scale %-6g n %d | warn base %d lane %d | lane only %d",
                     " base only %d | ll identical %d | lane lower >1e-6",
                     " rel %d, higher %d | max |d| %.3g | lost-SE count",
                     " differs %d | errors base %d lane %d\n"),
              s, nrow(t), sum(nb), sum(nl), sum(nl & !nb), sum(nb & !nl),
              sum(t$ll_b == t$ll_l, na.rm = TRUE),
              sum(t$d < -1e-6 * abs(t$ll_b), na.rm = TRUE),
              sum(t$d > 1e-6 * abs(t$ll_b), na.rm = TRUE),
              max(abs(t$d), na.rm = TRUE),
              sum(t$nl_b != t$nl_l, na.rm = TRUE),
              sum(grepl("^ERROR", t$w_b)), sum(grepl("^ERROR", t$w_l))))
}
cat("\nrows where the warnings differ, or the lane is lower by >1e-6 rel:\n")
sel <- (tab$w_b != tab$w_l) | (tab$d < -1e-6 * abs(tab$ll_b))
sel[is.na(sel)] <- FALSE
print(tab[sel, c("case", "kind", "seed", "scale", "d", "code_b", "code_l",
                 "w_b", "w_l")], row.names = FALSE)
cat("\nper case, per-unit logLik at", lo, "against", hi,
    "(a discontinuity at 1?), relative difference\n")
for (cs in unique(paste(tab$case, tab$kind, tab$seed))) {
  t <- tab[paste(tab$case, tab$kind, tab$seed) == cs, ]
  a <- t$ll_l[t$scale == lo] / lo
  b <- t$ll_l[t$scale == hi] / hi
  ab <- t$ll_b[t$scale == lo] / lo
  bb <- t$ll_b[t$scale == hi] / hi
  if (length(a) && length(b) && is.finite(a) && is.finite(b)) {
    cat(sprintf("%-22s lane %.3e base %.3e\n", cs, abs(a - b) / abs(b),
                abs(ab - bb) / abs(bb)))
  }
}
write.table(tab, file.path(o, paste0(pre, "-table.tsv")), sep = "\t", quote = FALSE,
            row.names = FALSE)
cat("ORDMIX-RV w2-sum done\n")
